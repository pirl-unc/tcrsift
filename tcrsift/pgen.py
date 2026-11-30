# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Lightweight Pgen estimator for TCR β / α CDR3 sequences (#58).

The gold-standard generation-probability tool is **OLGA**
(Sethna et al. 2019), which fits V/D/J/insertion models and computes
Pgen by dynamic programming. OLGA gives the right answer but ships
~30 MB of pre-trained model files plus a runtime dependency chain.

Most tcrsift use cases (publicness discounting in DB annotation,
ranking convergent vs. private sequences) just need a coarse Pgen
*proxy* — values that rank sequences from "highly generatable" to
"clearly private", not necessarily numerically calibrated. This
module provides that proxy in <200 lines, with no runtime dependency
beyond numpy.

Decomposition:

    log Pgen(CDR3, V, J, chain)
      ≈ log P(V)             # gene-usage marginal
      + log P(J)             # gene-usage marginal
      + log P(length)        # CDR3 AA length, per chain
      + log P(n_inserted)    # estimated total non-templated nt
      + log P(CDR3 | length) # length-normalized AA-composition term

For an observed sequence, `n_inserted` is estimated from the CDR3
nucleotide length minus a typical templated boundary contribution
(see :data:`_TEMPLATED_NT_TYPICAL`). When the caller doesn't have
nucleotide-level data, we approximate from AA length.

Marginal parameters bundled inline (not as external data files) —
they're small (<3 KB total), and inlining keeps the module
self-contained and easy to audit. Sources are documented per-table.

For real Pgens use OLGA; for ranking/discounting :func:`compute_pgen`
is sufficient.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Iterable

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


# =============================================================================
# Bundled marginal parameters
# =============================================================================
#
# Numbers chosen from order-of-magnitude estimates in the published
# OLGA pre-trained marginals (Sethna 2019), Britanova 2014, Pogorelyy
# 2018, and Robins 2009. They're approximate by design — tcrsift's
# publicness discount only needs the relative ordering to be sensible,
# not numerically calibrated against OLGA.


# Per-junction N-insertion geometric parameter (mean = (1 - p) / p).
# β has two junctions (VβDβ + DβJβ); α has one (VαJα).
_N_INSERT_GEOM_P = {
    "beta": 0.18,   # mean ~4.5 nt per junction → ~9 nt total across two junctions
    "alpha": 0.22,  # mean ~3.5 nt for the single junction
}

# Typical templated nucleotide contribution to CDR3 from V + J + D
# combined. Used to back out an estimate of total inserted nt from
# observed CDR3 length. Values from IMGT mean V/J templated lengths
# after the conserved C / before the conserved F.
_TEMPLATED_NT_TYPICAL = {
    "beta":  21,   # ~5 aa V + ~2 aa D (mean of 5 D-trims) + ~2 aa J = 9 aa = 27 nt; minus some exo trimming → ~21
    "alpha": 24,   # ~6 aa V + ~2 aa J = 8 aa = 24 nt
}

# CDR3 AA length distribution (mean, std) per chain. From Robins 2009,
# Madi 2014. Gaussian approximation — actual distribution is right-skewed.
_CDR3_LENGTH_PARAMS = {
    "beta":  (14.0, 2.5),
    "alpha": (13.5, 2.5),
}

# Marginal V/J usage frequencies for the most-common V/J genes (sums
# to ~0.6 for V, ~1.0 for J). Anything unlisted falls back to the
# uniform-mass complement spread across the remaining ~30 V or ~5 J.
# Values are approximate, derived from Britanova 2014 / Pogorelyy 2018
# orderings — the goal is rank-correct, not numerically exact.
_TRBV_USAGE: dict[str, float] = {
    "TRBV20-1": 0.054, "TRBV28": 0.046, "TRBV5-1": 0.040,
    "TRBV29-1": 0.040, "TRBV9": 0.038, "TRBV6-5": 0.035,
    "TRBV19": 0.032, "TRBV6-1": 0.029, "TRBV4-1": 0.028,
    "TRBV2": 0.027, "TRBV30": 0.026, "TRBV7-9": 0.025,
    "TRBV4-3": 0.024, "TRBV12-3": 0.022, "TRBV6-6": 0.020,
    "TRBV5-4": 0.018, "TRBV3-1": 0.016, "TRBV27": 0.015,
    "TRBV18": 0.014, "TRBV10-3": 0.013,
}

_TRBJ_USAGE: dict[str, float] = {
    "TRBJ2-1": 0.165, "TRBJ2-7": 0.143, "TRBJ2-3": 0.115,
    "TRBJ1-1": 0.103, "TRBJ2-5": 0.099, "TRBJ1-2": 0.083,
    "TRBJ1-5": 0.073, "TRBJ2-2": 0.059, "TRBJ1-6": 0.051,
    "TRBJ1-4": 0.048, "TRBJ1-3": 0.034, "TRBJ2-4": 0.018,
    "TRBJ2-6": 0.009,
}

_TRAV_USAGE: dict[str, float] = {
    # Top ~15 TRAV by published usage. Less peaked than TRBV.
    # Keyed by canonicalize_gene() forms (including DV-fused IMGT names, #436).
    "TRAV1-2": 0.085, "TRAV12-1": 0.060, "TRAV21": 0.055,
    "TRAV13-1": 0.050, "TRAV8-1": 0.045, "TRAV17": 0.040,
    "TRAV41": 0.040, "TRAV12-2": 0.038, "TRAV26-1": 0.035,
    "TRAV14DV4": 0.032, "TRAV24": 0.030, "TRAV38-2DV8": 0.028,
    "TRAV29DV5": 0.025, "TRAV35": 0.023, "TRAV5": 0.020,
}

_HUMAN_TRAV_ALIASES: dict[str, str] = {
    "TRAV14": "TRAV14DV4",
    "TRAV38-2": "TRAV38-2DV8",
    "TRAV29": "TRAV29DV5",
}

_TRAJ_USAGE: dict[str, float] = {
    "TRAJ49": 0.040, "TRAJ48": 0.035, "TRAJ33": 0.033,
    "TRAJ31": 0.030, "TRAJ29": 0.028, "TRAJ12": 0.026,
    "TRAJ27": 0.024, "TRAJ20": 0.022, "TRAJ43": 0.020,
    "TRAJ34": 0.020,
    # ~50 more TRAJ genes; the listed ones cover ~30% of usage.
}

# Mouse (Mus musculus, C57BL/6 / BALB/c) approximate V/J usage marginals and
# recombination parameters (Sethna et al. 2019 mouse OLGA model; Ndifon et al.
# 2012; Madi et al. 2014). Adult mouse thymic TdT adds fewer non-templated
# nucleotides per junction than human (~2.5-3 nt vs ~4.5 nt), yielding ~0.5 aa
# shorter mean CDR3 lengths.
_MOUSE_N_INSERT_GEOM_P = {
    "beta": 0.25,   # mean ~3.0 nt per junction
    "alpha": 0.28,  # mean ~2.6 nt for the single VαJα junction
}

_MOUSE_CDR3_LENGTH_PARAMS = {
    "beta":  (13.5, 2.2),
    "alpha": (13.2, 2.2),
}

_MOUSE_TRBV_USAGE: dict[str, float] = {
    "TRBV13-2": 0.095, "TRBV13-3": 0.075, "TRBV19": 0.070,
    "TRBV16": 0.065, "TRBV1": 0.060, "TRBV31": 0.055,
    "TRBV13-1": 0.050, "TRBV29": 0.050, "TRBV12-2": 0.045,
    "TRBV5": 0.045, "TRBV15": 0.042, "TRBV20": 0.040,
    "TRBV4": 0.038, "TRBV2": 0.035, "TRBV14": 0.032,
    "TRBV3": 0.030, "TRBV26": 0.028, "TRBV17": 0.020,
}

_MOUSE_TRBJ_USAGE: dict[str, float] = {
    "TRBJ2-7": 0.195, "TRBJ2-5": 0.145, "TRBJ2-1": 0.130,
    "TRBJ1-1": 0.110, "TRBJ2-4": 0.095, "TRBJ2-3": 0.085,
    "TRBJ1-2": 0.070, "TRBJ1-4": 0.055, "TRBJ2-2": 0.050,
    "TRBJ1-3": 0.035, "TRBJ1-5": 0.020, "TRBJ2-6": 0.010,
}

_MOUSE_TRAV_USAGE: dict[str, float] = {
    "TRAV12-2": 0.055, "TRAV14-1": 0.050, "TRAV14-2": 0.048,
    "TRAV7-3": 0.042, "TRAV9-1": 0.040, "TRAV6-5": 0.038,
    "TRAV16": 0.035, "TRAV13-1": 0.032, "TRAV12D-2": 0.030,
    "TRAV14D-3DV8": 0.030, "TRAV1": 0.028,
    "TRAV3-3": 0.026, "TRAV4-4DV10": 0.024, "TRAV5-4": 0.022,
}

_MOUSE_TRAV_ALIASES: dict[str, str] = {
    "TRAV14D-3": "TRAV14D-3DV8",
    "TRAV4-4": "TRAV4-4DV10",
}

_MOUSE_TRAJ_USAGE: dict[str, float] = {
    "TRAJ18": 0.045, "TRAJ23": 0.040, "TRAJ31": 0.038,
    "TRAJ27": 0.035, "TRAJ37": 0.033, "TRAJ49": 0.032,
    "TRAJ22": 0.030, "TRAJ33": 0.028, "TRAJ42": 0.026,
    "TRAJ52": 0.024, "TRAJ15": 0.022, "TRAJ9": 0.022,
}


def _strip_allele(gene: str | None) -> str:
    """Drop the IMGT allele suffix and canonicalize case/format (``Trbv13-2*01`` → ``TRBV13-2``)."""
    if not isinstance(gene, str):
        return ""
    from .genes import canonicalize_gene

    canon = canonicalize_gene(gene)
    if canon:
        return canon
    return gene.split("*", 1)[0].strip().upper()


# IMGT functional gene-pool sizes (Lefranc 2009). Used to spread the
# uncovered tail mass over the *right* number of genes per chain.
_GENE_POOL_SIZE = {
    ("beta", "v"):  80,
    ("beta", "j"):  5,    # 13 total but the table covers all of them
    ("alpha", "v"): 50,
    ("alpha", "j"): 50,
}

_MOUSE_GENE_POOL_SIZE = {
    ("beta", "v"):  22,
    ("beta", "j"):  5,
    ("alpha", "v"): 75,
    ("alpha", "j"): 48,
}


def _v_usage_log(gene: str, chain: str, species: str = "human") -> float:
    """log P(V) for the given gene; falls back to a uniform tail mass."""
    if species == "mouse":
        table = _MOUSE_TRBV_USAGE if chain == "beta" else _MOUSE_TRAV_USAGE
        pool_sizes = _MOUSE_GENE_POOL_SIZE
    else:
        table = _TRBV_USAGE if chain == "beta" else _TRAV_USAGE
        pool_sizes = _GENE_POOL_SIZE
    base = _strip_allele(gene)
    if chain == "alpha":
        if species == "mouse":
            base = _MOUSE_TRAV_ALIASES.get(base, base)
        else:
            base = _HUMAN_TRAV_ALIASES.get(base, base)
    if base in table:
        p = table[base]
    else:
        listed_mass = min(0.95, sum(table.values()))
        n_tail = pool_sizes[(chain, "v")]
        p = max(0.0005, (1.0 - listed_mass) / n_tail)
    return math.log(p)


def _j_usage_log(gene: str, chain: str, species: str = "human") -> float:
    """log P(J) for the given gene; falls back to a uniform tail mass."""
    if species == "mouse":
        table = _MOUSE_TRBJ_USAGE if chain == "beta" else _MOUSE_TRAJ_USAGE
        pool_sizes = _MOUSE_GENE_POOL_SIZE
    else:
        table = _TRBJ_USAGE if chain == "beta" else _TRAJ_USAGE
        pool_sizes = _GENE_POOL_SIZE
    base = _strip_allele(gene)
    if base in table:
        p = table[base]
    else:
        listed_mass = min(0.95, sum(table.values()))
        n_tail = pool_sizes[(chain, "j")]
        p = max(0.0005, (1.0 - listed_mass) / n_tail)
    return math.log(p)


def _length_log(cdr3_aa_len: int, chain: str, species: str = "human") -> float:
    """log P(CDR3 AA length) — Gaussian approximation per chain."""
    params = _MOUSE_CDR3_LENGTH_PARAMS if species == "mouse" else _CDR3_LENGTH_PARAMS
    mu, sigma = params[chain]
    z = (cdr3_aa_len - mu) / sigma
    pdf = math.exp(-0.5 * z * z) / (sigma * math.sqrt(2 * math.pi))
    return math.log(max(pdf, 1e-30))


def _n_inserted_log(n_inserted: int, chain: str, species: str = "human") -> float:
    """log P(n_inserted total nucleotides). β: sum of two geometrics;
    α: single geometric."""
    n_inserted = max(0, int(n_inserted))
    geom_p = _MOUSE_N_INSERT_GEOM_P if species == "mouse" else _N_INSERT_GEOM_P
    p = geom_p[chain]
    if chain == "beta":
        # Sum of two iid geometric(p) → negative binomial(r=2, p).
        # Compute directly in log-space to avoid float64 underflow on long CDR3s.
        return math.log(n_inserted + 1) + n_inserted * math.log(1.0 - p) + 2.0 * math.log(p)
    else:
        # Geometric(p): P(N=n) = (1-p)^n * p
        return n_inserted * math.log(1.0 - p) + math.log(p)


def _estimate_n_inserted(cdr3_aa: str, chain: str) -> int:
    """Estimate total non-templated nt from observed CDR3 AA length."""
    if not isinstance(cdr3_aa, str) or not cdr3_aa:
        return 0
    return max(0, 3 * len(cdr3_aa) - _TEMPLATED_NT_TYPICAL[chain])


# AA composition baseline — heuristic uniform-over-20-AA log prob per
# position. Better than nothing; OLGA uses a position-specific matrix.
_LOG_AA_BASELINE = math.log(1.0 / 20.0)


def _composition_log(cdr3_aa: str) -> float:
    """log P(CDR3 AA | length) — coarse uniform-AA baseline. Equivalent
    to ``length × log(1/20)``, which makes longer sequences less
    likely a priori (matches the OLGA-style decomposition)."""
    if not isinstance(cdr3_aa, str):
        return 0.0
    return len(cdr3_aa) * _LOG_AA_BASELINE


def pgen_components(
    cdr3_aa: str,
    v_gene: str | None,
    j_gene: str | None,
    *,
    chain: str = "beta",
    n_inserted: int | None = None,
    species: str = "human",
) -> dict[str, float]:
    """Decompose log10 Pgen into its five terms.

    Useful for debugging: shows which term is driving a sequence
    toward "public" or "private".
    """
    from .species import normalize_species

    sp = normalize_species(species)
    chain = chain.lower()
    if chain not in ("alpha", "beta"):
        raise ValueError(f"chain must be 'alpha' or 'beta', got {chain!r}")
    if not isinstance(cdr3_aa, str) or not cdr3_aa.strip():
        return {
            "log10_p_v": float("nan"),
            "log10_p_j": float("nan"),
            "log10_p_length": float("nan"),
            "log10_p_n_inserted": float("nan"),
            "log10_p_composition": float("nan"),
        }
    cdr3_clean = cdr3_aa.strip()
    if n_inserted is None:
        n_inserted = _estimate_n_inserted(cdr3_clean, chain)
    L = len(cdr3_clean)
    LN10 = math.log(10.0)
    return {
        "log10_p_v":          _v_usage_log(v_gene if isinstance(v_gene, str) else "", chain, sp) / LN10,
        "log10_p_j":          _j_usage_log(j_gene if isinstance(j_gene, str) else "", chain, sp) / LN10,
        "log10_p_length":     _length_log(L, chain, sp) / LN10,
        "log10_p_n_inserted": _n_inserted_log(n_inserted, chain, sp) / LN10,
        "log10_p_composition": _composition_log(cdr3_clean) / LN10,
    }


def pgen_single(
    cdr3_aa: str,
    v_gene: str | None,
    j_gene: str | None,
    *,
    chain: str = "beta",
    n_inserted: int | None = None,
    species: str = "human",
) -> float:
    """Return log10 Pgen estimate for one sequence."""
    parts = pgen_components(
        cdr3_aa, v_gene, j_gene, chain=chain, n_inserted=n_inserted, species=species
    )
    return float(sum(parts.values()))


def compute_pgen(
    df: pd.DataFrame,
    *,
    cdr3_col: str = "CDR3_beta",
    v_gene_col: str = "beta_v_gene",
    j_gene_col: str = "beta_j_gene",
    chain: str = "beta",
    n_inserted_col: str | None = None,
    output_col: str = "log10_pgen",
    species: str = "human",
) -> pd.Series:
    """Compute log10 Pgen estimate for each row in ``df``."""
    from .species import resolve_species

    sp = resolve_species(species, df=df, warn_mismatch=False)
    chain = chain.lower()
    if chain not in ("alpha", "beta"):
        raise ValueError(f"chain must be 'alpha' or 'beta', got {chain!r}")
    if cdr3_col not in df.columns:
        raise ValueError(f"compute_pgen: missing {cdr3_col!r} column")

    cdr3 = df[cdr3_col]
    valid_mask = cdr3.apply(lambda s: isinstance(s, str) and bool(s.strip()))

    LN10 = math.log(10.0)
    aa_lens = cdr3.where(valid_mask, "").apply(
        lambda s: len(s.strip()) if isinstance(s, str) else 0
    )

    # Length component — gaussian density at the AA length.
    len_params = _MOUSE_CDR3_LENGTH_PARAMS if sp == "mouse" else _CDR3_LENGTH_PARAMS
    mu, sigma = len_params[chain]
    z = (aa_lens.astype(float) - mu) / sigma
    pdf = np.exp(-0.5 * z * z) / (sigma * math.sqrt(2 * math.pi))
    log10_p_length = np.log(np.maximum(pdf, 1e-30)) / LN10

    # N-insertion component.
    if n_inserted_col and n_inserted_col in df.columns:
        n_ins_arr = pd.to_numeric(df[n_inserted_col], errors="coerce")
        n_ins_arr = n_ins_arr.where(
            n_ins_arr.notna(),
            other=(3 * aa_lens - _TEMPLATED_NT_TYPICAL[chain]),
        )
    else:
        n_ins_arr = 3 * aa_lens - _TEMPLATED_NT_TYPICAL[chain]
    n_ins_arr = n_ins_arr.clip(lower=0).astype(int)
    geom_params = _MOUSE_N_INSERT_GEOM_P if sp == "mouse" else _N_INSERT_GEOM_P
    p_ins = geom_params[chain]
    if chain == "beta":
        # Negative binomial(r=2, p): P(N=n) = (n+1) (1-p)^n p^2
        log10_p_n = (
            np.log(n_ins_arr.astype(float) + 1.0)
            + n_ins_arr.astype(float) * math.log(1 - p_ins)
            + 2 * math.log(p_ins)
        ) / LN10
    else:
        log10_p_n = (
            n_ins_arr.astype(float) * math.log(1 - p_ins) + math.log(p_ins)
        ) / LN10

    # AA composition baseline — length × log(1/20).
    log10_p_composition = aa_lens.astype(float) * (_LOG_AA_BASELINE / LN10)

    # V / J gene-usage logs — dict-lookup per row.
    v_series = df[v_gene_col] if v_gene_col in df.columns else pd.Series([None] * len(df), index=df.index)
    j_series = df[j_gene_col] if j_gene_col in df.columns else pd.Series([None] * len(df), index=df.index)
    log10_p_v = v_series.apply(lambda g: _v_usage_log(g if isinstance(g, str) else "", chain, sp) / LN10)
    log10_p_j = j_series.apply(lambda g: _j_usage_log(g if isinstance(g, str) else "", chain, sp) / LN10)

    total = (
        log10_p_v + log10_p_j + log10_p_length
        + log10_p_n + log10_p_composition
    )
    # Empty/missing CDR3 → NaN, regardless of V/J availability.
    total = total.where(valid_mask, other=np.nan)
    total.name = output_col
    return total


def publicness_score(
    log10_pgen: pd.Series | Iterable[float],
    *,
    low_pgen_cutoff: float | None = -30.0,
    high_pgen_cutoff: float | None = -18.0,
    auto_quantile: bool = False,
    quantile_low: float = 0.10,
    quantile_high: float = 0.90,
) -> pd.Series:
    """Map log10 Pgen → [0, 1] publicness in a monotone-decreasing way.

    - ``log10 Pgen ≥ high_pgen_cutoff`` (very generatable) → 1.0
    - ``log10 Pgen ≤ low_pgen_cutoff`` (very private) → 0.0
    - linear interpolation in between.

    A high publicness score means the sequence is likely to be public
    and DB matches against it should be discounted.

    Defaults are calibrated to *this module's* coarse Pgen estimator,
    not OLGA. Typical β CDR3s land around log10 ≈ −25; very public
    short sequences with canonical V/J around log10 ≈ −18. The
    estimator is uniformly more negative than OLGA because its AA
    composition term is uniform-over-20 rather than position-specific.
    Override the cutoffs if you're feeding in real OLGA values
    (use ~−20 / −8 for OLGA).

    Parameters
    ----------
    log10_pgen : pd.Series | Iterable[float]
        Per-row log10 Pgen estimates. When a Series, its index is
        preserved in the returned Series.
    low_pgen_cutoff, high_pgen_cutoff : float | None
        Fixed cutoffs. Ignored when ``auto_quantile=True``.
    auto_quantile : bool
        When True, derive cutoffs from the input distribution rather
        than a fixed pair. Useful when the input's Pgen scale is
        unknown or when the fixed cutoffs would saturate the score for
        most rows (e.g. a narrow distribution all within ~5 log units).
    quantile_low, quantile_high : float
        Quantile cutoffs used when ``auto_quantile=True``. Defaults
        (0.10, 0.90) clip to the central 80% of the input range.
    """
    if isinstance(log10_pgen, pd.Series):
        arr = log10_pgen.astype(float)
    else:
        arr = pd.Series(np.asarray(list(log10_pgen), dtype=float))

    if auto_quantile:
        non_nan = arr.dropna()
        if non_nan.empty:
            # Nothing to calibrate against — return all-NaN preserving index.
            return pd.Series(np.nan, index=arr.index)
        low_pgen_cutoff = float(non_nan.quantile(quantile_low))
        high_pgen_cutoff = float(non_nan.quantile(quantile_high))
        if high_pgen_cutoff <= low_pgen_cutoff:
            # Degenerate distribution (constant or near-constant) —
            # publicness is undefined; return 0.5 for everything.
            return pd.Series(
                np.where(arr.notna(), 0.5, np.nan), index=arr.index
            )

    if low_pgen_cutoff is None or high_pgen_cutoff is None:
        raise ValueError(
            "low_pgen_cutoff/high_pgen_cutoff required when auto_quantile=False"
        )
    width = high_pgen_cutoff - low_pgen_cutoff
    if width <= 0:
        raise ValueError("high_pgen_cutoff must be > low_pgen_cutoff")
    clipped = arr.clip(lower=low_pgen_cutoff, upper=high_pgen_cutoff)
    score = (clipped - low_pgen_cutoff) / width
    return score.where(arr.notna(), other=np.nan)


def annotate_publicness(
    df: pd.DataFrame,
    *,
    cdr3_col: str = "CDR3_beta",
    v_gene_col: str = "beta_v_gene",
    j_gene_col: str = "beta_j_gene",
    chain: str = "beta",
    pgen_col: str = "log10_pgen",
    publicness_col: str = "publicness",
    species: str = "human",
) -> pd.DataFrame:
    """Augment ``df`` with ``log10_pgen`` + ``publicness`` columns.

    Convenience wrapper combining :func:`compute_pgen` and
    :func:`publicness_score`. Does not modify the input frame.
    """
    out = df.copy()
    out[pgen_col] = compute_pgen(
        out,
        cdr3_col=cdr3_col,
        v_gene_col=v_gene_col,
        j_gene_col=j_gene_col,
        chain=chain,
        species=species,
    )
    out[publicness_col] = publicness_score(out[pgen_col])
    return out
