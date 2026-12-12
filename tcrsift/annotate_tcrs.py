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

"""Uniform per-clone TCR annotation API + PRISM selection (#158).

Adds optional, **always-defined** columns to any table of TCRs — generated
sequences, ``clonotypes.csv``, filtered/selected clones — and a named
selection method, **PRISM**, built on them. Every annotation is
independently toggleable; the sequence-probability columns never return
0/NaN for a valid junction (#157), unlike the OLGA/SONIA runtime path.

Annotations
-----------
- **Pgen / Ppost** per chain (``pgen_alpha``/``pgen_beta``,
  ``ppost_alpha``/``ppost_beta``) via :mod:`tcrsift.seqprob`. Despite their
  historical names, these columns contain natural-log probabilities. **Ppost
  (observed-repertoire background) is the default publicness measure**;
  ``log_q_<chain> = ln(Ppost) − ln(Pgen)`` is the data-driven selection factor.
- **GEX signature scores** (``antigen_response_score``, ``naive_score``)
  from per-cell expression, **z-scored within each sample or donor group**
  (#144/#145), then averaged per clone.

PRISM (Percentile-Rank In-Silico Multi-criterion)
--------------------------------------------------
Rank every clone by the **mean of percentile ranks** of:
low ``ppost_alpha``, low ``ppost_beta``, high ``antigen_response_score``,
low ``naive_score`` — then take the top-K. On the B1-2/B1-3 pilot PRISM
selected ~33% / 45% condition-private clones vs 6% / 17% for frequency.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from typing import Any

import numpy as np
import pandas as pd

from . import seqprob
from .insilico_filter import (
    PRISM_PREDICATES,
    FilterPredicate,
    average_percentile_rank,
)

logger = logging.getLogger(__name__)

# PRISM's default criteria (#158): low α/β Ppost, high antigen-response, low
# naive. Single source of truth lives in insilico_filter.PRISM_PREDICATES; this
# is a back-compat alias so the two PRISM representations can't drift.
PRISM_DEFAULT_PREDICATES = PRISM_PREDICATES


def naive_signature(species: str = "human"):
    """The naïve/stem signature used for ``naive_score`` (#141/#145).

    The down-pole of the Differentiated contrast: TCF7, LEF1, CCR7, SELL,
    IL7R, CD27, CD28 (or MGI orthologs when ``species == 'mouse'``).
    """
    from .signature_methods import Signature
    from .signatures import NAIVE_STEM_GENES_HGNC
    from .species import normalize_species

    normalize_species(species)
    return Signature(
        "Naive",
        NAIVE_STEM_GENES_HGNC,
        panel="broad",
        description="Naïve/stem-memory program (#141/#145) for naive_score.",
    )


def add_pgen_ppost(
    df: pd.DataFrame,
    *,
    chains: tuple[str, ...] = ("alpha", "beta"),
    backend: str = "kmer",
    cdr3_cols: dict[str, str] | None = None,
    with_pgen: bool = True,
    with_ppost: bool = True,
    with_q: bool = True,
    auto_train: bool = True,
    species: str = "human",
) -> pd.DataFrame:
    """Add per-chain log-probability and selection-factor columns."""
    from .pgen_models import ensure_model
    from .species import resolve_species

    sp = resolve_species(species, df=df, warn_mismatch=False)
    out = df.copy()
    cdr3_cols = cdr3_cols or {}

    def _resolve(chain: str, role: str):
        """(model, estimator) honestly, or (None, None) if unavailable."""
        try:
            return ensure_model(
                chain, backend=backend, role=role,
                auto_train=auto_train, species=sp,
            ), backend
        except (ImportError, ValueError) as exc:  # Pgen can't be (re)trained
            if role == "pgen":
                logger.warning("%s; using shipped k-mer Pgen for %s", exc, chain)
                from .seqprob import load_background_model
                return load_background_model(chain, "kmer", "pgen", species=sp), "kmer"
            return None, None
        except FileNotFoundError as exc:
            if role == "pgen" and backend != "kmer":
                from .seqprob import load_background_model
                try:
                    return load_background_model(chain, "kmer", "pgen", species=sp), "kmer"
                except FileNotFoundError:
                    pass
            logger.warning("add_pgen_ppost: %s %s unavailable for %s (%s) → NaN",
                           backend, role, chain, exc)
            return None, None

    for chain in chains:
        cdr3_col = cdr3_cols.get(chain, f"CDR3_{chain}")
        if cdr3_col not in out.columns:
            logger.info("add_pgen_ppost: no %r column; skipping %s",
                        cdr3_col, chain)
            continue
        pgen_est = ppost_est = None
        if with_pgen:
            model, pgen_est = _resolve(chain, "pgen")
            out[f"pgen_{chain}"] = (
                seqprob.score_log_prob(out, chain=chain, cdr3_col=cdr3_col,
                                       model=model, out_col=f"pgen_{chain}",
                                       species=sp)
                if model is not None else np.nan
            )
        if with_ppost:
            model, ppost_est = _resolve(chain, "ppost")
            out[f"ppost_{chain}"] = (
                seqprob.score_log_prob(out, chain=chain, cdr3_col=cdr3_col,
                                       model=model, out_col=f"ppost_{chain}",
                                       species=sp)
                if model is not None else np.nan
            )
        if with_q and with_pgen and with_ppost:
            if pgen_est is not None and pgen_est == ppost_est:
                out[f"log_q_{chain}"] = out[f"ppost_{chain}"] - out[f"pgen_{chain}"]
            else:
                out[f"log_q_{chain}"] = np.nan
    return out


def score_gex_signature_per_clone(
    per_cell: pd.DataFrame,
    signature,
    *,
    clone_col: str = "CDR3ab",
    group_col: str | None = None,
    gex_prefix: str = "gex",
    log1p: bool = True,
    out_col: str | None = None,
    species: str = "human",
    by_group: bool = False,
) -> pd.Series:
    """Per-clone GEX signature score, z-scored within sample/donor groups."""
    from .signature_methods import score_signature, signatures_for_species

    registry = signatures_for_species(species)
    sig = registry[signature] if isinstance(signature, str) else signature
    cols = {g: f"{gex_prefix}.{g}" for g in sig.all_genes}
    present = {g: c for g, c in cols.items() if c in per_cell.columns}
    if len(present) < len(cols):
        # Case-insensitive / synonym fallback for any missing gex.<gene> columns
        from .genes import GENE_SYNONYMS

        col_lookup = {
            c[len(gex_prefix) + 1:].upper(): c
            for c in per_cell.columns
            if c.startswith(f"{gex_prefix}.")
        }
        for group in GENE_SYNONYMS:
            upper_group = [m.upper() for m in group]
            found_col = next((col_lookup[m] for m in upper_group if m in col_lookup), None)
            if found_col is not None:
                for m in upper_group:
                    col_lookup.setdefault(m, found_col)
        for g in sig.all_genes:
            if g not in present and g.upper() in col_lookup:
                present[g] = col_lookup[g.upper()]
    if not present:
        raise ValueError(
            f"score_gex_signature_per_clone: none of {sig.name}'s genes "
            f"({list(sig.all_genes)}) found as {gex_prefix}.<gene> columns"
        )
    expr = per_cell[list(present.values())].copy()
    expr.columns = list(present.keys())  # rename to bare symbols
    groups = per_cell[group_col] if group_col and group_col in per_cell.columns else None
    per_cell_score = score_signature(
        expr, sig, combine="zscore", log1p=log1p, groups=groups,
        on_missing="ignore",
    )
    if by_group and groups is not None:
        tmp = pd.DataFrame({
            "group": groups.values,
            "clone": per_cell[clone_col].values,
            "score": per_cell_score.values,
        })
        per_clone = tmp.groupby(["group", "clone"], observed=True)["score"].mean()
    else:
        tmp = pd.DataFrame({"clone": per_cell[clone_col].values,
                            "score": per_cell_score.values})
        per_clone = tmp.groupby("clone", observed=True)["score"].mean()
    per_clone.name = out_col or f"{sig.name}_score"
    return per_clone


def add_gex_signature_scores(
    df: pd.DataFrame,
    per_cell: pd.DataFrame,
    *,
    signatures: dict[str, object] | None = None,
    clone_col: str = "CDR3ab",
    group_col: str | None = None,
    gex_prefix: str = "gex",
    log1p: bool = True,
    species: str = "human",
) -> pd.DataFrame:
    """Join per-clone, group-z-scored signature scores onto ``df``.

    When ``group_col`` (e.g. ``"donor"``) is present on both ``df`` and
    ``per_cell``, scores are aggregated and joined per ``(group_col, clone_col)``
    so public clones shared across donors are never pooled together.
    """
    if signatures is None:
        signatures = {
            "antigen_response_score": "AcuteActivation",
            "naive_score": naive_signature(species=species),
        }
    out = df.copy()
    join_by_group = bool(
        group_col is not None
        and group_col in out.columns
        and group_col in per_cell.columns
    )
    for out_col, sig in signatures.items():
        per_clone = score_gex_signature_per_clone(
            per_cell, sig, clone_col=clone_col, group_col=group_col,
            gex_prefix=gex_prefix, log1p=log1p, out_col=out_col,
            species=species, by_group=join_by_group,
        )
        if join_by_group and group_col is not None:
            keys = pd.MultiIndex.from_arrays([out[group_col], out[clone_col]])
            out[out_col] = pd.Series(per_clone.reindex(keys).to_numpy(), index=out.index)
        else:
            out[out_col] = out[clone_col].map(per_clone)
    return out


def add_paired_ppost(
    df: pd.DataFrame,
    *,
    alpha_col: str = "ppost_alpha",
    beta_col: str = "ppost_beta",
    paired_col: str = "ppost_paired",
    either_col: str = "ppost_either",
    pmi: Callable[[Any, Any], float] | None = None,
    pmi_weight: float = 0.0,
) -> pd.DataFrame:
    """Add integrated αβ publicness columns — two distinct, both exposed.

    - ``paired_col`` = ``log Pα + log Pβ`` (+ optional ``pmi_weight·PMI(Vα,Vβ)``):
      the **joint** generation log-prob, since α/β recombine independently
      (sum-of-logs). NaN if either chain is missing.
    - ``either_col`` = ``max(log Pα, log Pβ)``: the value to drive a
      **depletion decision** — a clone is public if *either* chain is common,
      so don't hide a public α behind a private β. Uses whichever chain is
      present when one is missing.

    ``pmi`` is an optional ``(v_alpha, v_beta) → float`` empirical pairing
    term (log PMI); with ``pmi_weight=0`` (default) pairing is ignored and
    rare/unseen pairs contribute nothing. Returns a copy.
    """
    out = df.copy()
    has_a = alpha_col in out.columns
    has_b = beta_col in out.columns
    a = out[alpha_col] if has_a else np.nan
    b = out[beta_col] if has_b else np.nan
    out[paired_col] = a + b
    if pmi is not None and pmi_weight:
        va = out.get("alpha_v_gene")
        vb = out.get("beta_v_gene")
        if va is not None and vb is not None:
            out[paired_col] = out[paired_col] + pmi_weight * pd.Series(
                [pmi(x, y) for x, y in zip(va, vb)], index=out.index)
    if has_a and has_b:
        out[either_col] = pd.concat([out[alpha_col], out[beta_col]], axis=1).max(axis=1)
    else:
        out[either_col] = a if not has_b else b
    return out


def add_pairing_promiscuity(
    df: pd.DataFrame,
    *,
    alpha_col: str = "CDR3_alpha",
    beta_col: str = "CDR3_beta",
    group_col: str | None = None,
    weight_col: str | None = None,
    promiscuous_min_partners: int = 3,
) -> pd.DataFrame:
    """Add symmetric αβ chain-pairing promiscuity & abundance-weighted exclusivity (#148).

    Counts distinct partner chains over confidently paired clonotypes
    (computed **within each group** — e.g. per donor via ``group_col="donor"``
    — so cross-donor sharing never inflates intra-donor promiscuity, and
    repeated clone×sample rows never double-count the same partner):

    - ``alpha_beta_promiscuity`` ($k_\\alpha$): number of distinct CDR3β chains
      paired with this clone's CDR3α (germline-like, degenerate public αs such
      as Melan-A/TRAV12-2 pair with many βs).
    - ``beta_alpha_promiscuity`` ($k_\\beta$): number of distinct CDR3α chains
      paired with this clone's CDR3β.
    - ``chain_promiscuity``: ``max(1, k_alpha, k_beta)`` — always ≥ 1.
    - ``alpha_exclusivity`` ($w_{\\alpha\\beta} / w_\\alpha$), ``beta_exclusivity``
      ($w_{\\alpha\\beta} / w_\\beta$), and ``chain_exclusivity``
      ($\\min(w_{\\alpha\\beta}/w_\\alpha,\\, w_{\\alpha\\beta}/w_\\beta) \\in (0, 1]$):
      zero-parameter abundance-weighted pairing exclusivity. When an abundance
      column (``weight_col``, or auto-detected from ``cell_count``, ``cells``,
      ``max_frequency_per_method``, ``frequency``) is present, a 500-cell
      expanded clone with 3 random 1-cell droplet doublets retains
      ``chain_exclusivity = 500/503 ≈ 0.994`` while each 1-cell doublet is
      crushed to ``1/503 ≈ 0.002``; when no abundance column is present,
      ``chain_exclusivity`` reduces identically to ``1 / max(1, k_alpha, k_beta)``.
    - ``alpha_promiscuous``: ``alpha_beta_promiscuity >= promiscuous_min_partners``
      (default 3).
    - ``alpha_cdr3_length``: CDR3α amino-acid length.

    Call this on the **full paired clonotype repertoire** per donor *before*
    frequency gating or eligibility filtering so a public chain's lower-count
    partners remain visible. Returns a copy; a no-op (no columns added) when
    either CDR3 column is absent.
    """
    out = df.copy()
    if alpha_col not in out.columns or beta_col not in out.columns:
        return out

    from ._schema import MISSING_CLONE_TOKENS

    a = out[alpha_col].astype("string").str.strip()
    b = out[beta_col].astype("string").str.strip()

    def _valid(s: pd.Series) -> pd.Series:
        present = s.notna().to_numpy(dtype=bool)
        filled = s.fillna("")
        ok = (~filled.str.lower().isin(MISSING_CLONE_TOKENS)).fillna(False).to_numpy(dtype=bool)
        return pd.Series(present & ok, index=s.index, dtype=bool)

    valid_a = _valid(a)
    valid_b = _valid(b)
    pair_ok = valid_a & valid_b

    w_col = weight_col
    if w_col is None:
        for cand in ("cell_count", "cells", "max_frequency_per_method", "frequency"):
            if cand in out.columns:
                w_col = cand
                break

    if w_col is not None and w_col in out.columns:
        raw_w = pd.to_numeric(out[w_col], errors="coerce").fillna(0.0).clip(lower=0.0)
        has_weights = bool((raw_w[pair_ok] > 0).any())
    else:
        raw_w = pd.Series(1.0, index=out.index, dtype=float)
        has_weights = False

    # Distinct partners and abundance-weighted exclusivity per chain, counted
    # over confidently paired clones only (#148). When group_col is present
    # (e.g. donor), count strictly within each group so two patients sharing a
    # chain do not inflate intra-donor promiscuity. Repeated clone×sample rows
    # collapse to one clone weight via sum (for cell counts) or max (for
    # frequency) before computing chain totals.
    use_group = group_col is not None and group_col in out.columns
    g = (
        out[group_col].astype("string").fillna("")
        if use_group
        else pd.Series("", index=out.index, dtype="string")
    )
    paired = pd.DataFrame({"g": g[pair_ok], "a": a[pair_ok], "b": b[pair_ok], "w": raw_w[pair_ok]})
    if paired.empty:
        k_alpha = pd.Series(0, index=out.index, dtype=int)
        k_beta = pd.Series(0, index=out.index, dtype=int)
        p_alpha = pd.Series(1.0, index=out.index, dtype=float)
        p_beta = pd.Series(1.0, index=out.index, dtype=float)
    else:
        if has_weights and w_col in ("cell_count", "cells"):
            # Repeated clone rows in a clonotype table carry the same donor cell_count,
            # whereas clone×sample rows carry per-sample cells. Use max if all rows of a
            # (g, a, b) share identical cell_count (clonotypes table), else sum.
            if w_col == "cell_count":
                clone_w = paired.groupby(["g", "a", "b"], observed=True)["w"].max().reset_index()
            else:
                clone_w = paired.groupby(["g", "a", "b"], observed=True)["w"].sum().reset_index()
        elif has_weights:
            clone_w = paired.groupby(["g", "a", "b"], observed=True)["w"].max().reset_index()
        else:
            clone_w = paired.drop_duplicates(["g", "a", "b"])[["g", "a", "b"]].assign(w=1.0)

        clone_w["w"] = clone_w["w"].clip(lower=0.0)
        ab_map = clone_w.groupby(["g", "a"], observed=True)["b"].nunique()
        ba_map = clone_w.groupby(["g", "b"], observed=True)["a"].nunique()
        w_a_sum = clone_w.groupby(["g", "a"], observed=True)["w"].transform("sum")
        w_b_sum = clone_w.groupby(["g", "b"], observed=True)["w"].transform("sum")
        clone_w["p_a"] = np.where(w_a_sum > 0, clone_w["w"] / w_a_sum, 1.0)
        clone_w["p_b"] = np.where(w_b_sum > 0, clone_w["w"] / w_b_sum, 1.0)

        pa_map = clone_w.set_index(["g", "a", "b"])["p_a"]
        pb_map = clone_w.set_index(["g", "a", "b"])["p_b"]

        idx_a = pd.MultiIndex.from_arrays([g, a])
        idx_b = pd.MultiIndex.from_arrays([g, b])
        idx_ab = pd.MultiIndex.from_arrays([g, a, b])
        k_alpha = pd.Series(idx_a.map(ab_map.to_dict()), index=out.index).fillna(0).astype(int)
        k_beta = pd.Series(idx_b.map(ba_map.to_dict()), index=out.index).fillna(0).astype(int)
        p_alpha = pd.Series(idx_ab.map(pa_map.to_dict()), index=out.index).fillna(1.0).clip(lower=0.0, upper=1.0)
        p_beta = pd.Series(idx_ab.map(pb_map.to_dict()), index=out.index).fillna(1.0).clip(lower=0.0, upper=1.0)

    out["alpha_beta_promiscuity"] = k_alpha.where(valid_a, 0).astype(int)
    out["beta_alpha_promiscuity"] = k_beta.where(valid_b, 0).astype(int)
    out["chain_promiscuity"] = np.maximum(
        1,
        np.maximum(
            out["alpha_beta_promiscuity"].to_numpy(dtype=int),
            out["beta_alpha_promiscuity"].to_numpy(dtype=int),
        ),
    ).astype(int)
    out["alpha_exclusivity"] = p_alpha.where(pair_ok, 1.0).astype(float)
    out["beta_exclusivity"] = p_beta.where(pair_ok, 1.0).astype(float)
    out["chain_exclusivity"] = np.minimum(
        out["alpha_exclusivity"].to_numpy(dtype=float),
        out["beta_exclusivity"].to_numpy(dtype=float),
    ).clip(0.0, 1.0)
    out["alpha_promiscuous"] = out["alpha_beta_promiscuity"] >= promiscuous_min_partners
    out["alpha_cdr3_length"] = a.str.len().where(valid_a).astype("Int64")
    return out


def prism_deflate_scores(
    df: pd.DataFrame,
    score_cols,
    *,
    directions: dict[str, str] | None = None,
    group_col: str | list[str] | tuple[str, ...] | None = None,
    donor_col: str | None = None,
    promiscuity_col: str = "chain_promiscuity",
    exclusivity_col: str = "chain_exclusivity",
    weight_col: str | None = None,
    alpha_col: str = "CDR3_alpha",
    beta_col: str = "CDR3_beta",
    suffix: str = "_prism",
    combined_col: str | None = None,
    require_complete: bool = True,
    full_repertoire: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Zero-parameter PRISM chain-exclusivity modifier for any GEX signature(s).

    Computes each signature's within-group percentile $F_S(i) \\in (0, 1]$
    (``1`` = best; sign-safe even when raw z-scores are negative) and
    multiplies by per-donor abundance-weighted chain exclusivity:

    .. math::

        \\text{Score}_{\\text{PRISM}}(i;\\, S) = F_S(i) \\times
        \\min\\!\\left(\\frac{w_{\\alpha\\beta}}{w_\\alpha},\\;
        \\frac{w_{\\alpha\\beta}}{w_\\beta}\\right)

    When no abundance column (``cell_count``, ``cells``, ``frequency``) is
    present—or all partners of a chain have equal abundance—this reduces
    identically to $F_S(i) / \\max(1, k_\\alpha(i), k_\\beta(i))$.

    Properties:

    - **Zero free parameters** (no weights, hinges, caps, or external Ppost model).
    - **Exact identity** ($F_S(i)$) on every clone with unique αβ pairing
      ($k_\\alpha = k_\\beta = 1$).
    - **Doublet-immune on 10x single-cell data**: a 500-cell expanded clone
      with 3 random 1-cell droplet doublets retains $500/503 \\approx 0.994$,
      while each 1-cell doublet is crushed to $1/503 \\approx 0.002$.
    - **Self-activating in public-chain traps** (e.g. germline TRAV12-2 pools),
      smoothly deflating clones whose α or β chain pairs across multiple
      comparable partners without introducing CDR3-length bias.

    When ``full_repertoire`` is provided, exclusivity and promiscuity are
    computed per donor on ``full_repertoire`` (the unfiltered paired clonotype
    table) and mapped onto ``df`` so upstream frequency/eligibility gating
    cannot hide a public chain's partners. If ``exclusivity_col`` (or
    ``promiscuity_col``) is already present on ``df`` and ``full_repertoire``
    is omitted, those precomputed values are reused directly.
    """
    cols = [score_cols] if isinstance(score_cols, str) else list(score_cols)
    if not cols:
        raise ValueError("prism_deflate_scores: score_cols must be non-empty")
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(f"prism_deflate_scores: missing score columns {missing}")

    directions = directions or {}
    for c, d in directions.items():
        if d not in ("high", "low"):
            raise ValueError(
                f"prism_deflate_scores: direction for {c!r} must be 'high' or 'low', got {d!r}"
            )

    out = df.copy()
    eff_donor_col = (
        donor_col
        if donor_col is not None
        else ("donor" if "donor" in out.columns else None)
    )

    if full_repertoire is not None:
        rep_donor = (
            donor_col
            if donor_col is not None
            else ("donor" if "donor" in full_repertoire.columns else None)
        )
        rep = add_pairing_promiscuity(
            full_repertoire,
            alpha_col=alpha_col,
            beta_col=beta_col,
            group_col=rep_donor,
            weight_col=weight_col,
        )
        if promiscuity_col not in rep.columns:
            out[promiscuity_col] = 1
            out[exclusivity_col] = 1.0
        elif (
            rep_donor is not None
            and eff_donor_col is not None
            and rep_donor in rep.columns
            and eff_donor_col in out.columns
            and alpha_col in out.columns
            and beta_col in out.columns
        ):
            key_cols = [rep_donor, alpha_col, beta_col]
            metric_cols = list(
                dict.fromkeys(
                    [
                        "alpha_beta_promiscuity",
                        "beta_alpha_promiscuity",
                        promiscuity_col,
                        "alpha_exclusivity",
                        "beta_exclusivity",
                        exclusivity_col,
                    ]
                )
            )
            prom_lookup = (
                rep[[*key_cols, *metric_cols]]
                .drop_duplicates(subset=key_cols, keep="first")
            )
            key_df = pd.DataFrame({
                "_g": out[eff_donor_col].astype("string").str.strip(),
                "_a": out[alpha_col].astype("string").str.strip(),
                "_b": out[beta_col].astype("string").str.strip(),
            })
            lk_dict: dict[str, Any] = {
                "_g": prom_lookup[rep_donor].astype("string").str.strip(),
                "_a": prom_lookup[alpha_col].astype("string").str.strip(),
                "_b": prom_lookup[beta_col].astype("string").str.strip(),
            }
            for col_m in metric_cols:
                lk_dict[col_m] = prom_lookup[col_m].to_numpy()
            lk = pd.DataFrame(lk_dict).drop_duplicates(subset=["_g", "_a", "_b"], keep="first")
            merged = key_df.merge(lk, on=["_g", "_a", "_b"], how="left")
            int_cols = {"alpha_beta_promiscuity", "beta_alpha_promiscuity", promiscuity_col}
            for col_m in metric_cols:
                if col_m in int_cols:
                    out[col_m] = merged[col_m].fillna(1).astype(int).to_numpy()
                else:
                    out[col_m] = merged[col_m].fillna(1.0).astype(float).to_numpy()
        elif alpha_col in out.columns and beta_col in out.columns:
            metric_cols = list(
                dict.fromkeys(
                    [
                        "alpha_beta_promiscuity",
                        "beta_alpha_promiscuity",
                        promiscuity_col,
                        "alpha_exclusivity",
                        "beta_exclusivity",
                        exclusivity_col,
                    ]
                )
            )
            prom_lookup = (
                rep[[alpha_col, beta_col, *metric_cols]]
                .drop_duplicates(subset=[alpha_col, beta_col], keep="first")
            )
            key_df = pd.DataFrame({
                "_a": out[alpha_col].astype("string").str.strip(),
                "_b": out[beta_col].astype("string").str.strip(),
            })
            lk_dict_ab: dict[str, Any] = {
                "_a": prom_lookup[alpha_col].astype("string").str.strip(),
                "_b": prom_lookup[beta_col].astype("string").str.strip(),
            }
            for col_m in metric_cols:
                lk_dict_ab[col_m] = prom_lookup[col_m].to_numpy()
            lk = pd.DataFrame(lk_dict_ab).drop_duplicates(subset=["_a", "_b"], keep="first")
            merged = key_df.merge(lk, on=["_a", "_b"], how="left")
            int_cols = {"alpha_beta_promiscuity", "beta_alpha_promiscuity", promiscuity_col}
            for col_m in metric_cols:
                if col_m in int_cols:
                    out[col_m] = merged[col_m].fillna(1).astype(int).to_numpy()
                else:
                    out[col_m] = merged[col_m].fillna(1.0).astype(float).to_numpy()
        else:
            out[promiscuity_col] = 1
            out[exclusivity_col] = 1.0
    elif exclusivity_col not in out.columns and promiscuity_col not in out.columns:
        out = add_pairing_promiscuity(
            out,
            alpha_col=alpha_col,
            beta_col=beta_col,
            group_col=eff_donor_col,
            weight_col=weight_col,
        )
        if promiscuity_col not in out.columns:
            out[promiscuity_col] = 1
            out[exclusivity_col] = 1.0

    if exclusivity_col in out.columns:
        exclusivity = (
            pd.to_numeric(out[exclusivity_col], errors="coerce")
            .fillna(1.0)
            .clip(lower=0.0, upper=1.0)
        )
    else:
        k_max = pd.to_numeric(out[promiscuity_col], errors="coerce").fillna(1.0).clip(lower=1.0)
        exclusivity = 1.0 / k_max

    group_keys: list[str] | None = None
    if group_col is not None:
        raw_keys = [group_col] if isinstance(group_col, str) else list(group_col)
        present_keys = [k for k in raw_keys if k in out.columns]
        if present_keys:
            group_keys = present_keys

    pct_parts: list[pd.Series] = []
    for col in cols:
        asc = directions.get(col, "high") == "high"
        vals = pd.to_numeric(out[col], errors="coerce").replace([np.inf, -np.inf], np.nan)
        if group_keys is not None:
            pct = vals.groupby(
                [out[k] for k in group_keys], observed=True
            ).rank(method="average", pct=True, ascending=asc)
        else:
            pct = vals.rank(method="average", pct=True, ascending=asc)
        out[f"{col}{suffix}"] = pct * exclusivity
        pct_parts.append(pct)

    if combined_col is not None:
        mat = pd.concat(pct_parts, axis=1)
        mean_pct = mat.mean(axis=1, skipna=not require_complete)
        out[combined_col] = mean_pct * exclusivity

    return out


def prism_score(
    df: pd.DataFrame,
    *,
    predicates: list[FilterPredicate] | None = None,
    weights: list[float] | None = None,
    group_col: str | None = None,
    score_col: str = "prism_score",
    rank_col: str = "prism_rank",
) -> pd.DataFrame:
    """Compute the PRISM score: (weighted) mean of per-dimension percentile ranks.

    Each predicate contributes a lower-is-better percentile rank in [0, 1]
    (0 = best); PRISM averages them (optionally weighted) so a low score =
    a strong multi-criterion candidate. ``rank_col`` is the 1-based ordering
    (1 = best). When ``group_col`` is given, percentile ranks are computed
    within each group (e.g. per assay condition). Missing any dimension →
    NaN PRISM score (ranked last) — a clone we can't fully score isn't picked.
    Returns a copy with the two columns added.

    Delegates the composite to :func:`insilico_filter.average_percentile_rank`
    (the single row-wise PRISM engine) so this and the selection-path PRISM
    can't diverge.

    Note: the ``ppost_*`` dimensions are strongly anti-correlated with CDR3
    length (longer CDR3 -> lower Pgen/Ppost, ~0.9 |corr| for an order-2 k-mer),
    so those PRISM axes partly encode length, not just rarity. This is inherent
    to any generation-probability score; interpret accordingly.

    Raises if a predicate column is missing OR entirely NaN — PRISM on an
    unpopulated score (e.g. ppost never computed) would silently rank nothing.
    """
    predicates = predicates or PRISM_DEFAULT_PREDICATES
    missing = [p.score for p in predicates if p.score not in df.columns]
    if missing:
        raise ValueError(f"prism_score: missing predicate columns {missing}")
    all_nan = [p.score for p in predicates if not df[p.score].notna().any()]
    if all_nan:
        raise ValueError(
            f"prism_score: predicate column(s) {all_nan} are entirely NaN — "
            "every clone is unscorable so PRISM would rank nothing. Populate "
            "these scores (e.g. add_pgen_ppost / add_gex_signature_scores) first."
        )

    out = df.copy()
    scores = average_percentile_rank(
        out, predicates, group_col=group_col, weights=weights, require_complete=True,
    )
    out[score_col] = scores
    if group_col is not None and group_col in out.columns:
        out[rank_col] = out.groupby(group_col, observed=True)[score_col].rank(
            method="min", ascending=True, na_option="bottom",
        )
    else:
        out[rank_col] = scores.rank(method="min", ascending=True, na_option="bottom")
    return out


def select_prism(
    df: pd.DataFrame,
    *,
    k: int,
    group_col: str | None = None,
    score_col: str = "prism_score",
    selected_col: str = "prism_selected",
    **prism_kwargs,
) -> pd.DataFrame:
    """Compute PRISM and flag the top-``k`` clones (per group if given).

    Returns a copy with the PRISM columns plus a boolean ``selected_col``.
    """
    out = prism_score(df, group_col=group_col, score_col=score_col,
                      **prism_kwargs)
    if group_col is not None and group_col in out.columns:
        rank = out.groupby(group_col, observed=True)[score_col].rank(
            method="first", ascending=True, na_option="bottom",
        )
    else:
        rank = out[score_col].rank(method="first", ascending=True,
                                   na_option="bottom")
    out[selected_col] = out[score_col].notna() & (rank <= k)
    return out


def annotate_tcrs(
    df: pd.DataFrame,
    *,
    methods: list[str] | None = None,
    per_cell: pd.DataFrame | None = None,
    backend: str = "kmer",
    chains: tuple[str, ...] = ("alpha", "beta"),
    clone_col: str = "CDR3ab",
    group_col: str | None = None,
    donor_col: str | None = None,
    gex_prefix: str = "gex",
    species: str = "human",
) -> pd.DataFrame:
    """Add the requested annotation columns to a TCR table (#158)."""
    from .species import resolve_species

    sp = resolve_species(species, df=df, warn_mismatch=False)
    if methods is None:
        methods = ["pgen", "ppost", "promiscuity", "gex_signatures", "prism"]
    out = df.copy()
    if "pgen" in methods or "ppost" in methods or "prism" in methods:
        out = add_pgen_ppost(
            out, chains=chains, backend=backend,
            with_pgen=("pgen" in methods),
            with_ppost=("ppost" in methods or "prism" in methods),
            species=sp,
        )
    if "promiscuity" in methods:
        prom_group = (
            donor_col
            if donor_col is not None
            else ("donor" if "donor" in out.columns else None)
        )
        out = add_pairing_promiscuity(out, group_col=prom_group)
    if ("gex_signatures" in methods or "prism" in methods) and per_cell is not None:
        out = add_gex_signature_scores(
            out, per_cell, clone_col=clone_col, group_col=group_col,
            gex_prefix=gex_prefix, species=sp,
        )
    if "prism" in methods:
        have = [
            p.score
            for p in PRISM_DEFAULT_PREDICATES
            if p.score in out.columns and out[p.score].notna().any()
        ]
        if len(have) == len(PRISM_DEFAULT_PREDICATES):
            out = prism_score(out, group_col=group_col)
        else:
            logger.warning(
                "annotate_tcrs: PRISM needs populated %s; have only %s — skipping PRISM",
                [p.score for p in PRISM_DEFAULT_PREDICATES], have,
            )
    return out


import sys as _sys  # noqa: E402
import types as _types  # noqa: E402


class _CallableAnnotateTcrsModule(_types.ModuleType):
    """Allow ``tcrsift.annotate_tcrs(df, ...)`` even when the submodule
    object has been bound on the package by ``from tcrsift.annotate_tcrs import ...``."""

    def __call__(self, *args, **kwargs):
        return annotate_tcrs(*args, **kwargs)


_sys.modules[__name__].__class__ = _CallableAnnotateTcrsModule
