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

"""Gene-expression signatures as synthetic selection methods.

The selection language (:mod:`tcrsift.selection`) is method-agnostic — a
"method" is just a value in the per-``(clone, sample)`` table carrying a
tier + frequency. A method need not be a physical sort: this module scores
cells on a gene set, calls signature-positive cells, and emits them as a
**synthetic method** so the rules can use a signature like a sort.

Signatures are **signed** (``genes_up`` − ``genes_down``, so loss-of-naive
axes work). Canonical scoring (defaults): per gene, the z-score across
cells of ``log(1 + TPM)``, then the mean of those z-scores across the
signature (``combine="mean"`` instead averages the values directly).
Small "focal" and larger "broad" panels are offered per axis.

NOTE: a signature's *meaning* still depends on the sample source — e.g.
``TumorReactive`` (CD39/CD103/TOX) only reads "chronic in-situ antigen
exposure" in fresh tissue TILs, not in PBMC culture. That caveat lives in
each signature's ``description``; it is documentation, not an enforced
guard, so you can still score any signature on any data (and should, when
exploring). Gene memberships are literature-backed defaults for tuning.
"""

from __future__ import annotations

import logging
import re
from collections.abc import Iterable
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .signatures import (
    ANTIGEN_RESPONSE_GENES_HGNC,
    CYTOLYTIC_GENES_HGNC,
    EFFECTOR_GENES_HGNC,
    NAIVE_STEM_GENES_HGNC,
)

logger = logging.getLogger(__name__)

# TCR / Ig V-D-J-C *segment* transcripts. Including these in a signature or
# any feature set compared to clonotype / V-gene labels is circular — the
# receptor mRNA trivially "predicts" the receptor (#144). Matches V/D/J
# segments (require a trailing digit so TRADD/TRAF/IGF* don't match) and the
# C-region genes (TRAC, TRBC1/2, TRGC, TRDC, IGKC/IGLC, IGH[ADEGM]).
RECEPTOR_GENE_RE = re.compile(
    r"^(TR[ABGD][VDJ]\d|TR[ABGD]C[0-9]?$|IG[HKL][VDJ]\d|IGH[ADEGM](?:[1-4][A-C]?|P)?$|IG[KL]C[0-9]?$)",
    re.IGNORECASE,
)


def is_receptor_gene(symbol: object) -> bool:
    """True if ``symbol`` is a TCR/Ig V/D/J/C segment transcript (#144)."""
    return bool(RECEPTOR_GENE_RE.match(str(symbol)))


def strip_receptor_genes(genes) -> list[str]:
    """Drop TCR/Ig segment transcripts from a gene list (anti-leakage)."""
    return [g for g in genes if not is_receptor_gene(g)]


@dataclass(frozen=True)
class Signature:
    """A named, optionally-signed gene signature.

    ``genes_down`` subtracts (loss-of-naive etc.). ``panel`` is a
    "focal"/"broad" label for the small-vs-large variants. ``description``
    carries the biological caveat (e.g. which sample source it's meaningful
    in) as prose.

    ``units``, ``method`` and ``citation`` (#309) record how a *published*
    signature is meant to be scored, so heterogeneous signatures
    (MANAscore-style signed-z proxies vs. unweighted control-subtracted gene
    sets) can live in one registry and be dispatched correctly by
    :func:`score_by_name` rather than all being treated as weighted sums:

    - ``units`` — the input space the score is defined on: ``"log1p"``
      (log1p CP10K, the default), ``"cp10k"``, ``"scaled"`` or ``"ranks"``.
    - ``method`` — the scoring rule: ``"zscore"`` (mean of per-gene
      z-scores, the default and what :func:`score_signature` computes),
      ``"weighted_z"`` (signed-sum of per-gene z-scores / ``sqrt(n)`` — the
      transparent MANAscore proxy), or ``"geneset_enrichment"`` (Scanpy
      control-subtracted module score for published sets like NeoTCR4/8).
    - ``citation`` — the source paper (free text, incl. PMID).

    Defaults keep every pre-existing signature a plain ``zscore`` /
    ``log1p`` signature, so this is backward compatible.
    """

    name: str
    genes_up: tuple[str, ...]
    genes_down: tuple[str, ...] = ()
    panel: str = "focal"
    description: str = ""
    units: str = "log1p"
    method: str = "zscore"
    citation: str = ""

    @property
    def all_genes(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(self.genes_up + self.genes_down))


_INVARIANT_SIGNATURES = [
    Signature(
        "Proliferation", ("MKI67",), panel="focal",
        description="Recently divided (Ki-67).",
    ),
    Signature(
        "ProliferationBroad",
        ("MKI67", "TOP2A", "PCNA", "TYMS", "CCNB1", "CDK1", "BIRC5"),
        panel="broad", description="Cell-cycle / proliferation program.",
    ),
    Signature(
        "Cytolytic", CYTOLYTIC_GENES_HGNC, panel="focal",
        description="Canonical cytotoxic effector pair (Caushi/Krishna/Hanada).",
    ),
    Signature(
        "CytolyticBroad",
        ("PRF1", "GZMB", "GNLY", "NKG7", "GZMH", "GZMA", "KLRD1"),
        panel="broad", description="Broad cytotoxic-effector panel.",
    ),
    Signature(
        "Differentiated",
        EFFECTOR_GENES_HGNC,
        NAIVE_STEM_GENES_HGNC[:4],
        panel="broad",
        description="Effector−naïve differentiation contrast (up effector "
        "core, down naïve/stem). Best axis for separating antigen-expanded "
        "clones from naïve-like bystanders in in-vitro culture (#141): "
        "eff−naïve > effector-alone in every gate, both pilot cohorts.",
    ),
    Signature(
        "DifferentiatedBroad",
        (*EFFECTOR_GENES_HGNC, "GZMH", "GZMA", "KLRG1", "CX3CR1", "TBX21", "PRDM1"),
        NAIVE_STEM_GENES_HGNC,
        panel="broad",
        description="Broad effector−naïve contrast: extended effector program "
        "up, full naïve/stem program down.",
    ),
    Signature(
        "AcuteActivation", ANTIGEN_RESPONSE_GENES_HGNC, panel="focal",
        description="Recent antigen-response / proliferation axis (4-1BB + "
        "Ki-67). The newer clone-level compartment analysis found both genes "
        "positively associated with culture expansion (#303), while the "
        "earlier two-donor MART-1 pilot found the score lower in public "
        "TRAV12-2 clones (#142). Treat it as state evidence, not a standalone "
        "specificity or expansion call.",
    ),
]

# The two headline composites the pilot uses. Their descriptions note the
# sample source they're meaningful in — read with that in mind.

_COMPOSITE_SIGNATURES = [
    Signature(
        "TumorReactive",
        ("CXCL13", "ENTPD1", "PDCD1", "LAG3", "HAVCR2", "TIGIT", "TOX",
         "CTLA4", "ITGAE"),
        panel="broad",
        description="Chronic in-situ antigen engagement / tumor-reactive "
        "exhaustion (CD39/CXCL13 + exhaustion panel + CD103; Simoni/Duhen "
        "2018). Meaningful in fresh tumor TILs; reads as noise in PBMC culture.",
    ),
    Signature(
        "AntigenExperienced",
        EFFECTOR_GENES_HGNC,
        panel="broad",
        description="Effector program of antigen-experienced cells (IFNG + "
        "cytolytic core). Recomposed in #142 to keep this effector axis "
        "separate from TNFRSF9/MKI67 recent-response/proliferation state, "
        "which now lives in AcuteActivation and has context-dependent "
        "associations (#142/#303). For expansion, prefer the Differentiated "
        "(effector−naïve) axis.",
    ),
    Signature(
        "AIM", ("TNFRSF9", "TNFRSF4"), panel="focal",
        description="Transcriptional read-out of the AIM (activation-induced "
        "marker) assay: 4-1BB (CD137) + OX40 (CD134). The GEX analogue of an "
        "AIMpos sort — use it to check sort/transcriptome concordance.",
    ),
    Signature(
        "AIMBroad",
        ("TNFRSF9", "TNFRSF4", "CD69", "IL2RA", "CD40LG"),
        panel="broad",
        description="Broad AIM panel: 4-1BB, OX40, CD69, CD25 (IL2RA), "
        "CD40L. Surface activation markers used across AIM-assay variants.",
    ),
    Signature(
        "CirculatingMemory", ("GZMK", "IL7R"), ("CCR7",), panel="focal",
        description="Resting memory differentiation in blood "
        "(effector-memory up, naive down).",
    ),
]

SIGNATURES: dict[str, Signature] = {
    s.name: s for s in (_INVARIANT_SIGNATURES + _COMPOSITE_SIGNATURES)
}

# Mouse (*Mus musculus*) counterparts for signatures whose human gene list
# includes primate-restricted effectors (GNLY, GZMH) or human-CD8-biased CXCL13.
MOUSE_SIGNATURES: dict[str, Signature] = {
    **SIGNATURES,
    "CytolyticBroad": Signature(
        "CytolyticBroad",
        ("PRF1", "GZMB", "GZMC", "NKG7", "GZMA", "KLRD1", "FASL"),
        panel="broad",
        description="Broad murine cytotoxic-effector panel (Gzmc/Fasl in place of primate GNLY/GZMH).",
    ),
    "Differentiated": Signature(
        "Differentiated",
        ("IFNG", "GZMB", "PRF1", "NKG7", "GZMA"),
        ("TCF7", "LEF1", "CCR7", "SELL"),
        panel="broad",
        description="Murine effector−naïve differentiation contrast.",
    ),
    "DifferentiatedBroad": Signature(
        "DifferentiatedBroad",
        ("IFNG", "GZMB", "PRF1", "NKG7", "GZMA", "GZMC", "KLRG1",
         "CX3CR1", "TBX21", "PRDM1"),
        ("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "CD27", "CD28"),
        panel="broad",
        description="Broad murine effector−naïve contrast.",
    ),
    "TumorReactive": Signature(
        "TumorReactive",
        ("ENTPD1", "PDCD1", "LAG3", "HAVCR2", "TIGIT", "TOX",
         "CTLA4", "ITGAE", "CCL3", "CCL4"),
        panel="broad",
        description="Murine chronic in-situ tumor-reactive exhaustion program "
        "(CD39/CD103/TOX/CCL3/CCL4; replaces human T-cell CXCL13).",
    ),
    "AntigenExperienced": Signature(
        "AntigenExperienced",
        ("IFNG", "GZMB", "PRF1", "NKG7", "GZMA"),
        panel="broad",
        description="Murine effector program of antigen-experienced cells.",
    ),
}

# Convenience grouping of the headline selection composites. Differentiated
# (eff−naïve) is the best axis for in-vitro antigen-expanded clones (#141);
# AntigenExperienced is its effector-only subset; TumorReactive is for fresh
# tumor TILs.
SELECTION_SIGNATURES: dict[str, Signature] = {
    "Differentiated": SIGNATURES["Differentiated"],
    "TumorReactive": SIGNATURES["TumorReactive"],
    "AntigenExperienced": SIGNATURES["AntigenExperienced"],
}

MOUSE_SELECTION_SIGNATURES: dict[str, Signature] = {
    "Differentiated": MOUSE_SIGNATURES["Differentiated"],
    "TumorReactive": MOUSE_SIGNATURES["TumorReactive"],
    "AntigenExperienced": MOUSE_SIGNATURES["AntigenExperienced"],
}


def signatures_for_species(
    species: str = "human",
    *,
    include_neoantigen: bool = False,
) -> dict[str, Signature]:
    """Return signature registry for ``'human'`` or ``'mouse'``."""
    from .species import normalize_species

    base = MOUSE_SIGNATURES if normalize_species(species) == "mouse" else SIGNATURES
    if include_neoantigen:
        return {**base, **NEOANTIGEN_SIGNATURES}
    return dict(base)


@dataclass(frozen=True)
class SignatureGuidance:
    """Honest per-signature usage map (#145).

    ``tier`` is one of ``"recommended"`` (reproducible across donors),
    ``"situational"`` (useful but document, don't default), or
    ``"wrong_biology"`` (reads as noise in the wrong sample source).
    ``use_for`` is what the signature actually discriminates; ``note`` is the
    honest reproducibility caveat from the B1-2/B1-3 pilot.
    """

    tier: str
    use_for: str
    note: str


# What each signature is genuinely good for — so users don't reach for RNA
# where the *sequence* (Pgen/Ppost, #143) is the right tool. Derived from the
# B1-2/B1-3 MART-1 in-vitro-expansion pilot (#145).
SIGNATURE_GUIDANCE: dict[str, SignatureGuidance] = {
    "Differentiated": SignatureGuidance(
        "recommended",
        "clonal expansion — which clones expanded in culture",
        "Best RNA axis for expansion: effector−naïve contrast separates "
        "expanded vs rare clones at AUROC up to 0.85, reproducible across "
        "donors (#141).",
    ),
    "AcuteActivation": SignatureGuidance(
        "recommended",
        "recent antigen response / proliferation; pilot publicness correlate",
        "TNFRSF9/MKI67 were consistently lower in public TRAV12-2 clones in "
        "the two-donor MART-1 pilot (#142), but both positively tracked culture "
        "expansion in the later compartment analysis (#303). The context "
        "difference is why this remains supporting state evidence rather than "
        "a standalone specificity filter.",
    ),
    "AntigenExperienced": SignatureGuidance(
        "situational",
        "effector program of antigen-experienced cells",
        "Effector core (IFNG + cytolytic); correlated with an AIM sort by "
        "construction. Prefer Differentiated for the expansion question (#142).",
    ),
    "Cytolytic": SignatureGuidance(
        "situational",
        "cytotoxic effector program",
        "Effector readout; overlaps the effector pole of Differentiated.",
    ),
    "AIM": SignatureGuidance(
        "situational",
        "transcriptional analogue of an AIMpos sort",
        "Use to check sort/transcriptome concordance; correlated with an AIM "
        "sort by construction, not an independent axis.",
    ),
    "TumorReactive": SignatureGuidance(
        "wrong_biology",
        "fresh tumor TILs only",
        "Chronic in-situ exhaustion biology (CD39/CXCL13/TOX/CD103) — reads "
        "as noise in short PBMC culture. Meaningful only in fresh tissue TILs.",
    ),
}

# The headline limitation to state wherever signatures are offered for
# *selection* (#145). RNA does not reproducibly recover the
# precursor-frequency / cross-reactivity axis.
RNA_REPRODUCIBILITY_NOTE = (
    "RNA does not reproducibly recover the precursor-frequency / "
    "cross-reactivity axis: most signatures flip direction between donors, "
    "and a cross-donor-validated transcriptome classifier (TCR genes removed) "
    "reaches only AUROC ~0.62–0.69 for publicness, on a diffuse "
    "non-interpretable gene set. For high-specificity / low-cross-reactivity "
    "selection, use Pgen/Ppost + sequence features (tcrsift.seqprob, #143), "
    "not RNA. RNA is for differentiation / expansion state, not specificity. "
    "Methodology: do NOT fit/trim signatures on the selection target — with "
    "n=2 donors per-gene direction consistency is ~chance, so trimming to the "
    "genes that separate a label here is overfitting; refine from curated "
    "external references and validate cross-donor."
)


def recommended_signatures() -> list[str]:
    """Names of the reproducible-across-donors signatures (#145)."""
    return [
        name for name, g in SIGNATURE_GUIDANCE.items()
        if g.tier == "recommended"
    ]


def expression_frame_from_adata(
    adata, genes, *, layer: str | None = None, on_missing: str = "error",
) -> pd.DataFrame:
    """Extract a cells × genes (symbol-keyed) expression frame from AnnData.

    Symbol resolution goes through the shared
    :func:`tcrsift.genes.adata_symbol_array` (a var symbol-column, symbol
    ``var_names``, or Ensembl ``var_names`` → HGNC via pyensembl) — the one
    path used across the library, not a bespoke copy. Densifies the
    requested columns only; duplicate symbols collapse to the highest-mean
    copy.

    ``on_missing`` governs requested genes absent from the matrix:
    ``"error"`` (default) raises — scoring a signature on a panel that
    can't measure all its genes silently changes the signature's meaning,
    so we fail loud; ``"warn"`` logs and omits; ``"ignore"`` omits silently.
    """
    from scipy.sparse import issparse

    from .genes import adata_symbol_array, harmonize_gene_symbols

    sym_upper = harmonize_gene_symbols(adata_symbol_array(adata), genes)

    X = adata.layers[layer] if layer is not None else adata.X
    cols: dict[str, np.ndarray] = {}
    missing: list[str] = []
    for g in genes:
        idx = np.where(sym_upper == str(g).upper())[0]
        if idx.size == 0:
            missing.append(g)
            continue
        if idx.size > 1:
            means = _column_nanmean(X, idx)
            idx = idx[[int(np.argmax(means))]]
        col = X[:, idx[0]]
        cols[g] = (
            np.asarray(col.todense()).ravel() if issparse(X)
            else np.asarray(col).ravel()
        )
    if missing:
        msg = (
            f"expression_frame_from_adata: {len(missing)} gene(s) not found "
            f"in the expression matrix: {missing}"
        )
        if on_missing == "error":
            raise KeyError(msg)
        if on_missing == "warn":
            logger.warning("%s", msg)
    return pd.DataFrame(cols, index=adata.obs_names.astype(str))


def _combine_block(
    expr: pd.DataFrame,
    genes: list[str],
    combine: str,
    background: pd.DataFrame | None = None,
    log1p: bool = True,
) -> pd.Series:
    if not genes:
        return pd.Series(0.0, index=expr.index)
    sub = expr[genes].astype(float)
    if log1p:
        sub = pd.DataFrame(
            np.log1p(sub.to_numpy(dtype=float)), index=sub.index, columns=sub.columns
        )  # log(1 + TPM)
    if combine == "zscore":
        # Standardize each gene across cells against the BACKGROUND
        # population's mean/sd (default: the input cells themselves), then
        # average the per-gene z-scores — the "mean of z-scores". Pass a
        # background frame to z-score against a defined reference (full
        # dataset, a control population, or per-sample).
        ref = (background if background is not None else expr)[genes].astype(float)
        if log1p:
            ref = pd.DataFrame(
                np.log1p(ref.to_numpy(dtype=float)), index=ref.index, columns=ref.columns
            )
        mu = ref.mean(axis=0)
        sd = ref.std(axis=0, ddof=0).replace(0.0, 1.0)
        sub = (sub - mu) / sd
    elif combine == "mean":
        pass  # mean of log1p(TPM), or raw TPM when log1p=False
    else:
        raise ValueError(
            f"score_signature: unknown combine={combine!r} (expected 'zscore' or 'mean')"
        )
    return sub.mean(axis=1)


def _align_groups_positional(
    groups: pd.Series, target_index: pd.Index, caller: str
) -> np.ndarray:
    """Align ``groups`` to ``target_index`` (index-aware when unique, positional when duplicated)."""
    if isinstance(groups, pd.Series):
        if len(groups) == len(target_index) and groups.index.equals(target_index):
            return np.asarray(groups, dtype=object)
        if target_index.is_unique and groups.index.is_unique:
            return np.asarray(groups.reindex(target_index), dtype=object)
    if len(groups) == len(target_index):
        return np.asarray(groups, dtype=object)
    raise ValueError(
        f"{caller}: groups length ({len(groups)}) != target rows ({len(target_index)}) "
        "with non-unique indices"
    )


def score_signature(
    expr: pd.DataFrame,
    signature: Signature,
    *,
    combine: str = "zscore",
    log1p: bool = True,
    background: pd.DataFrame | None = None,
    groups: pd.Series | None = None,
    on_missing: str = "error",
) -> pd.Series:
    """Per-cell signed signature score from a cells × genes (TPM) frame.

    Canonical scoring (defaults): for each gene, take the **z-score across
    cells of ``log(1 + TPM)``**, then average those z-scores across the
    signature's genes — ``score = mean_z(genes_up) − mean_z(genes_down)``.

    ``combine``:
    - ``"zscore"`` (default) — mean of per-gene z-scores; genes contribute
      equally regardless of baseline.
    - ``"mean"`` — mean of the per-gene values (``log1p`` still applies
      unless disabled); absolute scale, high-expression genes dominate.

    ``log1p`` (default True) applies ``log(1+x)`` before scoring — pass
    TPM/normalized counts. Set False if the input is already log-space.
    ``background`` is the population whose per-gene mean/sd define the
    z-score (``"zscore"`` only); defaults to the input cells — pass the
    full dataset / a control population / a per-sample slice to set the
    reference explicitly.

    ``groups`` (per-cell labels aligned to ``expr.index``) z-scores each
    gene **within each group** — the per-condition baseline (#144): scoring
    against the whole pooled set is biased when donor × sort composition
    differs. Mutually exclusive with ``background``.

    ``on_missing`` governs signature genes absent from ``expr`` (and
    ``background``): ``"error"`` (default) **raises** — a partial panel is a
    different signature, so we never silently degrade it; ``"warn"`` scores
    on the present genes with a warning; ``"ignore"`` scores silently.

    Raises if a signature gene is a TCR/Ig receptor transcript (#144): such
    a "signature" is circular against clonotype/V-gene labels.
    """
    receptor = [g for g in signature.all_genes if is_receptor_gene(g)]
    if receptor:
        raise ValueError(
            f"score_signature[{signature.name}]: signature includes TCR/Ig "
            f"receptor transcripts {receptor} — scoring these against "
            "clonotype/V-gene labels is circular. Remove them "
            "(see strip_receptor_genes)."
        )
    # Per-condition baseline: z-score within each group positionally so duplicate
    # 10x barcodes across concatenated samples never raise on .reindex / .loc.
    if groups is not None:
        if background is not None:
            raise ValueError("score_signature: pass groups OR background, not both")
        g_arr = _align_groups_positional(groups, expr.index, "score_signature")
        out_vals = np.full(len(expr), np.nan, dtype=float)
        pos_s = pd.Series(g_arr)
        for _, grp_idx in pos_s.groupby(pos_s, observed=True).groups.items():
            pos_arr = np.asarray(grp_idx, dtype=int)
            sub_scores = score_signature(
                expr.iloc[pos_arr], signature, combine=combine, log1p=log1p,
                on_missing=on_missing,
            )
            out_vals[pos_arr] = sub_scores.to_numpy(dtype=float)
        return pd.Series(out_vals, index=expr.index)
    cols = set(expr.columns)
    if background is not None:
        cols &= set(background.columns)
    # Anti-leakage guard: drop TCR/Ig receptor segment transcripts (#144).
    dropped_rec = [g for g in signature.all_genes if is_receptor_gene(g)]
    if dropped_rec:
        logger.warning(
            "score_signature[%s]: dropping receptor segment gene(s): %s",
            signature.name,
            dropped_rec,
        )
    up = [g for g in signature.genes_up if g in cols and not is_receptor_gene(g)]
    down = [g for g in signature.genes_down if g in cols and not is_receptor_gene(g)]
    missing = [g for g in signature.all_genes if g not in cols and not is_receptor_gene(g)]
    if missing:
        msg = (
            f"score_signature[{signature.name}]: required gene(s) have no "
            f"expression in the input: {missing}"
        )
        if on_missing == "error":
            raise KeyError(msg)
        if on_missing == "warn":
            logger.warning("%s", msg)
        # "ignore": score on what's present
    if not up and not down:
        return pd.Series(0.0, index=expr.index)
    return (
        _combine_block(expr, up, combine, background, log1p)
        - _combine_block(expr, down, combine, background, log1p)
    )


def _largest_gap_cutoff(
    values: np.ndarray, *, search_top: float = 0.5, min_gap_ratio: float = 3.0,
) -> float:
    # The gap is sought only within the top ``search_top`` fraction so the
    # cut lands high (a minority "above the rest"), not at a low outlier.
    # Consequence: a cluster larger than ``search_top`` of cells has its
    # separating gap below the window and won't be found — raise
    # ``search_top`` for a signature expected to be broadly positive.
    v = np.sort(values)[::-1]  # descending
    n = len(v)
    if n < 2:
        return float(v[0]) if n else float("inf")
    k = max(2, int(np.ceil(n * search_top)))
    top = v[:k]
    gaps = top[:-1] - top[1:]
    i = int(np.argmax(gaps))
    largest = float(gaps[i])
    # "Clusters above the others" only if the top gap stands out vs the
    # typical spacing; on a smooth distribution there is no distinct high
    # cluster, so return a cutoff above the max → empty positive set
    # (rather than slicing off an arbitrary top few).
    # Typical spacing = median of ALL consecutive drops (the bulk gap). Using
    # only positive drops would be skewed by ties (e.g. many zero-expression
    # cells) into a too-strict floor; the bulk median is ~0 then, so a real
    # cluster above the zeros is still picked.
    drops = -np.diff(v)  # consecutive drops over the full sorted array (≥0)
    typical = float(np.median(drops)) if drops.size else 0.0
    if typical > 0 and largest < min_gap_ratio * typical:
        return float("inf")
    return float((top[i] + top[i + 1]) / 2.0)


def _otsu_cutoff(values: np.ndarray) -> float:
    v = np.sort(values)
    n = len(v)
    if n < 2:
        return float(v[0]) if n else float("inf")
    csum = np.cumsum(v)
    total = csum[-1]
    best_t, best_var = float((v[0] + v[-1]) / 2.0), -1.0
    for i in range(1, n):
        w0 = i / n
        m0 = csum[i - 1] / i
        m1 = (total - csum[i - 1]) / (n - i)
        var = w0 * (1.0 - w0) * (m0 - m1) ** 2
        if var > best_var:
            best_var = var
            best_t = float((v[i - 1] + v[i]) / 2.0)
    return best_t


def call_positive(
    scores: pd.Series,
    *,
    method: str = "quantile",
    quantile: float | None = 0.75,
    threshold: float | None = None,
    search_top: float = 0.5,
    min_gap_ratio: float = 3.0,
) -> pd.Series:
    """Boolean positive call over any score Series (cells or clones).

    ``method``: ``"quantile"`` (fixed top fraction), ``"gap"`` (adaptive —
    largest gap in the top of the sorted scores → the separated high
    cluster; returns **none** when no gap stands out by ``min_gap_ratio``×
    the typical spacing, i.e. no distinct cluster), or ``"otsu"`` (adaptive
    bimodal split). Explicit ``threshold`` overrides ``method``.

    ``search_top`` (``"gap"`` only) bounds where the gap is sought to the
    top fraction of cells, so the positive set is a minority "above the
    rest". A positive cluster larger than ``search_top`` won't be found —
    raise it (e.g. 0.8) for a signature expected to be broadly positive.
    """
    arr = scores.to_numpy(dtype=float)
    # Compute the cutoff over finite scores only. A single NaN otherwise
    # propagates through np.quantile / Otsu / largest-gap into a NaN cutoff,
    # making ``scores > cut`` False for EVERY cell — silently emptying the whole
    # signature's positive set. NaN scores still never count as positive because
    # the final ``scores > cut`` comparison is False for them.
    finite = arr[np.isfinite(arr)]
    if threshold is not None:
        cut = float(threshold)
    elif finite.size == 0:
        return pd.Series(False, index=scores.index)
    elif method == "quantile":
        if quantile is None:
            raise ValueError("call_positive(method='quantile') needs quantile")
        cut = float(np.quantile(finite, quantile))
    elif method == "gap":
        cut = _largest_gap_cutoff(finite, search_top=search_top, min_gap_ratio=min_gap_ratio)
    elif method == "otsu":
        cut = _otsu_cutoff(finite)
    else:
        raise ValueError(
            f"call_positive: unknown method {method!r} "
            "(expected 'quantile', 'gap', or 'otsu')"
        )
    return scores > cut


def signature_methods_long(
    obs: pd.DataFrame,
    positive_by_signature: dict[str, pd.Series],
    *,
    clone_col: str = "CDR3ab",
    sample_col: str = "sample",
) -> pd.DataFrame:
    """Emit signature-positive cells as synthetic clone-sample-long rows.

    Per signature, positive cells aggregate per ``(clone, sample)`` into a
    row shaped like :func:`tcrsift.clonotype.build_clone_sample_long`
    output — ``(CDR3ab, sample, method=<signature>, cells, frequency)`` —
    ready to concat with the real table.
    """
    cols = [clone_col, sample_col, "method", "cells", "frequency"]
    frames: list[pd.DataFrame] = []
    for sig, positive in positive_by_signature.items():
        if len(positive) == len(obs) and positive.index.equals(obs.index):
            mask = positive.fillna(False).to_numpy(dtype=bool)
        elif obs.index.is_unique and positive.index.is_unique:
            mask = positive.reindex(obs.index, fill_value=False).to_numpy(dtype=bool)
        elif len(positive) == len(obs):
            mask = positive.fillna(False).to_numpy(dtype=bool)
        else:
            raise ValueError(
                f"signature_methods_long: positive mask length ({len(positive)}) "
                f"!= obs length ({len(obs)}) on non-unique index"
            )
        pos = obs.iloc[np.flatnonzero(mask)][[clone_col, sample_col]].dropna()
        if not pos.empty:
            c_str = pos[clone_col].astype(str).str.strip()
            valid_clone = (c_str != "") & (c_str != "_") & ~c_str.str.startswith("_") & ~c_str.str.endswith("_")
            pos = pos[valid_clone]
        if pos.empty:
            continue
        counts = (
            pos.groupby([clone_col, sample_col], observed=True)
            .size().rename("cells").reset_index()
        )
        totals = counts.groupby(sample_col, observed=True)["cells"].transform("sum")
        counts["frequency"] = counts["cells"] / totals
        counts["method"] = sig
        frames.append(counts[cols])
    if not frames:
        return pd.DataFrame(columns=cols)
    return pd.concat(frames, ignore_index=True)


def build_signature_methods(
    expr: pd.DataFrame,
    obs: pd.DataFrame,
    *,
    signatures: Iterable[Signature | str] | None = None,
    combine: str = "zscore",
    log1p: bool = True,
    background: pd.DataFrame | None = None,
    background_by: str | None = None,
    positive_method: str = "gap",
    quantile: float = 0.75,
    on_missing: str = "error",
    clone_col: str = "CDR3ab",
    sample_col: str = "sample",
    species: str = "human",
) -> pd.DataFrame:
    """Score → call-positive → emit synthetic-method rows for each signature.

    ``signatures`` is an iterable of :class:`Signature` (or names in
    :data:`SIGNATURES`), defaulting to :data:`SELECTION_SIGNATURES` (or
    :data:`MOUSE_SELECTION_SIGNATURES` when ``species="mouse"``). Each is
    scored (z-score of log1p TPM, mean across genes), thresholded
    (``positive_method``: ``gap``/``otsu``/``quantile``), and emitted as a
    synthetic method ready to concat with the real clone-sample-long table.
    ``on_missing`` (default ``"error"``) forbids scoring a signature whose
    genes aren't all in ``expr`` — see :func:`score_signature`.

    ``background_by`` names an ``obs`` column (e.g. ``"sample"``) to use as
    the per-condition z-score baseline (#144): each gene is standardized
    within each group rather than against the pooled cells.
    """
    from .species import normalize_species

    sp = normalize_species(species)
    reg = signatures_for_species(sp)
    if signatures is None:
        signatures = (
            MOUSE_SELECTION_SIGNATURES.values()
            if sp == "mouse"
            else SELECTION_SIGNATURES.values()
        )
    resolved = [
        reg[s] if isinstance(s, str) else s for s in signatures
    ]
    groups = obs[background_by] if background_by is not None else None
    positive_by_signature: dict[str, pd.Series] = {}
    for sig in resolved:
        scores = score_signature(
            expr, sig, combine=combine, log1p=log1p, background=background,
            groups=groups, on_missing=on_missing,
        )
        positive_by_signature[sig.name] = call_positive(
            scores, method=positive_method, quantile=quantile,
        )
    return signature_methods_long(
        obs, positive_by_signature, clone_col=clone_col, sample_col=sample_col,
    )


# --------------------------------------------------------------------------- #
# Neoantigen-reactivity signature registry + dispatcher (#309)
# --------------------------------------------------------------------------- #
# The published neoantigen-reactivity signatures are NOT interchangeable
# weighted gene sums — MANAscore is a signed 3-gene model, NeoTCR4/8 are
# unweighted gene sets. The registry records TCRsift's scoring
# structure (genes, sign, input units, scoring method, citation); the
# dispatcher below routes each to the matching scorer so a caller can just say
# ``score_by_name(adata, "manascore")`` and get the right thing.
from .signatures import (  # noqa: E402  (deferred: pure-data module, no cycle)
    DUHEN_CD39_CD103_HGNC,
    HANADA_CD8_DOWN_HGNC,
    HANADA_CD8_UP_HGNC,
    MANASCORE_DOWN_HGNC,
    MANASCORE_UP_HGNC,
    MENG_TR30_GENES_HGNC,
    NEOTCR4_GENES_HGNC,
    NEOTCR8_GENES_HGNC,
    NEOTCRPBL_GENES_HGNC,
    OLIVEIRA_TUMORSPECIFIC_DOWN_HGNC,
    OLIVEIRA_TUMORSPECIFIC_UP_HGNC,
    TRTPRED_DOWN_HGNC,
    TRTPRED_UP_HGNC,
    VANDERLEUN_TRT_HGNC,
)

NEOANTIGEN_SIGNATURES: dict[str, Signature] = {
    "MANAscore": Signature(
        "MANAscore",
        MANASCORE_UP_HGNC,
        MANASCORE_DOWN_HGNC,
        panel="focal",
        units="log1p",
        method="weighted_z",
        citation="Zeng/Smith, Nat Commun 2025 (PMID 39900903)",
        description="Transparent signed-z proxy for MANAscore: "
        "(z(CXCL13)+z(ENTPD1)-z(IL7R))/sqrt(3) on log1p CP10K. The published "
        "model is a trained RF+linear ensemble with NO closed-form per-gene "
        "weights; only the gene directions (+CXCL13,+ENTPD1,-IL7R) and input "
        "units (log-normalized) are reproducible, and that is what this scores. "
        "The faithful pickled ensemble is deliberately NOT shipped "
        "(deserializing a third-party pickle is an arbitrary-code-execution "
        "risk).",
    ),
    "NeoTCR8": Signature(
        "NeoTCR8",
        NEOTCR8_GENES_HGNC,
        panel="broad",
        units="log1p",
        method="geneset_enrichment",
        citation="Lowery/Rosenberg, Science 2022 (PMID 35113651)",
        description="243-gene CD8 neoantigen-reactive set (Table S10). An "
        "unweighted gene set scored here with Scanpy's expression-matched "
        "control subtraction. This is not the paper's scGSEA implementation "
        "and does not inherit its thresholds.",
    ),
    "NeoTCR4": Signature(
        "NeoTCR4",
        NEOTCR4_GENES_HGNC,
        panel="broad",
        units="log1p",
        method="geneset_enrichment",
        citation="Lowery/Rosenberg, Science 2022 (PMID 35113651)",
        description="40-gene CD4 neoantigen-reactive set (Table S10). An "
        "unweighted gene set scored here with Scanpy's expression-matched "
        "control subtraction, not the paper's scGSEA implementation.",
    ),
    "NeoTCR_PBL": Signature(
        "NeoTCR_PBL",
        NEOTCRPBL_GENES_HGNC,
        panel="broad",
        units="log1p",
        method="geneset_enrichment",
        citation="Yossef/Rosenberg, Cancer Cell 2023 (PMID 38039963)",
        description="151-gene signature of circulating (peripheral-blood) "
        "neoantigen-reactive CD8 T cells (cluster C9, avg_log2FC>=0.5; Table "
        "S2D). An unweighted gene set scored here with Scanpy's expression-matched "
        "control subtraction. Distinct from "
        "Lowery's TIL-derived NeoTCR8/4 — a separate blood-derived signature.",
    ),
    "Duhen_CD39_CD103": Signature(
        "Duhen_CD39_CD103",
        DUHEN_CD39_CD103_HGNC,
        panel="focal",
        units="log1p",
        method="zscore",
        citation="Duhen et al., Nat Commun 2018 (PMID 30006565)",
        description="Transcriptional readout of the canonical CD39+ CD103+ "
        "(ENTPD1 + ITGAE) double-positive tumor-reactive CD8 TIL gate. "
        "Meaningful in fresh solid-tumor TILs; omits CXCL13 and exhaustion checkpoints.",
    ),
    "VanDerLeun_TRT": Signature(
        "VanDerLeun_TRT",
        VANDERLEUN_TRT_HGNC,
        panel="broad",
        units="log1p",
        method="zscore",
        citation="van der Leun/Thommen/Schumacher, Nat Rev Cancer 2020 (PMID 32024970)",
        description="9-gene pan-cancer dysfunctional/tumor-reactive CD8 TIL core "
        "(CXCL13, TNFRSF9, LAG3, PDCD1, HAVCR2, ITGAE, ENTPD1, TNFRSF4, MKI67). "
        "Differs from TCRsift's TumorReactive by including AIM/proliferation "
        "(TNFRSF9, TNFRSF4, MKI67) instead of TIGIT, TOX, CTLA4.",
    ),
    "Hanada_CD8": Signature(
        "Hanada_CD8",
        HANADA_CD8_UP_HGNC,
        HANADA_CD8_DOWN_HGNC,
        panel="broad",
        units="log1p",
        method="zscore",
        citation="Hanada/Yang, Cancer Cell 2022 (PMID 35452604)",
        description="Signed 32-gene (27 up / 5 down) NSCLC neoantigen-reactive "
        "CD8 TIL transcriptome signature (Fig. S4D; scored as mean_z(up) - mean_z(down)).",
    ),
    "Oliveira_TumorSpecific": Signature(
        "Oliveira_TumorSpecific",
        OLIVEIRA_TUMORSPECIFIC_UP_HGNC,
        OLIVEIRA_TUMORSPECIFIC_DOWN_HGNC,
        panel="broad",
        units="log1p",
        method="zscore",
        citation="Oliveira/Wu, Nature 2021 (PMID 34290406)",
        description="Signed 98-gene (72 non-TCR up / 26 virus-specific down) "
        "melanoma tumor-specific vs virus-specific CD8 TIL signature (Table S6; "
        "TRAV21 and TRBV11-2 stripped per anti-leakage guard #144).",
    ),
    "Meng_TR30": Signature(
        "Meng_TR30",
        MENG_TR30_GENES_HGNC,
        panel="broad",
        units="log1p",
        method="geneset_enrichment",
        citation="Meng/Offringa, Sci Transl Med 2023 (PMID 37967201)",
        description="30-gene PDAC tumor-reactive CD8 TIL signature (TR30). "
        "Scored here with Scanpy's expression-matched control subtraction "
        "(UCell in the original paper).",
    ),
    "TRTpred": Signature(
        "TRTpred",
        TRTPRED_UP_HGNC,
        TRTPRED_DOWN_HGNC,
        panel="broad",
        units="log1p",
        method="zscore",
        citation="Pétremand/Coukos/Harari, Nat Biotechnol 2025 (PMID 38714897)",
        description="Signed 179-gene (90 up / 89 non-Ig down) pan-cancer CD8 "
        "tumor-reactive TIL signature (Table S4; IGLV2-14 stripped per #144). "
        "Scored here as signed mean_z(up) - mean_z(down) (Singscore in paper).",
    ),
}


def _combined_signature_registry(species: str = "human") -> dict[str, Signature]:
    """All known signatures: the selection composites + the neoantigen set."""
    return signatures_for_species(species, include_neoantigen=True)


def _lookup_signature(
    name,
    registry: dict[str, Signature] | None = None,
    *,
    species: str = "human",
) -> Signature:
    if isinstance(name, Signature):
        return name
    reg = registry if registry is not None else _combined_signature_registry(species)
    if name in reg:
        return reg[name]
    # Case-insensitive fallback so "manascore" resolves to "MANAscore".
    lower = {k.lower(): v for k, v in reg.items()}
    key = str(name).lower()
    if key in lower:
        return lower[key]
    raise KeyError(
        f"score_by_name: unknown signature {name!r}; known: {sorted(reg)}"
    )


def score_weighted_z(
    expr: pd.DataFrame,
    signature: Signature,
    *,
    log1p: bool = True,
    background: pd.DataFrame | None = None,
    groups: pd.Series | None = None,
    on_missing: str = "ignore",
) -> pd.Series:
    """Signed-sum-of-z score (MANAscore-style): ``sum(sign * z_g) / sqrt(n)``."""
    if groups is not None:
        if background is not None:
            raise ValueError("score_weighted_z: pass groups OR background, not both")
        g_arr = _align_groups_positional(groups, expr.index, "score_weighted_z")
        out_vals = np.full(len(expr), np.nan, dtype=float)
        pos_s = pd.Series(g_arr)
        for _, grp_idx in pos_s.groupby(pos_s, observed=True).groups.items():
            pos_arr = np.asarray(grp_idx, dtype=int)
            out_vals[pos_arr] = score_weighted_z(
                expr.iloc[pos_arr], signature, log1p=log1p, on_missing=on_missing
            ).to_numpy(dtype=float)
        return pd.Series(out_vals, index=expr.index)

    cols = set(expr.columns)
    if background is not None:
        cols &= set(background.columns)
    # Anti-leakage guard: drop TCR/Ig receptor segment transcripts (#144).
    dropped_rec = [g for g in signature.all_genes if is_receptor_gene(g)]
    if dropped_rec:
        logger.warning(
            "score_weighted_z[%s]: dropping receptor segment gene(s): %s",
            signature.name,
            dropped_rec,
        )
    up = [g for g in signature.genes_up if g in cols and not is_receptor_gene(g)]
    down = [g for g in signature.genes_down if g in cols and not is_receptor_gene(g)]
    missing = [g for g in signature.all_genes if g not in cols and not is_receptor_gene(g)]
    if missing:
        msg = f"score_weighted_z[{signature.name}]: missing gene(s): {missing}"
        if on_missing == "error":
            raise KeyError(msg)
        if on_missing == "warn":
            logger.warning("%s", msg)
    genes = up + down
    if not genes:
        return pd.Series(0.0, index=expr.index)
    sub = expr[genes].astype(float)
    ref = (background if background is not None else expr)[genes].astype(float)
    if log1p:
        sub = pd.DataFrame(
            np.log1p(sub.to_numpy(dtype=float)), index=sub.index, columns=sub.columns
        )
        ref = pd.DataFrame(
            np.log1p(ref.to_numpy(dtype=float)), index=ref.index, columns=ref.columns
        )
    mu = ref.mean(axis=0)
    sd = ref.std(axis=0, ddof=0).replace(0.0, 1.0)
    z = (sub - mu) / sd
    signs = pd.Series(
        {**{g: 1.0 for g in up}, **{g: -1.0 for g in down}}
    ).reindex(genes)
    return z.mul(signs, axis=1).sum(axis=1, min_count=1) / np.sqrt(len(genes))


def _matrix_scale_stats(mat) -> tuple[float, float, bool]:
    """Return ``(x_min, x_max, is_int_like)`` over finite entries for sparse or dense matrices.

    Avoids dense ``ndarray.data`` (a memoryview of full rows) and ignores NaNs so
    a single missing value does not disable raw-count CP10K + log1p detection.
    """
    from scipy.sparse import issparse

    if issparse(mat):
        raw_vals = np.asarray(mat.data, dtype=float)
        has_implicit_zeros = mat.nnz < (mat.shape[0] * mat.shape[1])
    else:
        raw_vals = np.asarray(mat, dtype=float).ravel()
        has_implicit_zeros = False

    finite = raw_vals[np.isfinite(raw_vals)]
    if finite.size == 0:
        return (0.0, 0.0, False)
    x_min = float(finite.min())
    x_max = float(finite.max())
    if has_implicit_zeros:
        x_min = min(x_min, 0.0)
        x_max = max(x_max, 0.0)
    sample_vals = finite[: min(finite.size, 10000)]
    is_int_like = sample_vals.size > 0 and bool(
        np.allclose(sample_vals, np.round(sample_vals), atol=1e-4)
    )
    return (x_min, x_max, is_int_like)


def _column_nanmean(X, col_indices: np.ndarray) -> np.ndarray:
    """Compute NaN-safe column means for ``X[:, col_indices]`` (sparse or dense) without warnings."""
    from scipy.sparse import issparse

    sub = X[:, col_indices]
    arr = sub.toarray().astype(float, copy=False) if issparse(sub) else np.asarray(sub, dtype=float)
    finite = np.isfinite(arr)
    counts = finite.sum(axis=0)
    sums = np.where(finite, arr, 0.0).sum(axis=0)
    return np.where(counts > 0, sums / np.where(counts > 0, counts, 1), -np.inf)


def _score_genes_adata(
    adata,
    genes,
    *,
    on_missing: str = "warn",
    layer: str | None = None,
    groups: pd.Series | None = None,
    apply_log1p: bool = False,
    explicit_log1p: bool = False,
) -> pd.Series:
    """Control-subtracted module score via Scanpy (not scGSEA/rank enrichment)."""
    import scanpy as sc

    from .genes import adata_symbol_array, harmonize_gene_symbols

    index = adata.obs_names.astype(str)
    if groups is not None:
        g_arr = _align_groups_positional(groups, adata.obs_names, "_score_genes_adata")
        out_vals = np.full(adata.n_obs, np.nan, dtype=float)
        pos_s = pd.Series(g_arr)
        for _, grp_idx in pos_s.groupby(pos_s, observed=True).groups.items():
            pos_arr = np.asarray(grp_idx, dtype=int)
            out_vals[pos_arr] = _score_genes_adata(
                adata[pos_arr].copy(),
                genes,
                on_missing=on_missing,
                layer=layer,
                apply_log1p=apply_log1p,
                explicit_log1p=explicit_log1p,
            ).to_numpy(dtype=float)
        return pd.Series(out_vals, index=index)

    # Anti-leakage guard: drop TCR/Ig receptor segment transcripts (#144).
    clean_genes = [g for g in genes if not is_receptor_gene(g)]
    dropped_rec = [g for g in genes if is_receptor_gene(g)]
    if dropped_rec:
        logger.warning(
            "_score_genes_adata: dropping receptor segment gene(s): %s",
            dropped_rec,
        )
    if not clean_genes:
        return pd.Series(0.0, index=index)

    # Resolve harmonized gene symbols BEFORE var_names_make_unique() so duplicate
    # raw var_names (e.g. an all-zero copy followed by an expressed copy) remain
    # visible for highest-mean deduplication rather than getting renamed to GENE-1.
    raw_sym = harmonize_gene_symbols(adata_symbol_array(adata), clean_genes)

    work = adata
    if layer is not None or apply_log1p or not adata.var_names.is_unique:
        work = adata.copy()
        if not work.var_names.is_unique:
            work.var_names_make_unique()
        if layer is not None:
            work.X = work.layers[layer].copy()
        if apply_log1p and work.n_obs and work.n_vars:
            x_min, x_max, is_int_like = _matrix_scale_stats(work.X)
            if x_min >= 0:
                if x_max > 25 or layer == "counts" or is_int_like:
                    sc.pp.normalize_total(work, target_sum=1e4)
                    sc.pp.log1p(work)
                elif explicit_log1p:
                    sc.pp.log1p(work)

    var_names = list(work.var_names)
    want_ordered = list(dict.fromkeys(str(g).upper() for g in clean_genes))
    picked: list[str] = []
    missing: list[str] = []
    for sym_u in want_ordered:
        idx = np.where(raw_sym == sym_u)[0]
        if idx.size == 0:
            missing.append(sym_u)
            continue
        if idx.size > 1:
            means = _column_nanmean(work.X, idx)
            chosen = int(idx[int(np.argmax(means))])
        else:
            chosen = int(idx[0])
        picked.append(var_names[chosen])
    missing.sort()
    if missing:
        msg = f"_score_genes_adata: {len(missing)} gene(s) absent from matrix: {missing}"
        if on_missing == "error":
            raise KeyError(msg)
        if on_missing == "warn":
            logger.warning("%s", msg)
    if not picked:
        return pd.Series(0.0, index=index)
    n_pool = work.n_vars - len(picked)
    if n_pool < 1:
        sub_x = work[:, picked].X
        arr = sub_x.toarray() if hasattr(sub_x, "toarray") else np.asarray(sub_x)
        return pd.Series(np.asarray(arr, dtype=float).mean(axis=1), index=index)
    ctrl = min(50, max(1, n_pool))
    n_bins = min(25, max(2, work.n_vars - 1))
    tmp_key = "_tcrsift_geneset_score_tmp"
    try:
        sc.tl.score_genes(
            work, picked, score_name=tmp_key, ctrl_size=ctrl, n_bins=n_bins, use_raw=False
        )
        out = pd.Series(np.asarray(work.obs[tmp_key]), index=index)
    except (RuntimeError, ZeroDivisionError):
        picked_set = set(picked)
        pool = [v for v in work.var_names if v not in picked_set]
        gx = work[:, picked].X
        px = work[:, pool].X
        g_arr = np.asarray(gx.toarray() if hasattr(gx, "toarray") else gx, dtype=float)
        p_arr = np.asarray(px.toarray() if hasattr(px, "toarray") else px, dtype=float)
        out = pd.Series(g_arr.mean(axis=1) - p_arr.mean(axis=1), index=index)
    if work is adata and tmp_key in adata.obs.columns:
        del adata.obs[tmp_key]
    return out


def _score_frame(
    expr: pd.DataFrame,
    signature: Signature,
    *,
    log1p: bool,
    background: pd.DataFrame | None,
    groups: pd.Series | None,
    on_missing: str,
) -> pd.Series:
    if signature.method == "weighted_z":
        return score_weighted_z(
            expr, signature, log1p=log1p, background=background,
            groups=groups, on_missing=on_missing,
        )
    if signature.method in ("zscore", "mean"):
        return score_signature(
            expr, signature, combine="zscore" if signature.method == "zscore" else "mean",
            log1p=log1p, background=background, groups=groups, on_missing=on_missing,
        )
    if signature.method == "geneset_enrichment":
        # No AnnData here → no full gene universe for matched controls.
        # Score the (unweighted) present genes as a mean-of-z proxy and say so.
        logger.warning(
            "score_by_name[%s]: geneset_enrichment on a bare frame falls back "
            "to a mean-z proxy (pass the AnnData for the score_genes "
            "control-subtracted module score).",
            signature.name,
        )
        proxy = Signature(signature.name, signature.all_genes)  # all-up, zscore
        return score_signature(
            expr, proxy, combine="zscore", log1p=log1p, background=background,
            groups=groups, on_missing=on_missing,
        )
    raise ValueError(
        f"score_by_name[{signature.name}]: unknown method {signature.method!r}"
    )


def score_by_name(
    data,
    name,
    *,
    registry: dict[str, Signature] | None = None,
    log1p: bool | None = None,
    background: pd.DataFrame | None = None,
    groups: pd.Series | None = None,
    on_missing: str = "warn",
    layer: str | None = None,
    key_added: str | None = None,
    species: str | None = None,
) -> pd.Series:
    """Score a registered signature on cells, dispatched by its ``method`` (#309).

    ``data`` is either an ``AnnData`` (per-cell scores from ``.X`` / ``layer``,
    symbol resolution via the shared resolver) or a cells × genes symbol-keyed
    ``DataFrame``. ``name`` is a registry key (case-insensitive) or a
    :class:`Signature`. Routing:

    - ``weighted_z`` → :func:`score_weighted_z` (MANAscore-style signed-z),
    - ``zscore`` / ``mean`` → :func:`score_signature`,
    - ``geneset_enrichment`` → scanpy ``score_genes`` on an AnnData
      (control-subtracted module score), or a mean-z proxy on a bare frame.

    ``log1p`` defaults from the signature's ``units`` (applied for
    ``log1p``/``cp10k`` inputs, skipped for ``scaled``/``ranks``); pass a bool
    to override. ``key_added`` (AnnData only) writes the score to
    ``adata.obs[key_added]`` in addition to returning it.
    """
    from .species import resolve_species

    is_adata = hasattr(data, "obs") and hasattr(data, "var_names")
    if species is None:
        if is_adata:
            uns_sp = getattr(data, "uns", {}).get("species")
            sp = resolve_species(uns_sp or "auto", adata=data, warn_mismatch=False)
        else:
            sp = "human"
    else:
        sp = resolve_species(
            species,
            adata=data if is_adata else None,
            warn_mismatch=False,
        )
    sig = _lookup_signature(name, registry, species=sp)
    if log1p is None:
        already_logged = is_adata and layer is None and "log1p" in getattr(data, "uns", {})
        apply_log1p = (sig.units in ("log1p", "cp10k")) and not already_logged
    else:
        apply_log1p = log1p
    if is_adata:
        index = data.obs_names.astype(str)
        if sig.method == "geneset_enrichment":
            series = _score_genes_adata(
                data, sig.all_genes, on_missing=on_missing,
                layer=layer, groups=groups, apply_log1p=apply_log1p,
                explicit_log1p=(log1p is True),
            )
        else:
            expr = expression_frame_from_adata(
                data, sig.all_genes, layer=layer, on_missing=on_missing
            )
            # Match geneset_enrichment: CP10K-normalize raw counts before log1p
            # when scoring AnnData without a caller-provided background frame,
            # and skip implicit log1p on matrices that already look log-normalized
            # (x_max <= 25 without uns["log1p"]) unless log1p=True was passed.
            frame_log1p = apply_log1p
            if apply_log1p and background is None and not expr.empty and data.n_obs and data.n_vars:
                from scipy.sparse import issparse

                src_mat = data.layers[layer] if (layer is not None and layer in data.layers) else data.X
                x_min, x_max, is_int_like = _matrix_scale_stats(src_mat)
                if x_min >= 0 and (x_max > 25 or layer == "counts" or is_int_like):
                    if issparse(src_mat):
                        if np.isnan(src_mat.data).any():
                            clean_sp = src_mat.copy()
                            clean_sp.data = np.where(np.isfinite(clean_sp.data), clean_sp.data, 0.0)
                            totals = np.asarray(clean_sp.sum(axis=1)).ravel().astype(float)
                        else:
                            totals = np.asarray(src_mat.sum(axis=1)).ravel().astype(float)
                    else:
                        totals = np.nansum(np.asarray(src_mat, dtype=float), axis=1)
                    scale = np.where(totals > 0, 1e4 / totals, 0.0)
                    expr = expr.mul(scale, axis=0)
                elif log1p is None:
                    frame_log1p = False
            series = _score_frame(
                expr, sig, log1p=frame_log1p, background=background,
                groups=groups, on_missing=on_missing,
            )
        series = pd.Series(series.to_numpy(), index=index)
        if key_added is not None:
            data.obs[key_added] = series.to_numpy()
        return series
    return _score_frame(
        data, sig, log1p=apply_log1p, background=background, groups=groups,
        on_missing=on_missing,
    )
