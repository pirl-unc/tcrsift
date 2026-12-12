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

"""Zero-dependency TCR repertoire diversity and sequence-convergence motif summaries.

Complements exploratory repertoire toolkits (e.g., ``scirpy``, ``scRepertoire``)
and sequence-clustering utilities (e.g., ``GLIPH2``, ``tcrdist3``) directly on
TCRsift clonotype tables without external C++ dependencies:

- :func:`summarize_repertoire` computes per-donor/sample diversity, clonality,
  Gini inequality, inverse Simpson, D50, and top-clone expansion shares.
- :func:`cluster_tcr_motifs` groups clonotypes into exact single-linkage
  TCRdist sequence-convergence clusters via :class:`tcrsift.tcrdist.TCRDistIndex`,
  recording cluster size, cross-donor breadth, and modal V-gene/CDR3 length.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .tcrdist import DEFAULT_BETA_RADIUS, DEFAULT_PAIRED_RADIUS, TCRDistIndex


def _gini_coefficient(counts: np.ndarray) -> float:
    n = len(counts)
    if n <= 1:
        return 0.0
    total = float(counts.sum())
    if total <= 0:
        return 0.0
    sorted_c = np.sort(counts.astype(float))
    idx = np.arange(1, n + 1, dtype=float)
    return float((2.0 * np.sum(idx * sorted_c)) / (n * total) - (n + 1.0) / n)


def _summarize_counts(counts: np.ndarray) -> dict[str, float | int]:
    counts = np.asarray(counts, dtype=float)
    counts = counts[np.isfinite(counts) & (counts > 0)]
    n_clones = int(len(counts))
    if n_clones == 0:
        return {
            "n_clones": 0,
            "n_cells": 0,
            "shannon_entropy": 0.0,
            "clonality": 0.0,
            "simpson_index": 0.0,
            "inv_simpson": 0.0,
            "gini_index": 0.0,
            "d50": 0,
            "singleton_fraction": 0.0,
            "top1_fraction": 0.0,
            "top10_fraction": 0.0,
            "max_clone_size": 0,
            "median_clone_size": 0.0,
        }
    total = float(counts.sum())
    probs = counts / total
    entropy = float(-np.sum(probs * np.log(probs)))
    clonality = float(1.0 - entropy / np.log(n_clones)) if n_clones > 1 else 1.0
    simpson = float(np.sum(probs**2))
    inv_simpson = float(1.0 / simpson) if simpson > 0 else 0.0
    desc = np.sort(counts)[::-1]
    cum = np.cumsum(desc) / total
    d50 = int(np.searchsorted(cum, 0.5) + 1)
    return {
        "n_clones": n_clones,
        "n_cells": int(round(total)),
        "shannon_entropy": round(entropy, 6),
        "clonality": round(clonality, 6),
        "simpson_index": round(simpson, 6),
        "inv_simpson": round(inv_simpson, 6),
        "gini_index": round(_gini_coefficient(counts), 6),
        "d50": d50,
        "singleton_fraction": round(float(np.mean(counts <= 1)), 6),
        "top1_fraction": round(float(desc[0] / total), 6),
        "top10_fraction": round(float(desc[:10].sum() / total), 6),
        "max_clone_size": int(round(desc[0])),
        "median_clone_size": float(np.median(counts)),
    }


def summarize_repertoire(
    clonotypes: pd.DataFrame,
    *,
    group_col: str | None = "donor",
    count_col: str = "cell_count",
) -> pd.DataFrame:
    """Compute repertoire diversity and clonal-expansion metrics per group.

    Parameters
    ----------
    clonotypes : pd.DataFrame
        Clonotype table containing ``count_col`` (falls back to ``total_cells``
        or ``cells`` if ``count_col`` is absent).
    group_col : str or None, default "donor"
        Column defining repertoire groups (e.g., ``"donor"`` or ``"sample"``).
        When ``None`` or absent from ``clonotypes``, returns one cohort-wide row.
    count_col : str, default "cell_count"
        Clone cell-count column.

    Returns
    -------
    pd.DataFrame
        One row per group with diversity, clonality, Gini, D50, and expansion metrics.
    """
    if count_col not in clonotypes.columns:
        for alt in ("total_cells", "cells", "count"):
            if alt in clonotypes.columns:
                count_col = alt
                break
        else:
            raise ValueError(
                f"summarize_repertoire requires a count column ({count_col!r} not found)"
            )

    if group_col is None or group_col not in clonotypes.columns:
        row = {"group": "all", **_summarize_counts(pd.to_numeric(clonotypes[count_col], errors="coerce").to_numpy())}
        return pd.DataFrame([row])

    rows = []
    for grp, sub in clonotypes.groupby(group_col, sort=True, observed=True):
        counts = pd.to_numeric(sub[count_col], errors="coerce").to_numpy()
        rows.append({group_col: grp, **_summarize_counts(counts)})
    if not rows:
        cols = [group_col, *_summarize_counts(np.array([], dtype=float)).keys()]
        return pd.DataFrame({c: pd.Series(dtype=object) for c in cols})
    return pd.DataFrame(rows)


def cluster_tcr_motifs(
    clonotypes: pd.DataFrame,
    *,
    radius: int | None = None,
    paired: bool = True,
    species: str = "human",
    cdr3_beta_col: str = "CDR3_beta",
    cdr3_alpha_col: str = "CDR3_alpha",
    v_beta_col: str = "beta_v_gene",
    v_alpha_col: str = "alpha_v_gene",
    donor_col: str = "donor",
) -> pd.DataFrame:
    """Cluster clonotypes into TCRdist sequence-convergence motif groups.

    Uses :class:`tcrsift.tcrdist.TCRDistIndex` exact radius search and union-find
    connected components to identify convergent paired-αβ or β-only TCR clusters
    without external dependencies.

    Returns a copy of ``clonotypes`` with added columns:
    - ``motif_cluster_id`` (1-indexed integer, ordered by descending cluster size)
    - ``motif_cluster_size`` (number of clonotypes in the cluster)
    - ``motif_cluster_n_donors`` (number of distinct donors represented)
    - ``motif_is_convergent`` (True when ``motif_cluster_size >= 2``)
    """
    result = clonotypes.copy()
    n = len(result)
    if n == 0:
        result["motif_cluster_id"] = pd.Series(dtype="Int64")
        result["motif_cluster_size"] = pd.Series(dtype="Int64")
        result["motif_cluster_n_donors"] = pd.Series(dtype="Int64")
        result["motif_is_convergent"] = pd.Series(dtype=bool)
        return result

    if cdr3_beta_col not in result.columns:
        raise ValueError(f"cluster_tcr_motifs requires {cdr3_beta_col!r}")
    use_paired = paired and (cdr3_alpha_col in result.columns)
    eff_radius = (
        (DEFAULT_PAIRED_RADIUS if use_paired else DEFAULT_BETA_RADIUS)
        if radius is None
        else int(radius)
    )

    from ._schema import MISSING_SCALAR_TOKENS, clean_cdr3_series, clean_str_series

    cb_list = clean_cdr3_series(result, cdr3_beta_col).astype(str).str.upper().tolist()
    vb_list = (
        clean_str_series(result[v_beta_col], missing_tokens=MISSING_SCALAR_TOKENS)
        .astype(str)
        .tolist()
        if v_beta_col in result.columns
        else None
    )
    ca_list = (
        clean_cdr3_series(result, cdr3_alpha_col).astype(str).str.upper().tolist()
        if use_paired
        else None
    )
    va_list = (
        clean_str_series(result[v_alpha_col], missing_tokens=MISSING_SCALAR_TOKENS)
        .astype(str)
        .tolist()
        if (use_paired and v_alpha_col in result.columns)
        else None
    )

    idx = TCRDistIndex(
        np.arange(n, dtype=np.int64),
        cb_list,
        v_beta=vb_list,
        cdr3_alpha=ca_list,
        v_alpha=va_list,
        species=species,
        paired=use_paired,
    )

    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    for i in range(n):
        cb = cb_list[i]
        ca = ca_list[i] if ca_list is not None else None
        if not cb or (use_paired and not ca):
            continue
        nbrs = idx.query_radius(
            cb,
            v_beta=(vb_list[i] or None) if vb_list is not None else None,
            cdr3_alpha=ca,
            v_alpha=(va_list[i] or None) if va_list is not None else None,
            max_distance=eff_radius,
        )
        for j in nbrs:
            jj = int(j)
            if jj != i:
                union(i, jj)

    roots = [find(i) for i in range(n)]
    root_counts: dict[int, int] = {}
    for r in roots:
        root_counts[r] = root_counts.get(r, 0) + 1
    ordered_roots = sorted(root_counts, key=lambda r: (-root_counts[r], r))
    root_to_id = {r: cid for cid, r in enumerate(ordered_roots, start=1)}

    cluster_ids = np.array([root_to_id[r] for r in roots], dtype=int)
    cluster_sizes = np.array([root_counts[r] for r in roots], dtype=int)

    if donor_col in result.columns:
        donors = (
            clean_str_series(result[donor_col], missing_tokens=MISSING_SCALAR_TOKENS)
            .astype(str)
            .to_numpy()
        )
        cluster_donors: dict[int, set[str]] = {}
        for cid, d in zip(cluster_ids, donors):
            bucket = cluster_donors.setdefault(int(cid), set())
            if d:
                bucket.add(d)
        n_donors = np.array([len(cluster_donors[int(cid)]) for cid in cluster_ids], dtype=int)
    else:
        n_donors = np.ones(n, dtype=int)

    result["motif_cluster_id"] = pd.Series(cluster_ids, index=result.index, dtype="Int64")
    result["motif_cluster_size"] = pd.Series(cluster_sizes, index=result.index, dtype="Int64")
    result["motif_cluster_n_donors"] = pd.Series(n_donors, index=result.index, dtype="Int64")
    result["motif_is_convergent"] = cluster_sizes >= 2
    return result
