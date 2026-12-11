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
"""Clonotype-to-database matching (exact, Levenshtein-1, TCRdist) and
confidence scoring for :mod:`tcrsift.annotate`."""

from __future__ import annotations

import logging
from typing import SupportsInt

import pandas as pd
from tqdm.auto import tqdm

from ._annotate_antigens import (
    _summarize_match_categories,
    canonicalize_antigens,
    classify_category,
    resolve_antigen_gene,
    resolve_antigen_genes,
)
from ._annotate_taxonomy import (
    CATEGORY_VIRAL,
    _canonicalize_database_species,
    canonicalize_species_labels,
)
from .validation import (
    TCRsiftValidationError,
    validate_clonotype_df,
    validate_dataframe,
    validate_numeric_param,
)

logger = logging.getLogger("tcrsift.annotate")


# Valid strictness modes for match_clonotypes. The function dispatches
# on this string directly — there's no further internal translation.
MATCH_STRICTNESS_MODES = ("strict_ab", "ab_with_partial", "b_only")

# Valid match modes for match_clonotypes (#57). ``"exact"`` is the
# pre-2.1 behaviour; ``"levenshtein"`` adds O(L) deletion-canonical neighbor
# search at ``max_distance`` for clones that don't hit exactly; ``"tcrdist"``
# uses Dash/tcrdist3-compatible V-gene CDR1/CDR2/CDR2.5 + BLOSUM62 trimmed-CDR3
# similarity (pure Python + NumPy via :mod:`tcrsift.tcrdist`).
MATCH_MODES = ("exact", "levenshtein", "tcrdist")


def _pick_v_gene_col(df: pd.DataFrame, candidates: tuple[str, ...]) -> str | None:
    """Return the first V-gene column present in ``df`` with at least one non-empty string."""
    for col in candidates:
        if col in df.columns:
            s = df[col].dropna().astype(str).str.strip()
            if (s != "").any():
                return col
    return None


def _canonical_v_gene(value: object) -> str:
    """Normalize a V-gene call so VDJdb / IEDB / CellRanger spellings
    compare cleanly (#56).

    Delegates to :func:`tcrsift.genes.canonicalize_gene` so allele suffixes
    and zero-padded subgroups (``TRBV06-01*01`` vs ``TRBV6-1``) align.
    """
    if not isinstance(value, str):
        return ""
    from .genes import canonicalize_gene

    canon = canonicalize_gene(value)
    return canon if canon else ""


def _canonical_variants(s: str):
    """Yield ``{s} ∪ {s with one character deleted at each position}``.

    Two strings within Levenshtein distance 1 of each other always
    share at least one element of this set:
      - identical strings → ``s`` itself is in both sets;
      - single substitution → the deletion at the differing position
        matches in both sets;
      - single indel → the longer string's deletion-at-the-extra-
        position equals the shorter string, which is in its own
        canonical set.

    Used to build a small candidate set per query CDR3 in O(L) lookup
    instead of brute-forcing pairwise distance against every DB entry.
    """
    if not s:
        return
    yield s
    for i in range(len(s)):
        yield s[:i] + s[i + 1 :]


def _levenshtein_distance_at_most_1(s: str, t: str) -> int | None:
    """Return the Levenshtein distance when it's ≤ 1, else ``None``.

    Fast path for the post-canonical-set candidate filtering: we only
    care about distance ≤ 1 (max_distance for #57's default fuzzy
    matching), and the candidate set is already filtered to near-
    neighbors. Returns 0 for identical strings, 1 for single
    substitution / single indel, ``None`` for everything else.
    """
    if s == t:
        return 0
    ls, lt = len(s), len(t)
    if abs(ls - lt) > 1:
        return None
    if ls == lt:
        # Substitution path: count mismatches; bail if >1.
        diffs = 0
        for a, b in zip(s, t):
            if a != b:
                diffs += 1
                if diffs > 1:
                    return None
        return diffs if diffs <= 1 else None
    # Indel path: short is one shorter than long; find the insertion
    # position and verify the surrounding chars match.
    short, long_ = (s, t) if ls < lt else (t, s)
    i = j = 0
    while i < len(short) and short[i] == long_[j]:
        i += 1
        j += 1
    # Skip one character in long_ (the inserted one).
    j += 1
    while i < len(short):
        if short[i] != long_[j]:
            return None
        i += 1
        j += 1
    return 1


def _build_cdr3_neighbor_index(cdr3_series: pd.Series) -> dict[str, set[str]]:
    """Build a deletion-canonical index over a CDR3 column for O(L)
    Levenshtein-1 candidate lookup (#57).

    Map: canonical variant → set of DB CDR3 source strings that
    produced it. To find Lev-1 neighbors of a query CDR3, compute its
    canonical variants and union the indexed sets — the result is
    every DB CDR3 within Lev distance ≤ 1 (with some false positives
    at Lev distance 2 that the caller filters out via
    :func:`_levenshtein_distance_at_most_1`).
    """
    index: dict[str, set[str]] = {}
    for cdr3 in cdr3_series.dropna().unique():
        if not isinstance(cdr3, str) or not cdr3:
            continue
        for variant in _canonical_variants(cdr3):
            index.setdefault(variant, set()).add(cdr3)
    return index


def _find_lev_neighbors(
    query: str,
    index: dict[str, set[str]],
    max_distance: int,
) -> list[tuple[str, int]]:
    """Return ``[(neighbor_cdr3, distance), ...]`` sorted by distance,
    excluding the exact match (caller handles exact separately).

    Uses the canonical-variant index for candidate generation, then
    confirms distance with :func:`_levenshtein_distance_at_most_1`.
    """
    if not query:
        return []
    candidates: set[str] = set()
    for variant in _canonical_variants(query):
        candidates.update(index.get(variant, set()))
    candidates.discard(query)  # exact match handled separately
    results: list[tuple[str, int]] = []
    for cand in candidates:
        d = _levenshtein_distance_at_most_1(query, cand)
        if d is not None and 0 < d <= max_distance:
            results.append((cand, d))
    results.sort(key=lambda x: x[1])
    return results


def match_clonotypes(
    clonotypes: pd.DataFrame,
    database: pd.DataFrame,
    match_by: str = "CDR3ab",
    match_strictness: str | None = None,
    match_mode: str = "exact",
    max_distance: int | None = None,
    verbose: bool = True,
    show_progress: bool = True,
    *,
    species: str = "human",
    host_species_filter: str = "all",
) -> pd.DataFrame:
    """
    Match clonotypes against public database.

    Parameters
    ----------
    clonotypes : pd.DataFrame
        Clonotype DataFrame
    database : pd.DataFrame
        Combined database from load_databases
    match_by : str
        Legacy matching strategy. ``"CDR3ab"`` (both chains, β-only
        fallback) or ``"CDR3b_only"`` (beta only). Kept for back-compat;
        prefer ``match_strictness`` for new code.
    match_strictness : str, optional
        Explicit matching strictness. When set, takes precedence over
        ``match_by``. One of:

        - ``"strict_ab"`` — αβ-only, no β-only fallback. Best when you
          want headline match counts you can trust.
        - ``"ab_with_partial"`` — αβ first, β-only fallback per clone
          (equivalent to legacy ``match_by="CDR3ab"``).
        - ``"b_only"`` — β-only across the board (equivalent to legacy
          ``match_by="CDR3b_only"``).
    match_mode : str, default ``"exact"``
        Similarity/distance regime. ``"exact"`` requires exact CDR3 string
        matches; ``"levenshtein"`` adds Levenshtein-≤1 neighbor search;
        ``"tcrdist"`` uses Dash/tcrdist3-compatible V-gene CDR1/CDR2/CDR2.5 +
        BLOSUM62 trimmed-CDR3 distance (gracefully degrading to BLOSUM62
        trimmed-CDR3 distance when V-gene columns are absent).
    max_distance : int, optional
        Maximum allowed match distance. When omitted (``None``), defaults to
        ``1`` for ``"levenshtein"``, ``48`` for paired ``"tcrdist"``
        (``strict_ab`` / ``ab_with_partial``), and ``12`` for β-only
        ``"tcrdist"`` (``b_only``). ``0`` is valid for ``"tcrdist"`` (exact
        V-gene loops + trimmed CDR3). For ``"levenshtein"``, values above 1
        fall back to 1 with a warning.
    verbose : bool
        Print progress information
    show_progress : bool
        Show progress bar

    Returns
    -------
    pd.DataFrame
        Clonotypes with match annotations: ``db_match``,
        ``db_match_partial`` (β-only fallback flag — back-compat),
        ``db_match_strength`` (``"ab"`` / ``"b_only"`` / ``"ab_cross"``
        / ``"b_only_cross"`` / ``"b_only_near"`` /
        ``"b_only_near_cross"`` / None; ``_cross`` suffix indicates a
        non-human host-species match per #83; ``_near`` suffix
        indicates a Levenshtein-≤1 β-only fuzzy match per #57),
        ``db_match_distance`` (int — edit distance to the matched DB
        β CDR3; 0 for exact, 1 for Levenshtein-1, ``None`` when
        unmatched),
        ``db_epitope``, ``db_protein``, ``db_protein_canonical``,
        ``db_species`` (canonical antigen source organism),
        ``db_host_species`` (canonical TCR donor organism, new in #83),
        ``db_mhc``, ``db_category`` (``viral`` / ``bacterial`` /
        ``self`` / ``tumor_self`` / ``other`` / ``unknown`` /
        ``contradictory`` — last when multiple matches disagree on
        an informative label per #83), ``db_category_dominant`` (most
        common informative label when unique), ``db_category_detail``
        (e.g. ``viral`` / ``contradictory`` /
        ``contradictory_dominant_viral``), and
        ``db_category_counts`` (``label:count`` audit string),
        ``db_database``, ``is_viral``.
    """
    # Validate inputs
    clonotypes = validate_clonotype_df(clonotypes, for_annotation=True)
    database = validate_dataframe(database, "database", min_rows=1)

    if match_strictness is not None:
        if match_strictness not in MATCH_STRICTNESS_MODES:
            raise TCRsiftValidationError(
                f"Invalid match_strictness: '{match_strictness}'",
                hint=f"Valid options are: {list(MATCH_STRICTNESS_MODES)}",
            )
        strictness = match_strictness
    else:
        valid_match_by = ["CDR3ab", "CDR3b_only"]
        if match_by not in valid_match_by:
            raise TCRsiftValidationError(
                f"Invalid match_by: '{match_by}'",
                hint=f"Valid options are: {valid_match_by}",
            )
        strictness = "ab_with_partial" if match_by == "CDR3ab" else "b_only"

    # #57: validate fuzzy-match parameters before doing any DB work.
    if match_mode not in MATCH_MODES:
        raise TCRsiftValidationError(
            f"Invalid match_mode: {match_mode!r}",
            hint=f"Valid options are: {list(MATCH_MODES)}",
        )
    if max_distance is None:
        if match_mode == "tcrdist":
            from .tcrdist import DEFAULT_BETA_RADIUS, DEFAULT_PAIRED_RADIUS

            max_distance = (
                DEFAULT_BETA_RADIUS if strictness == "b_only" else DEFAULT_PAIRED_RADIUS
            )
        else:
            max_distance = 1
    min_dist = 0 if match_mode == "tcrdist" else 1
    validate_numeric_param(max_distance, "max_distance", min_value=min_dist)
    max_distance = int(max_distance)
    if match_mode == "levenshtein" and max_distance > 1:
        logger.warning(
            "match_mode='levenshtein' currently supports max_distance=1 "
            "only; clamping max_distance=%d → 1.", max_distance,
        )
        max_distance = 1

    from .species import resolve_species, species_to_binomial

    query_species = resolve_species(species, df=clonotypes, warn_mismatch=False)
    if host_species_filter not in ("all", "same"):
        raise TCRsiftValidationError(
            f"Invalid host_species_filter: {host_species_filter!r}",
            hint="Valid options are: ['all', 'same']",
        )

    df = clonotypes.copy()

    # Initialize annotation columns.
    df["db_match"] = False
    df["db_match_partial"] = False
    df["db_match_strength"] = None
    df["db_match_distance"] = None  # #57: edit distance to matched DB β
    df["db_match_score"] = None     # #56: composite confidence ∈ [0, 1]
    df["db_v_gene_agreement"] = None
    df["db_n_studies"] = None
    df["db_category_votes"] = None
    df["db_epitope"] = None
    df["db_protein"] = None
    df["db_protein_canonical"] = None
    df["db_antigen_gene"] = None
    df["db_species"] = None
    df["db_host_species"] = None
    df["db_mhc"] = None
    df["db_category"] = None
    df["db_category_dominant"] = None
    df["db_category_detail"] = None
    df["db_category_counts"] = None
    df["db_database"] = None
    df["is_viral"] = False

    required = {"cdr3_beta"} if strictness == "b_only" else {"cdr3_alpha", "cdr3_beta"}
    missing = required - set(database.columns)
    if missing:
        dbs = sorted(set(database.get("database", pd.Series(["unknown"]))))
        logger.warning(
            f"Skipping annotation: database(s) {dbs} are missing required "
            f"columns {sorted(missing)} after standardization. The source "
            "file format may have changed since the loader was written. "
            "Inspect the column list before reporting this as a tcrsift bug."
        )
        return df

    if host_species_filter == "same" and "host_species" in database.columns:
        target_host = species_to_binomial(query_species)
        canon_host = canonicalize_species_labels(database["host_species"])
        keep_host = canon_host.isna() | (canon_host == target_host)
        database = database.loc[keep_host].assign(host_species=canon_host.loc[keep_host])
        if database.empty:
            if verbose:
                logger.info(
                    "  No database entries remain after host_species_filter='same' (%s)",
                    target_host,
                )
            return df

    if verbose:
        logger.info(
            f"Matching {len(clonotypes):,} clonotypes against "
            f"{len(database):,} database entries "
            f"(strictness={strictness}, mode={match_mode})"
        )

    database = _canonicalize_database_species(database)

    species_col = (
        database["species"]
        if "species" in database.columns
        else pd.Series([""] * len(database), index=database.index)
    )
    antigen_col = (
        database["antigen_gene"]
        if "antigen_gene" in database.columns
        else pd.Series([""] * len(database), index=database.index)
    )
    new_columns: dict[str, pd.Series] = {}
    if "db_protein_canonical" not in database.columns:
        new_columns["db_protein_canonical"] = canonicalize_antigens(
            antigen_col, species=species_col
        )
    canon_col = new_columns.get("db_protein_canonical", database.get("db_protein_canonical"))
    if "db_category" not in database.columns:
        new_columns["db_category"] = classify_category(
            species_col,
            antigen_col,
            query_species=query_species,
            canonical_proteins=canon_col,
        )
    if "db_antigen_gene" not in database.columns:
        new_columns["db_antigen_gene"] = resolve_antigen_genes(
            antigen_col, canonical_proteins=canon_col, species=species_col
        )
    if new_columns:
        database = database.assign(**new_columns)

    # Normalize database CDR3 strings (strip whitespace + uppercase) once
    db_cdr3_updates: dict[str, pd.Series] = {}
    for col in ("cdr3_alpha", "cdr3_beta"):
        if col in database.columns:
            s = database[col]
            db_cdr3_updates[col] = s.where(
                s.isna(), s.astype(str).str.strip().str.upper()
            )
    if db_cdr3_updates:
        database = database.assign(**db_cdr3_updates)

    beta_neighbor_index: dict[str, set[str]] | None = (
        _build_cdr3_neighbor_index(database["cdr3_beta"])
        if match_mode == "levenshtein" and strictness != "strict_ab"
        else None
    )

    # Work on a clean 0..N-1 index internally so duplicate indices on the input
    # DataFrame never corrupt label-based _annotate_match writes; restore on return.
    orig_index = df.index
    df = df.reset_index(drop=True)

    # Pre-index positional row slices by CDR3β and paired (CDR3α, CDR3β) once
    # so per-clone lookups run in O(1) instead of scanning a 140k-row DataFrame.
    import numpy as np

    if match_mode == "tcrdist":
        from .tcrdist import DEFAULT_BETA_RADIUS, TCRDistIndex

        q_va_col = _pick_v_gene_col(df, ("alpha_v_gene", "v_alpha", "TRA_1_v_gene", "v_a_gene"))
        q_vb_col = _pick_v_gene_col(df, ("beta_v_gene", "v_beta", "TRB_1_v_gene", "v_b_gene"))
        use_va = q_va_col is not None and "v_alpha" in database.columns
        use_vb = q_vb_col is not None and "v_beta" in database.columns

        beta_tcrdist_index: TCRDistIndex | None = None
        if strictness in ("ab_with_partial", "b_only"):
            valid_b = database["cdr3_beta"].notna() & (database["cdr3_beta"].astype(str) != "")
            if valid_b.any():
                b_positions = np.flatnonzero(valid_b.to_numpy())
                beta_tcrdist_index = TCRDistIndex(
                    b_positions,
                    database.loc[valid_b, "cdr3_beta"].astype(str).tolist(),
                    v_beta=database.loc[valid_b, "v_beta"].tolist() if use_vb else None,
                    species=query_species,
                    paired=False,
                )

        paired_tcrdist_index: TCRDistIndex | None = None
        if strictness in ("strict_ab", "ab_with_partial"):
            valid_ab = (
                database["cdr3_alpha"].notna()
                & (database["cdr3_alpha"].astype(str) != "")
                & database["cdr3_beta"].notna()
                & (database["cdr3_beta"].astype(str) != "")
            )
            if valid_ab.any():
                ab_positions = np.flatnonzero(valid_ab.to_numpy())
                paired_tcrdist_index = TCRDistIndex(
                    ab_positions,
                    database.loc[valid_ab, "cdr3_beta"].astype(str).tolist(),
                    v_beta=database.loc[valid_ab, "v_beta"].tolist() if use_vb else None,
                    cdr3_alpha=database.loc[valid_ab, "cdr3_alpha"].astype(str).tolist(),
                    v_alpha=database.loc[valid_ab, "v_alpha"].tolist() if use_va else None,
                    species=query_species,
                    paired=True,
                )

        allow_b_fallback = strictness == "ab_with_partial"
        b_fallback_radius = min(max_distance, DEFAULT_BETA_RADIUS)

        records = df.to_dict(orient="records")
        row_iter = (
            tqdm(
                enumerate(records),
                total=len(records),
                desc="Matching clonotypes",
                unit="clone",
            )
            if show_progress
            else enumerate(records)
        )

        for idx, row in row_iter:
            raw_a = row.get("CDR3_alpha", "")
            raw_b = row.get("CDR3_beta", "")
            alpha = raw_a.strip().upper() if isinstance(raw_a, str) else ""
            beta = raw_b.strip().upper() if isinstance(raw_b, str) else ""
            q_va = row.get(q_va_col) if q_va_col is not None else None
            q_vb = row.get(q_vb_col) if q_vb_col is not None else None

            if strictness in ("strict_ab", "ab_with_partial"):
                hit = (
                    paired_tcrdist_index.query_nearest(
                        beta,
                        v_beta=q_vb,
                        cdr3_alpha=alpha,
                        v_alpha=q_va,
                        max_distance=max_distance,
                    )
                    if (paired_tcrdist_index is not None and alpha and beta)
                    else None
                )
                if hit is not None:
                    best_d, pos = hit
                    _annotate_match(
                        df,
                        idx,
                        database.iloc[pos],
                        strength="ab" if best_d == 0 else "ab_near",
                        partial=False,
                        distance=best_d,
                        query_species=query_species,
                        match_mode="tcrdist",
                    )
                elif allow_b_fallback and beta_tcrdist_index is not None and beta:
                    b_hit = beta_tcrdist_index.query_nearest(
                        beta,
                        v_beta=q_vb,
                        max_distance=b_fallback_radius,
                    )
                    if b_hit is not None:
                        best_d, pos = b_hit
                        _annotate_match(
                            df,
                            idx,
                            database.iloc[pos],
                            strength="b_only" if best_d == 0 else "b_only_near",
                            partial=True,
                            distance=best_d,
                            query_species=query_species,
                            match_mode="tcrdist",
                        )
            else:
                if beta_tcrdist_index is not None and beta:
                    b_hit = beta_tcrdist_index.query_nearest(
                        beta,
                        v_beta=q_vb,
                        max_distance=max_distance,
                    )
                    if b_hit is not None:
                        best_d, pos = b_hit
                        _annotate_match(
                            df,
                            idx,
                            database.iloc[pos],
                            strength="b_only" if best_d == 0 else "b_only_near",
                            partial=False,
                            distance=best_d,
                            query_species=query_species,
                            match_mode="tcrdist",
                        )

        df.index = orig_index
        n_matches = df["db_match"].sum()
        n_viral = df["is_viral"].sum()
        if verbose:
            logger.info(f"  Found {n_matches:,} matches ({n_viral:,} viral)")
        return df

    b_to_pos: dict[str, np.ndarray] = {}
    if strictness in ("ab_with_partial", "b_only"):
        valid_b = database["cdr3_beta"].notna() & (database["cdr3_beta"].astype(str) != "")
        if valid_b.any():
            b_sub = database.loc[valid_b, "cdr3_beta"].astype(str)
            b_positions = np.flatnonzero(valid_b.to_numpy())
            for beta_key, rel_idx in b_sub.groupby(b_sub, sort=False).indices.items():
                if len(rel_idx):
                    b_to_pos[str(beta_key)] = b_positions[rel_idx]

    if strictness in ("strict_ab", "ab_with_partial"):
        allow_b_fallback = strictness == "ab_with_partial"
        valid_ab = (
            database["cdr3_alpha"].notna()
            & (database["cdr3_alpha"].astype(str) != "")
            & database["cdr3_beta"].notna()
            & (database["cdr3_beta"].astype(str) != "")
        )
        ab_to_pos: dict[tuple[str, str], np.ndarray] = {}
        paired_alpha_neighbor_index: dict[str, set[str]] | None = None
        paired_beta_neighbor_index: dict[str, set[str]] | None = None
        if valid_ab.any():
            ab_positions = np.flatnonzero(valid_ab.to_numpy())
            ab_sub = database.loc[valid_ab, ["cdr3_alpha", "cdr3_beta"]].astype(str)
            for key, rel_idx in ab_sub.groupby(
                ["cdr3_alpha", "cdr3_beta"], sort=False
            ).indices.items():
                if len(rel_idx) and isinstance(key, tuple):
                    a_key, b_key = key
                    ab_to_pos[(str(a_key), str(b_key))] = ab_positions[rel_idx]
            if match_mode == "levenshtein":
                paired_alpha_neighbor_index = _build_cdr3_neighbor_index(ab_sub["cdr3_alpha"])
                paired_beta_neighbor_index = _build_cdr3_neighbor_index(ab_sub["cdr3_beta"])

        records = df.to_dict(orient="records")
        row_iter = (
            tqdm(
                enumerate(records),
                total=len(records),
                desc="Matching clonotypes",
                unit="clone",
            )
            if show_progress
            else enumerate(records)
        )

        for idx, row in row_iter:
            raw_a = row.get("CDR3_alpha", "")
            raw_b = row.get("CDR3_beta", "")
            alpha = raw_a.strip().upper() if isinstance(raw_a, str) else ""
            beta = raw_b.strip().upper() if isinstance(raw_b, str) else ""

            if alpha and beta and (alpha, beta) in ab_to_pos:
                matches = database.iloc[ab_to_pos[(alpha, beta)]]
                _annotate_match(
                    df, idx, matches, strength="ab", distance=0, query_species=query_species
                )
            elif allow_b_fallback and beta and beta in b_to_pos:
                matches = database.iloc[b_to_pos[beta]]
                _annotate_match(
                    df, idx, matches, strength="b_only", partial=True, distance=0,
                    query_species=query_species,
                )
            else:
                matched_paired_near = False
                if (
                    alpha
                    and beta
                    and paired_alpha_neighbor_index is not None
                    and paired_beta_neighbor_index is not None
                ):
                    a_cands = [(alpha, 0)] + _find_lev_neighbors(
                        alpha, paired_alpha_neighbor_index, max_distance
                    )
                    b_cands = [(beta, 0)] + _find_lev_neighbors(
                        beta, paired_beta_neighbor_index, max_distance
                    )
                    best_total_d: int | None = None
                    pos_list_ab: list[np.ndarray] = []
                    for ca, da in a_cands:
                        for cb, db in b_cands:
                            tot_d = da + db
                            if tot_d == 0:
                                continue
                            if best_total_d is not None and tot_d > best_total_d:
                                continue
                            arr = ab_to_pos.get((ca, cb))
                            if arr is None:
                                continue
                            if best_total_d is None or tot_d < best_total_d:
                                best_total_d = tot_d
                                pos_list_ab = [arr]
                            else:
                                pos_list_ab.append(arr)
                    if pos_list_ab and best_total_d is not None:
                        pos = [int(p) for p in np.sort(np.concatenate(pos_list_ab))]
                        matches = database.iloc[pos]
                        _annotate_match(
                            df,
                            idx,
                            matches,
                            strength="ab_near",
                            partial=False,
                            distance=best_total_d,
                            query_species=query_species,
                        )
                        matched_paired_near = True

                if (
                    not matched_paired_near
                    and allow_b_fallback
                    and beta_neighbor_index is not None
                    and beta
                ):
                    neighbors = _find_lev_neighbors(beta, beta_neighbor_index, max_distance)
                    if neighbors:
                        best_d = neighbors[0][1]
                        pos_list = [b_to_pos[c] for c, d in neighbors if d == best_d and c in b_to_pos]
                        if pos_list:
                            pos = [int(p) for p in np.sort(np.concatenate(pos_list))]
                            matches = database.iloc[pos]
                            _annotate_match(
                                df, idx, matches,
                                strength="b_only_near", partial=True, distance=best_d,
                                query_species=query_species,
                            )

    else:  # strictness == "b_only"
        records = df.to_dict(orient="records")
        row_iter = (
            tqdm(
                enumerate(records),
                total=len(records),
                desc="Matching clonotypes",
                unit="clone",
            )
            if show_progress
            else enumerate(records)
        )

        for idx, row in row_iter:
            raw_b = row.get("CDR3_beta", "")
            beta = raw_b.strip().upper() if isinstance(raw_b, str) else ""
            if beta and beta in b_to_pos:
                matches = database.iloc[b_to_pos[beta]]
                _annotate_match(
                    df, idx, matches, strength="b_only", distance=0,
                    query_species=query_species,
                )
            elif beta_neighbor_index is not None and beta:
                neighbors = _find_lev_neighbors(beta, beta_neighbor_index, max_distance)
                if neighbors:
                    best_d = neighbors[0][1]
                    pos_list = [b_to_pos[c] for c, d in neighbors if d == best_d and c in b_to_pos]
                    if pos_list:
                        pos = [int(p) for p in np.sort(np.concatenate(pos_list))]
                        matches = database.iloc[pos]
                        _annotate_match(
                            df, idx, matches,
                            strength="b_only_near", distance=best_d,
                            query_species=query_species,
                        )

    df.index = orig_index
    n_matches = df["db_match"].sum()
    n_viral = df["is_viral"].sum()
    if verbose:
        logger.info(f"  Found {n_matches:,} matches ({n_viral:,} viral)")

    return df


def _annotate_match(
    df: pd.DataFrame,
    idx: int,
    matches: pd.DataFrame,
    strength: str = "ab",
    partial: bool = False,
    distance: int | None = None,
    *,
    query_species: str = "human",
    match_mode: str = "exact",
):
    """Annotate a single clonotype with match information."""
    from .species import species_to_binomial

    if len(matches) == 0:
        return

    query_binomial = species_to_binomial(query_species)

    antigen_matches = matches
    for group_col in ("db_protein_canonical", "antigen_gene"):
        if group_col not in matches.columns:
            continue
        raw_col = matches[group_col]
        non_empty_mask = raw_col.notna() & (raw_col.astype(str).str.strip() != "")
        group_values = raw_col[non_empty_mask]
        if len(group_values) == 0:
            continue
        picked = group_values.mode().iloc[0]
        antigen_matches = matches[non_empty_mask & (raw_col == picked)]
        break

    if "db_protein_canonical" in antigen_matches.columns:
        canon_col = antigen_matches["db_protein_canonical"]
        canon_mask = canon_col.notna() & (canon_col.astype(str).str.strip() != "")
        canonicals = canon_col[canon_mask]
        if canonicals.nunique() > 1:
            picked_canonical = canonicals.mode().iloc[0]
            antigen_matches = antigen_matches[canon_mask & (canon_col == picked_canonical)]

    if "host_species" in antigen_matches.columns:
        hs = canonicalize_species_labels(antigen_matches["host_species"]).dropna()
        if len(hs) > 0:
            picked_hs = hs.mode().iloc[0]
            df.loc[idx, "db_host_species"] = picked_hs
            if picked_hs != query_binomial:
                strength = f"{strength}_cross"

    df.loc[idx, "db_match"] = True
    df.loc[idx, "db_match_strength"] = strength
    if distance is not None:
        df.loc[idx, "db_match_distance"] = distance

    def _nonempty(series: pd.Series) -> pd.Series:
        s = series.dropna()
        return s[s.astype(str).str.strip() != ""]

    if "epitope" in antigen_matches.columns:
        epitopes = _nonempty(antigen_matches["epitope"])
        if len(epitopes) > 0:
            df.loc[idx, "db_epitope"] = epitopes.mode().iloc[0]

    if "species" in antigen_matches.columns:
        species = canonicalize_species_labels(antigen_matches["species"]).dropna()
        if len(species) > 0:
            df.loc[idx, "db_species"] = species.mode().iloc[0]

    if "antigen_gene" in antigen_matches.columns:
        proteins = _nonempty(antigen_matches["antigen_gene"])
        if len(proteins) > 0:
            df.loc[idx, "db_protein"] = proteins.mode().iloc[0]

    if "db_protein_canonical" in antigen_matches.columns:
        canonicals = _nonempty(antigen_matches["db_protein_canonical"])
        if len(canonicals) > 0:
            df.loc[idx, "db_protein_canonical"] = canonicals.mode().iloc[0]

    if "db_antigen_gene" in antigen_matches.columns:
        ag_genes = _nonempty(antigen_matches["db_antigen_gene"])
        if len(ag_genes) > 0:
            df.loc[idx, "db_antigen_gene"] = ag_genes.mode().iloc[0]
    else:
        prot = df.loc[idx, "db_protein"]
        canon = df.loc[idx, "db_protein_canonical"]
        sp = df.loc[idx, "db_species"]
        df.loc[idx, "db_antigen_gene"] = resolve_antigen_gene(
            prot if isinstance(prot, str) else None,
            canonical_protein=canon if isinstance(canon, str) else None,
            species=sp if isinstance(sp, str) else None,
        )

    if "mhc_allele" in antigen_matches.columns:
        mhcs = _nonempty(antigen_matches["mhc_allele"])
        if len(mhcs) > 0:
            df.loc[idx, "db_mhc"] = mhcs.mode().iloc[0]

    if "db_category" in matches.columns:
        category, dominant, detail, counts = _summarize_match_categories(
            matches["db_category"]
        )
        df.loc[idx, "db_category"] = category
        df.loc[idx, "db_category_dominant"] = dominant
        df.loc[idx, "db_category_detail"] = detail
        df.loc[idx, "db_category_counts"] = counts

    if "database" in matches.columns:
        dbs = matches["database"].dropna().astype(str).unique()
        df.loc[idx, "db_database"] = ";".join(dbs)
    if "is_viral" in matches.columns:
        from ._schema import truthy_flag_series

        df.loc[idx, "is_viral"] = bool(truthy_flag_series(matches["is_viral"]).any())
    elif "db_category" in matches.columns:
        df.loc[idx, "is_viral"] = bool((matches["db_category"] == CATEGORY_VIRAL).any())

    if partial:
        df.loc[idx, "db_match_partial"] = True

    # #56: structured match-confidence signals + composite score. Each
    # signal is None when the underlying data isn't available so
    # downstream code can recognise "couldn't be checked" vs "checked
    # and found no agreement".
    if "v_beta" in matches.columns:
        row_s = df.loc[idx]
        clone_v_beta = ""
        for vcol in ("beta_v_gene", "v_beta", "TRB_1_v_gene", "v_b_gene"):
            cand_v = _canonical_v_gene(row_s.get(vcol))
            if cand_v:
                clone_v_beta = cand_v
                break
        if clone_v_beta:
            db_v_betas = matches["v_beta"].dropna().map(_canonical_v_gene)
            db_v_betas = db_v_betas[db_v_betas != ""]
            if len(db_v_betas) > 0:
                df.loc[idx, "db_v_gene_agreement"] = float(
                    (db_v_betas == clone_v_beta).mean()
                )

    if "reference" in matches.columns:
        refs = matches["reference"].dropna().astype(str)
        refs = refs[refs.str.strip() != ""]
        df.loc[idx, "db_n_studies"] = int(refs.nunique())

    if "db_category" in matches.columns:
        cat_counts = matches["db_category"].dropna().value_counts()
        if len(cat_counts) > 0:
            total = int(cat_counts.sum())
            df.loc[idx, "db_category_votes"] = ";".join(
                f"{cat}:{cnt / total:.2f}"
                for cat, cnt in cat_counts.items()
            )

    df.loc[idx, "db_match_score"] = _compute_match_score(
        strength=strength,
        distance=distance,
        n_studies=df.loc[idx].get("db_n_studies"),
        v_gene_agreement=df.loc[idx].get("db_v_gene_agreement"),
        match_mode=match_mode,
    )


# Base scores per match strength label. ``_cross`` and ``_near`` suffixes
# get multiplicative penalties, applied in :func:`_compute_match_score`.
_BASE_STRENGTH_SCORE = {
    "ab": 1.0,
    "b_only": 0.7,
}
_NEAR_PENALTY = 0.7   # flat penalty for Levenshtein-1 *_near matches
_CROSS_PENALTY = 0.5  # *_cross = base * 0.5
_TCRDIST_SCORE_SCALE = {
    "ab": 48.0,
    "b_only": 24.0,
}


def _compute_match_score(
    strength: str,
    distance: int | None,
    n_studies: object,
    v_gene_agreement: object,
    *,
    match_mode: str = "exact",
) -> float:
    """Combine the structured-confidence signals into a single
    ``db_match_score`` ∈ [0, 1] (#56).

    Formula:

    1. Start from ``base = _BASE_STRENGTH_SCORE[strength_stem]`` —
       1.0 for αβ, 0.7 for β-only.
    2. Apply a proximity factor when ``strength`` carries ``_near``:
       - For ``match_mode == "tcrdist"`` with ``distance > 0``, decay smoothly
         with TCRdist: ``max(0.4, 1 - 0.5 * (distance / scale))`` where
         ``scale`` is 48 (paired αβ) or 24 (β-only), so a conservative swap
         (``d = 3`` → 0.969×) outranks an edge-of-radius hit (``d = 48`` → 0.5×).
       - Otherwise (Levenshtein-1), apply the flat ``_NEAR_PENALTY`` (0.7×).
    3. Apply ``_CROSS_PENALTY`` (0.5×) if the strength carries the
       ``_cross`` suffix (non-human host species, #83 / #54).
    4. Reduce by up to 30% for V-gene disagreement when measurable:
       ``factor = 1 - 0.3 * (1 - v_gene_agreement)``. ``None`` (unknown
       — DB or clone missing V-gene info) is treated as 1.0 (neutral).
    5. Reduce for single-study evidence (Britanova / Emerson style
       repeats-from-one-paper concern from #56):
       ``factor = 1 - 0.3 / max(n_studies, 1)``. So 1 study → 0.7,
       2 → 0.85, 3+ → 0.9 and approaching 1.0. ``None`` and 0 are
       treated as 1 study.

    Returns a float rounded to 3 decimals so the score is stable
    across pandas/numpy float representations and reads cleanly in
    CSV output.
    """
    stem = strength
    # Suffixes can stack as ``..._near_cross``; peel ``_cross`` first
    # because it's always outermost (added in ``_annotate_match`` after
    # ``_near`` is already on the strength label).
    has_cross = stem.endswith("_cross")
    if has_cross:
        stem = stem[: -len("_cross")]
    has_near = stem.endswith("_near")
    if has_near:
        stem = stem[: -len("_near")]
    base = _BASE_STRENGTH_SCORE.get(stem, 0.5)
    if has_near:
        if match_mode == "tcrdist" and distance is not None and distance > 0:
            scale = _TCRDIST_SCORE_SCALE.get(stem, 48.0)
            base *= max(0.4, 1.0 - 0.5 * (float(distance) / scale))
        else:
            base *= _NEAR_PENALTY
    if has_cross:
        base *= _CROSS_PENALTY

    if isinstance(v_gene_agreement, (int, float)) and not pd.isna(v_gene_agreement):
        v_factor = 1.0 - 0.3 * (1.0 - float(v_gene_agreement))
    else:
        v_factor = 1.0

    try:
        if (
            isinstance(n_studies, (SupportsInt, str))
            and not isinstance(n_studies, bool)
            and not pd.isna(n_studies)
        ):
            n = int(n_studies)
        else:
            n = 0
    except (TypeError, ValueError):
        n = 0
    n = max(n, 1)
    studies_factor = 1.0 - 0.3 / n

    score = base * v_factor * studies_factor
    return round(min(1.0, max(0.0, score)), 3)
