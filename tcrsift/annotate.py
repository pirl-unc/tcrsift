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
"""
TCR annotation using public databases for TCRsift.

Matches TCRs against VDJdb, IEDB, and CEDAR to identify known specificities.

This module is the public facade; implementation is organized into focused
private submodules:

* :mod:`._annotate_taxonomy` — species canonicalization, category constants,
  and viral flagging.
* :mod:`._annotate_antigens` — canonical protein/antigen labels, HGNC/MGI gene
  resolution, and category classification.
* :mod:`._annotate_vdjdb` — VDJdb source discovery and format normalization.
* :mod:`._annotate_iedb` — IEDB (v3 and legacy TSV) and CEDAR loaders.
* :mod:`._annotate_matching` — exact, Levenshtein-1, and TCRdist matching plus
  distance-aware confidence scoring.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

from ._annotate_antigens import (
    _BARE_HGNC_SYMBOL_RE,  # noqa: F401
    _BARE_MGI_SYMBOL_RE,  # noqa: F401
    _CANONICAL_PROTEIN_TO_GENE_HGNC,  # noqa: F401
    _CANONICAL_PROTEIN_TO_GENE_MGI,  # noqa: F401
    _CEA_MATCH_RE,  # noqa: F401
    _CEA_OTHER_PARALOG_RE,  # noqa: F401
    _HOST_SPECIES_SET,  # noqa: F401
    _INLINE_BRACKET_ORG_RE,  # noqa: F401
    _MAGE_A_BARE_RE,  # noqa: F401
    _MAGE_NUMBERED_RE,  # noqa: F401
    _NON_GENE_BARE_TOKENS,  # noqa: F401
    _NON_GENE_CANONICAL_ANTIGENS,  # noqa: F401
    _SELF_TUMOR_PROTEIN_RULES,  # noqa: F401
    _TUMOR_SELF_CANONICAL_LABELS,  # noqa: F401
    CANONICAL_ANTIGEN_ALIASES,  # noqa: F401
    _extract_org_hint,  # noqa: F401
    _format_category_counts,  # noqa: F401
    _summarize_match_categories,  # noqa: F401
    canonicalize_antigen,  # noqa: F401
    canonicalize_antigens,  # noqa: F401
    classify_category,  # noqa: F401
    resolve_antigen_gene,  # noqa: F401
    resolve_antigen_genes,  # noqa: F401
)
from ._annotate_iedb import (
    _VALID_CDR3_ANCHOR_ENDS,  # noqa: F401
    _apply_iedb_epitope_overrides,  # noqa: F401
    _infer_iedb_host_species,  # noqa: F401
    _load_iedb_legacy_tsv,  # noqa: F401
    _load_iedb_v3,  # noqa: F401
    _looks_like_iedb_v3,  # noqa: F401
    _normalize_iedb_iri,  # noqa: F401
    _upgrade_iedb_cdr3_with_junction,  # noqa: F401
    load_cedar,  # noqa: F401
    load_iedb,  # noqa: F401
    load_iedb_epitope_lookup,  # noqa: F401
)
from ._annotate_matching import (
    _BASE_STRENGTH_SCORE,  # noqa: F401
    _CROSS_PENALTY,  # noqa: F401
    _NEAR_PENALTY,  # noqa: F401
    _TCRDIST_SCORE_SCALE,  # noqa: F401
    MATCH_MODES,  # noqa: F401
    MATCH_STRICTNESS_MODES,  # noqa: F401
    _annotate_match,  # noqa: F401
    _build_cdr3_neighbor_index,  # noqa: F401
    _canonical_v_gene,  # noqa: F401
    _canonical_variants,  # noqa: F401
    _compute_match_score,  # noqa: F401
    _find_lev_neighbors,  # noqa: F401
    _levenshtein_distance_at_most_1,  # noqa: F401
    _pick_v_gene_col,  # noqa: F401
    match_clonotypes,  # noqa: F401
)
from ._annotate_taxonomy import (
    BACTERIAL_SPECIES_PATTERNS,  # noqa: F401
    CANONICAL_SPECIES_ALIASES,  # noqa: F401
    CANONICAL_SPECIES_CONTAINS,  # noqa: F401
    CATEGORY_BACTERIAL,  # noqa: F401
    CATEGORY_CONTRADICTORY,  # noqa: F401
    CATEGORY_OTHER,  # noqa: F401
    CATEGORY_SELF,  # noqa: F401
    CATEGORY_TUMOR_SELF,  # noqa: F401
    CATEGORY_UNKNOWN,  # noqa: F401
    CATEGORY_VIRAL,  # noqa: F401
    DB_CATEGORY_DETAIL_CONTRADICTORY_DOMINANT,  # noqa: F401
    TUMOR_SELF_ANTIGEN_PATTERNS,  # noqa: F401
    UNKNOWN_SPECIES_TOKENS,  # noqa: F401
    VIRAL_SPECIES_PATTERNS,  # noqa: F401
    _canonicalize_database_species,  # noqa: F401
    _fallback_species_label,  # noqa: F401
    _flag_viral,  # noqa: F401
    _match_viral_species_lower,  # noqa: F401
    _species_alias_key,  # noqa: F401
    canonicalize_species,  # noqa: F401
    canonicalize_species_labels,  # noqa: F401
)
from ._annotate_vdjdb import (
    _VDJDB_CANONICAL_FILENAMES,  # noqa: F401
    _VDJDB_SIDECAR_SUFFIXES,  # noqa: F401
    _normalize_vdjdb_long,  # noqa: F401
    _normalize_vdjdb_paired,  # noqa: F401
    _normalize_vdjdb_relational,  # noqa: F401
    _pick_vdjdb_source,  # noqa: F401
    _probe_vdjdb_dir_single_level,  # noqa: F401
    load_vdjdb,  # noqa: F401
)
from .pgen import annotate_publicness as _annotate_publicness

logger = logging.getLogger(__name__)


def _apply_publicness(
    df: pd.DataFrame,
    *,
    cdr3_col: str,
    v_gene_col: str,
    j_gene_col: str,
    log_summary: bool,
    species: str = "human",
) -> pd.DataFrame:
    """Helper used by ``annotate_clonotypes`` to add publicness on
    both the no-DB short-circuit path and the post-match path."""
    if cdr3_col not in df.columns:
        logger.warning(
            f"add_publicness=True but {cdr3_col!r} not in DataFrame; "
            "skipping publicness annotation"
        )
        return df
    df = _annotate_publicness(
        df,
        cdr3_col=cdr3_col,
        v_gene_col=v_gene_col,
        j_gene_col=j_gene_col,
        species=species,
    )
    if log_summary:
        n_public = int((df["publicness"] >= 0.5).sum())
        logger.info(
            f"  Publicness: {n_public:,}/{len(df):,} clones above 0.5 "
            "(consider discounting their DB matches)"
        )
    return df


def load_databases(
    vdjdb_path: str | Path | None = None,
    iedb_path: str | Path | None = None,
    cedar_path: str | Path | None = None,
    iedb_epitope_path: str | Path | None = None,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Load and combine multiple TCR databases.

    Parameters
    ----------
    vdjdb_path : str or Path, optional
        Path to VDJdb
    iedb_path : str or Path, optional
        Path to IEDB receptor table
    cedar_path : str or Path, optional
        Path to CEDAR
    iedb_epitope_path : str or Path, optional
        Path to IEDB epitope-level table (companion to ``iedb_path``).
        When provided, ``load_iedb`` defers to its shorter/more
        canonical antigen and organism names — see :func:`load_iedb`.
    verbose : bool
        Print progress information.

    Returns
    -------
    pd.DataFrame
        Combined database with standardized columns
    """
    dfs = []

    if vdjdb_path:
        dfs.append(load_vdjdb(vdjdb_path, verbose=verbose))
    if iedb_path:
        dfs.append(load_iedb(iedb_path, epitope_path=iedb_epitope_path))
    if cedar_path:
        dfs.append(load_cedar(cedar_path))

    if not dfs:
        raise ValueError("At least one database path must be provided")

    # Combine and deduplicate
    combined = pd.concat(dfs, ignore_index=True)

    # Keep only rows with at least a beta CDR3
    combined = combined[combined["cdr3_beta"].notna() & (combined["cdr3_beta"] != "")]

    if verbose:
        logger.info(f"Combined database has {len(combined)} entries")
    return combined


def annotate_clonotypes(
    clonotypes: pd.DataFrame,
    vdjdb_path: str | Path | None = None,
    iedb_path: str | Path | None = None,
    cedar_path: str | Path | None = None,
    iedb_epitope_path: str | Path | None = None,
    match_by: str = "CDR3ab",
    match_strictness: str | None = None,
    match_mode: str = "exact",
    max_distance: int | None = None,
    exclude_viral: bool = False,
    flag_only: bool = False,
    *,
    verbose: bool = True,
    show_progress: bool = True,
    add_publicness: bool = False,
    publicness_cdr3_col: str = "CDR3_beta",
    publicness_v_gene_col: str = "beta_v_gene",
    publicness_j_gene_col: str = "beta_j_gene",
    species: str = "human",
    host_species_filter: str = "all",
) -> pd.DataFrame:
    """Main annotation function."""
    from .species import resolve_species

    resolved_species = resolve_species(species, df=clonotypes, warn_mismatch=False)
    _DEFAULT_ANNOTATION_COLUMNS = {
        "db_match": False,
        "db_match_partial": False,
        "db_match_strength": None,
        "db_match_distance": None,
        "db_match_score": None,
        "db_v_gene_agreement": None,
        "db_n_studies": None,
        "db_category_votes": None,
        "db_epitope": None,
        "db_protein": None,
        "db_protein_canonical": None,
        "db_antigen_gene": None,
        "db_species": None,
        "db_host_species": None,
        "db_mhc": None,
        "db_category": None,
        "db_category_dominant": None,
        "db_category_detail": None,
        "db_category_counts": None,
        "db_database": None,
        "is_viral": False,
    }

    if not any([vdjdb_path, iedb_path, cedar_path]):
        if verbose:
            logger.info("No annotation database paths provided; returning input with empty annotations")
        df = clonotypes.copy()
        if "CDR3ab" not in df.columns and {"CDR3_alpha", "CDR3_beta"} <= set(df.columns):
            df["CDR3ab"] = df["CDR3_alpha"].fillna("") + "_" + df["CDR3_beta"].fillna("")
        for col, default in _DEFAULT_ANNOTATION_COLUMNS.items():
            if col not in df.columns:
                df[col] = default
        if add_publicness:
            df = _apply_publicness(
                df,
                cdr3_col=publicness_cdr3_col,
                v_gene_col=publicness_v_gene_col,
                j_gene_col=publicness_j_gene_col,
                log_summary=False,
                species=resolved_species,
            )
        return df

    database = load_databases(
        vdjdb_path=vdjdb_path,
        iedb_path=iedb_path,
        cedar_path=cedar_path,
        iedb_epitope_path=iedb_epitope_path,
        verbose=verbose,
    )

    df = match_clonotypes(
        clonotypes,
        database,
        match_by=match_by,
        match_strictness=match_strictness,
        match_mode=match_mode,
        max_distance=max_distance,
        verbose=verbose,
        show_progress=show_progress,
        species=resolved_species,
        host_species_filter=host_species_filter,
    )

    if exclude_viral and not flag_only:
        initial = len(df)
        df = df[~df["is_viral"]]
        if verbose:
            logger.info(f"Excluded {initial - len(df)} viral clones")

    if add_publicness:
        df = _apply_publicness(
            df,
            cdr3_col=publicness_cdr3_col,
            v_gene_col=publicness_v_gene_col,
            j_gene_col=publicness_j_gene_col,
            log_summary=verbose,
            species=resolved_species,
        )

    return df


def get_annotation_summary(clonotypes: pd.DataFrame) -> dict:
    """
    Get summary of annotation results.

    Returns
    -------
    dict
        Summary statistics
    """
    summary = {
        "total": len(clonotypes),
        "matched": clonotypes["db_match"].sum() if "db_match" in clonotypes.columns else 0,
        "viral": clonotypes["is_viral"].sum() if "is_viral" in clonotypes.columns else 0,
    }

    if "db_database" in clonotypes.columns:
        db_counts = {}
        for db in ["VDJdb", "IEDB", "CEDAR"]:
            db_counts[db] = clonotypes["db_database"].fillna("").str.contains(db).sum()
        summary["database_breakdown"] = db_counts

    if "db_species" in clonotypes.columns:
        species_counts = clonotypes["db_species"].value_counts().head(10).to_dict()
        summary["top_species"] = species_counts

    return summary
