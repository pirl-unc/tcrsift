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
T cell phenotyping for TCRsift.

Classifies cells as CD4+ or CD8+ based on gene expression markers.
"""

from __future__ import annotations

import logging

import anndata as ad
import numpy as np
import pandas as pd

from ._dtypes import rehydrate_obs
from .validation import (
    TCRsiftValidationError,
    validate_anndata,
    validate_numeric_param,
)

logger = logging.getLogger(__name__)


# T cell type categories in order of confidence
TCELL_TYPE_CATEGORIES = [
    "Confident CD8+",
    "Confident CD4+",
    "Likely CD8+",
    "Likely CD4+",
    "Unknown",
]


def classify_tcell_type(
    cd4_expr: float,
    cd8_expr: float,
    cd4_cd8_ratio: float = 3.0,
) -> str:
    """
    Classify a single cell as CD4+ or CD8+ based on expression.

    This is the CD4/CD8-ratio typer. For general cell typing (myeloid, B/plasma,
    NK, DC, stroma, and T sub-states) it is superseded by
    :func:`tcrsift.annotate_cells.annotate_cells` (#312), where CD4/CD8 is the
    T-cell branch; this stays as a thin, dependency-free back-compat shim.

    Parameters
    ----------
    cd4_expr : float
        CD4 gene expression (raw counts)
    cd8_expr : float
        CD8A + CD8B combined expression (raw counts)
    cd4_cd8_ratio : float
        Ratio threshold for confident classification

    Returns
    -------
    str
        T cell type classification
    """
    # Avoid division by zero
    cd4_safe = cd4_expr + 1
    cd8_safe = cd8_expr + 1

    ratio_cd8_over_cd4 = cd8_safe / cd4_safe
    ratio_cd4_over_cd8 = cd4_safe / cd8_safe

    if ratio_cd8_over_cd4 > cd4_cd8_ratio:
        return "Confident CD8+"
    elif ratio_cd4_over_cd8 > cd4_cd8_ratio:
        return "Confident CD4+"
    elif cd8_expr > 0 and cd4_expr == 0:
        return "Likely CD8+"
    elif cd4_expr > 0 and cd8_expr == 0:
        return "Likely CD4+"
    else:
        return "Unknown"


def phenotype_cells(
    adata: ad.AnnData,
    cd4_cd8_ratio: float = 3.0,
    min_cd3_reads: int = 10,
    verbose: bool = True,
    show_progress: bool = True,
) -> ad.AnnData:
    """
    Add T cell phenotype classification to AnnData object.

    Parameters
    ----------
    adata : ad.AnnData
        AnnData with T cell marker expression in obs (CD3, CD4, CD8)
    cd4_cd8_ratio : float
        Ratio threshold for confident CD4/CD8 classification
    min_cd3_reads : int
        Minimum CD3 reads to consider a valid T cell
    verbose : bool
        Print detailed progress information
    show_progress : bool
        Show progress bar

    Returns
    -------
    ad.AnnData
        AnnData with Tcell_type column added to obs
    """
    # Validate inputs
    adata = validate_anndata(adata, "input AnnData", min_cells=1)
    validate_numeric_param(cd4_cd8_ratio, "cd4_cd8_ratio", min_value=1.0)
    validate_numeric_param(min_cd3_reads, "min_cd3_reads", min_value=0)

    # Re-pin obs dtypes after any prior h5ad round-trip.
    rehydrate_obs(adata)

    logger.info(f"Phenotyping {len(adata):,} cells with CD4/CD8 ratio threshold {cd4_cd8_ratio}")

    # Check for required columns
    required_cols = ["CD4", "CD8"]
    missing = [c for c in required_cols if c not in adata.obs.columns]
    if missing:
        # Try to compute CD8 from CD8A + CD8B / CD8B1
        cd8b_col = "CD8B" if "CD8B" in adata.obs.columns else ("CD8B1" if "CD8B1" in adata.obs.columns else None)
        if "CD8" in missing and "CD8A" in adata.obs.columns and cd8b_col is not None:
            adata.obs["CD8"] = adata.obs["CD8A"].fillna(0) + adata.obs[cd8b_col].fillna(0)
            missing.remove("CD8")
            if verbose:
                logger.info(f"  Computed CD8 = CD8A + {cd8b_col}")
        if missing:
            available = list(adata.obs.columns)[:20]
            raise TCRsiftValidationError(
                f"Missing required columns for phenotyping: {missing}",
                hint=f"Available columns: {available}. "
                "Make sure the data was loaded with load_samples() or has CD4/CD8 expression columns.",
            )

    # Validate marker columns have valid values
    for col in ["CD4", "CD8"]:
        if col in adata.obs.columns:
            if adata.obs[col].isna().all():
                raise TCRsiftValidationError(
                    f"Column '{col}' contains only missing values",
                    hint="Check that gene expression data was loaded correctly.",
                )

    if verbose:
        logger.info("  Classifying cells by CD4/CD8 expression...")

    # Vectorized classification (much faster than row-by-row iteration)
    cd4_expr = adata.obs["CD4"].fillna(0).to_numpy(dtype=float)
    cd8_expr = adata.obs["CD8"].fillna(0).to_numpy(dtype=float)

    # Compute ratios with +1 to avoid division by zero
    cd4_safe = cd4_expr + 1
    cd8_safe = cd8_expr + 1
    ratio_cd8_over_cd4 = cd8_safe / cd4_safe
    ratio_cd4_over_cd8 = cd4_safe / cd8_safe

    # Initialize with "Unknown"
    tcell_types = np.array(["Unknown"] * len(adata), dtype=object)

    # Apply classification rules (order matters - more specific rules last)
    # Likely CD4+ (CD4 > 0, CD8 == 0, but ratio not high enough)
    tcell_types[(cd4_expr > 0) & (cd8_expr == 0)] = "Likely CD4+"
    # Likely CD8+ (CD8 > 0, CD4 == 0, but ratio not high enough)
    tcell_types[(cd8_expr > 0) & (cd4_expr == 0)] = "Likely CD8+"
    # Confident CD4+ (ratio exceeds threshold)
    tcell_types[ratio_cd4_over_cd8 > cd4_cd8_ratio] = "Confident CD4+"
    # Confident CD8+ (ratio exceeds threshold)
    tcell_types[ratio_cd8_over_cd4 > cd4_cd8_ratio] = "Confident CD8+"

    # CD3 filter (evaluated before pre_sorted rescue so non-T contaminants stay Unknown)
    if "CD3" not in adata.obs.columns:
        cd3_parts = [c for c in ("CD3D", "CD3E", "CD3G") if c in adata.obs.columns]
        if cd3_parts:
            adata.obs["CD3"] = sum(adata.obs[c].fillna(0) for c in cd3_parts)
    if "CD3" in adata.obs.columns:
        adata.obs["filter:min_cd3"] = adata.obs["CD3"].fillna(0) >= min_cd3_reads
        n_pass_cd3 = adata.obs["filter:min_cd3"].sum()
        if verbose:
            logger.info(
                f"  CD3 filter (>={min_cd3_reads} reads): {n_pass_cd3:,}/{len(adata):,} cells pass"
            )
    else:
        adata.obs["filter:min_cd3"] = True
        if verbose:
            logger.info("  CD3 column not found, skipping CD3 filter")

    # On FACS pre-sorted CD4 or CD8 samples (`pre_sorted` in SampleSheet),
    # CD3-passing cells with double-zero coreceptor counts (`CD4 == 0, CD8 == 0`,
    # common in human CD4 scRNA-seq due to low CD4 mRNA copy number) inherit
    # `"Likely CD4+"` / `"Likely CD8+"`, while cells expressing the opposite
    # coreceptor remain classified by their observed transcript counts.
    if "pre_sorted" in adata.obs.columns:
        pre = adata.obs["pre_sorted"].astype("string").fillna("").str.strip().str.upper().to_numpy()
        double_zero_cd3 = (
            (cd4_expr == 0)
            & (cd8_expr == 0)
            & adata.obs["filter:min_cd3"].to_numpy(dtype=bool)
        )
        cd4_rescued = double_zero_cd3 & (pre == "CD4")
        cd8_rescued = double_zero_cd3 & (pre == "CD8")
        tcell_types[cd4_rescued] = "Likely CD4+"
        tcell_types[cd8_rescued] = "Likely CD8+"
        n_rescued = int(cd4_rescued.sum() + cd8_rescued.sum())
        if verbose and n_rescued > 0:
            logger.info(
                f"  Rescued {n_rescued:,} CD3+ coreceptor-dropout cells via sample pre_sorted metadata"
            )

    adata.obs["Tcell_type"] = pd.Categorical(tcell_types, categories=TCELL_TYPE_CATEGORIES)

    # Add convenience columns
    adata.obs["is_CD8"] = adata.obs["Tcell_type"].str.contains("CD8")
    adata.obs["is_CD4"] = adata.obs["Tcell_type"].str.contains("CD4")
    adata.obs["is_confident"] = adata.obs["Tcell_type"].str.startswith("Confident")

    # Combined filter for confident T cells with complete TCR
    has_tcr = adata.obs.get("has_both_chains", pd.Series(True, index=adata.obs_names))
    adata.obs["confident_and_complete"] = (
        adata.obs["is_confident"] & has_tcr & adata.obs["filter:min_cd3"]
    )

    # Log summary
    type_counts = adata.obs["Tcell_type"].value_counts()
    if verbose:
        logger.info("  Phenotyping results:")
        for tcell_type in TCELL_TYPE_CATEGORIES:
            count = type_counts.get(tcell_type, 0)
            pct = count / len(adata) * 100
            logger.info(f"    {tcell_type}: {count:,} ({pct:.1f}%)")

        n_confident_complete = adata.obs["confident_and_complete"].sum()
        logger.info(f"  Confident cells with complete TCR: {n_confident_complete:,}")

    return adata


def validate_phenotype_vs_expected(
    adata: ad.AnnData,
) -> list[str]:
    """
    Compare observed phenotypes to expected based on sample metadata.

    Returns list of warning messages for mismatches.
    """
    warnings = []

    obs = adata.obs
    assert isinstance(obs, pd.DataFrame)
    if "expected_tcell_type" not in obs.columns or "sample" not in obs.columns:
        return warnings

    for sample, sample_data in obs.dropna(subset=["sample"]).groupby("sample", observed=True):

        expected = sample_data["expected_tcell_type"].iloc[0]
        if pd.isna(expected) or expected == "mixed":
            continue

        # Count observed types
        observed_cd8 = sample_data["is_CD8"].sum()
        observed_cd4 = sample_data["is_CD4"].sum()
        total = len(sample_data)

        if total == 0:
            continue

        cd8_pct = observed_cd8 / total * 100
        cd4_pct = observed_cd4 / total * 100

        if expected == "CD8" and cd4_pct > 50:
            warnings.append(
                f"Sample '{sample}': Expected CD8+ but found {cd4_pct:.1f}% CD4+ cells. "
                "This may indicate antigen cross-presentation or incorrect metadata."
            )
        elif expected == "CD4" and cd8_pct > 50:
            warnings.append(
                f"Sample '{sample}': Expected CD4+ but found {cd8_pct:.1f}% CD8+ cells. "
                "This may indicate MHC-I restricted epitopes or incorrect metadata."
            )

    return warnings


def filter_by_tcell_type(
    adata: ad.AnnData,
    tcell_type: str = "cd8",
    verbose: bool = True,
) -> ad.AnnData:
    """
    Filter AnnData to only include cells of specified T cell type.

    Parameters
    ----------
    adata : ad.AnnData
        AnnData with Tcell_type column
    tcell_type : str
        Type to keep: "cd8", "cd4", or "both"
    verbose : bool
        Print progress information

    Returns
    -------
    ad.AnnData
        Filtered AnnData
    """
    # Validate inputs
    adata = validate_anndata(adata, "input AnnData")

    if "Tcell_type" not in adata.obs.columns:
        raise TCRsiftValidationError(
            "AnnData must have 'Tcell_type' column for T cell type filtering",
            hint="Run phenotype_cells() first to classify cells by CD4/CD8 expression.",
        )

    valid_types = ["cd8", "cd4", "both"]
    if tcell_type.lower() not in valid_types:
        raise TCRsiftValidationError(
            f"Invalid tcell_type: '{tcell_type}'",
            hint=f"Valid options are: {valid_types}",
        )

    rehydrate_obs(adata)
    is_cd8 = (
        adata.obs["is_CD8"].to_numpy(dtype=bool)
        if "is_CD8" in adata.obs.columns
        else adata.obs["Tcell_type"].astype(str).str.contains("CD8", na=False).to_numpy(dtype=bool)
    )
    is_cd4 = (
        adata.obs["is_CD4"].to_numpy(dtype=bool)
        if "is_CD4" in adata.obs.columns
        else adata.obs["Tcell_type"].astype(str).str.contains("CD4", na=False).to_numpy(dtype=bool)
    )
    n_total = len(adata)
    if tcell_type.lower() == "cd8":
        mask = is_cd8
        if verbose:
            pct = (mask.sum() / n_total * 100) if n_total > 0 else 0.0
            logger.info(
                f"Filtering to CD8+ cells: {mask.sum():,} of {n_total:,} ({pct:.1f}%)"
            )
    elif tcell_type.lower() == "cd4":
        mask = is_cd4
        if verbose:
            pct = (mask.sum() / n_total * 100) if n_total > 0 else 0.0
            logger.info(
                f"Filtering to CD4+ cells: {mask.sum():,} of {n_total:,} ({pct:.1f}%)"
            )
    else:  # both
        mask = is_cd8 | is_cd4
        if verbose:
            pct = (mask.sum() / n_total * 100) if n_total > 0 else 0.0
            logger.info(
                f"Keeping both CD4+ and CD8+ cells: {mask.sum():,} of {n_total:,} ({pct:.1f}%)"
            )

    if mask.sum() == 0:
        raise TCRsiftValidationError(
            f"No cells remain after filtering to {tcell_type.upper()}+ cells",
            hint="Check your phenotyping results. The data may not contain cells of this type.",
        )

    return adata[mask].copy()


def apply_cd3_gate(adata: ad.AnnData, min_cd3_reads: int) -> ad.AnnData:
    """Restrict ``adata`` to cells passing the CD3 read gate.

    ``phenotype_cells`` records ``filter:min_cd3`` (``CD3 >= min_cd3_reads``) but
    nothing downstream consumed it, so ``min_cd3_reads`` was a dead parameter —
    cells entered clonotype aggregation via the ``is_CD8`` mask only (#172). This
    applies that gate, dropping low-CD3 (likely non-T / ambient) cells.

    No-op (returns the input unchanged) when ``min_cd3_reads <= 0`` or the
    ``filter:min_cd3`` column is absent. Note a raw CD3 UMI count scales with
    sequencing depth, so a fixed floor is depth-dependent across datasets.
    """
    if min_cd3_reads <= 0 or "filter:min_cd3" not in adata.obs.columns:
        return adata
    if "CD3" in adata.obs.columns:
        mask = pd.to_numeric(adata.obs["CD3"], errors="coerce").fillna(0) >= min_cd3_reads
        return adata[mask.to_numpy(dtype=bool)].copy()
    from ._schema import truthy_flag_series

    return adata[truthy_flag_series(adata.obs["filter:min_cd3"]).to_numpy(dtype=bool)].copy()


def get_phenotype_summary(adata: ad.AnnData) -> pd.DataFrame:
    """
    Get summary of T cell phenotypes by sample.

    Returns
    -------
    pd.DataFrame
        Summary with counts and percentages per sample
    """
    obs = adata.obs
    assert isinstance(obs, pd.DataFrame)
    if "Tcell_type" not in obs.columns:
        raise ValueError("AnnData must have Tcell_type column. Run phenotype_cells first.")

    summary_data = []
    if "sample" in obs.columns:
        groups = obs.dropna(subset=["sample"]).groupby("sample", observed=True)
    else:
        groups = [("all", obs)]
    for sample, sample_data in groups:
        total = len(sample_data)

        row = {
            "sample": sample,
            "total_cells": total,
        }

        for tcell_type in TCELL_TYPE_CATEGORIES:
            count = (sample_data["Tcell_type"] == tcell_type).sum()
            row[tcell_type] = count
            row[f"{tcell_type}_pct"] = count / total * 100 if total > 0 else 0

        # Add expected type if available
        if "expected_tcell_type" in sample_data.columns:
            row["expected_type"] = (
                sample_data["expected_tcell_type"].iloc[0] if total > 0 else None
            )

        summary_data.append(row)

    return pd.DataFrame(summary_data)
