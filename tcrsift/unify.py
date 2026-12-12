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
Multi-experiment unification for TCRsift.

Functions for merging clonotype data from multiple experiments into a
unified table with source tracking and combined statistics.
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd

from .validation import TCRsiftValidationError

logger = logging.getLogger(__name__)


def merge_experiments(
    experiments: list[tuple[pd.DataFrame, str]],
    *,
    key_cols: list[str] | None = None,
    count_cols: list[str] | None = None,
    gex_cols: list[str] | None = None,
    add_occurrence_flags: bool = True,
    add_combined_stats: bool = True,
    verbose: bool = True,
    show_progress: bool = True,
) -> pd.DataFrame:
    """
    Merge clonotype data from multiple experiments into a unified table.

    Creates a single DataFrame with prefixed columns from each experiment,
    occurrence flags (occurs_in_*), and combined statistics.

    Parameters
    ----------
    experiments : list of (DataFrame, name) tuples
        List of (clonotype_df, experiment_name) pairs
    key_cols : list of str, optional
        Columns to use as merge keys (default: CDR3_pair, CDR3_alpha, CDR3_beta)
    count_cols : list of str, optional
        Count columns to combine across sources (default: auto-detect)
    gex_cols : list of str, optional
        Gene expression columns to combine (default: auto-detect)
    add_occurrence_flags : bool
        Add 'occurs_in_*' boolean columns for each source
    add_combined_stats : bool
        Add combined statistics across all sources
    verbose : bool
        Print progress information
    show_progress : bool
        Show progress bar

    Returns
    -------
    pd.DataFrame
        Unified clonotype table with prefixed columns and combined stats

    Examples
    --------
    >>> unified = merge_experiments([
    ...     (til_df, "TIL"),
    ...     (culture_df, "Culture"),
    ...     (amplify_df, "Amplify"),
    ... ])
    """
    if not experiments:
        raise TCRsiftValidationError(
            "No experiments provided to merge",
            hint="Provide a list of (DataFrame, name) tuples",
        )

    # Experiment names become column prefixes (``{name}.{col}``) and occurrence
    # flags (``occurs_in_{name}``). Duplicate names produce colliding prefixed
    # columns, which the outer merge then silently suffixes ``_x``/``_y`` so the
    # combined-stat aggregation reads only one — wrong counts, no error. Reject.
    names = [name for _df, name in experiments]
    if len(set(names)) != len(names):
        dupes = sorted({n for n in names if names.count(n) > 1})
        raise TCRsiftValidationError(
            f"Duplicate experiment name(s) passed to merge_experiments: {dupes}",
            hint="Each (DataFrame, name) must have a unique name; names become "
            "column prefixes and occurrence flags.",
        )

    if key_cols is None:
        key_cols = ["CDR3_pair", "CDR3_alpha", "CDR3_beta"]

    from ._schema import MISSING_SCALAR_TOKENS

    def _clean_str_col(s: pd.Series) -> pd.Series:
        if isinstance(s.dtype, pd.CategoricalDtype):
            s = s.astype(object)
        out = s.astype("string").fillna("").str.strip()
        out = out.mask(out.str.lower().isin(MISSING_SCALAR_TOKENS), "")
        return out.astype(object)

    def _ensure_cdr3_pair(df: pd.DataFrame, name: str) -> pd.DataFrame:
        """Ensure CDR3_pair, CDR3_alpha, and CDR3_beta exist with clean empty-string missing values."""
        df_copy = df.copy()

        if "CDR3_pair" in df_copy.columns:
            df_copy["CDR3_pair"] = _clean_str_col(df_copy["CDR3_pair"])
            parts = df_copy["CDR3_pair"].str.split("/", n=1, expand=True)
            if "CDR3_alpha" not in df_copy.columns:
                df_copy["CDR3_alpha"] = (
                    _clean_str_col(parts[0]) if parts.shape[1] > 0 else ""
                )
            else:
                df_copy["CDR3_alpha"] = _clean_str_col(df_copy["CDR3_alpha"])
            if "CDR3_beta" not in df_copy.columns:
                df_copy["CDR3_beta"] = (
                    _clean_str_col(parts[1]) if parts.shape[1] > 1 else ""
                )
            else:
                df_copy["CDR3_beta"] = _clean_str_col(df_copy["CDR3_beta"])
            # Rebuild canonical CDR3_pair from cleaned halves so whitespace or
            # stringified missing tokens inside CDR3_pair normalize identically.
            rebuilt = df_copy["CDR3_alpha"] + "/" + df_copy["CDR3_beta"]
            has_any = (df_copy["CDR3_alpha"] != "") | (df_copy["CDR3_beta"] != "")
            df_copy["CDR3_pair"] = rebuilt.where(has_any, "")
            return df_copy

        # Prefer explicit alpha/beta columns
        if "CDR3_alpha" in df_copy.columns and "CDR3_beta" in df_copy.columns:
            df_copy["CDR3_alpha"] = _clean_str_col(df_copy["CDR3_alpha"])
            df_copy["CDR3_beta"] = _clean_str_col(df_copy["CDR3_beta"])
            df_copy["CDR3_pair"] = df_copy["CDR3_alpha"] + "/" + df_copy["CDR3_beta"]
            return df_copy

        # Fall back to CDR3ab if present
        if "CDR3ab" in df_copy.columns:
            parts = _clean_str_col(df_copy["CDR3ab"]).str.split("_", n=1, expand=True)
            if "CDR3_alpha" not in df_copy.columns:
                df_copy["CDR3_alpha"] = (
                    _clean_str_col(parts[0]) if parts.shape[1] > 0 else ""
                )
            else:
                df_copy["CDR3_alpha"] = _clean_str_col(df_copy["CDR3_alpha"])
            if "CDR3_beta" not in df_copy.columns:
                df_copy["CDR3_beta"] = (
                    _clean_str_col(parts[1]) if parts.shape[1] > 1 else ""
                )
            else:
                df_copy["CDR3_beta"] = _clean_str_col(df_copy["CDR3_beta"])
            df_copy["CDR3_pair"] = df_copy["CDR3_alpha"] + "/" + df_copy["CDR3_beta"]
            return df_copy

        raise TCRsiftValidationError(
            f"Experiment '{name}' missing CDR3_pair column",
            hint="Ensure all DataFrames have CDR3_pair, or provide CDR3_alpha/CDR3_beta or CDR3ab.",
        )

    def _deduplicate_experiment(df: pd.DataFrame, name: str) -> pd.DataFrame:
        """Collapse duplicate merge-key rows within a single experiment so outer merge cannot fan out."""
        df_copy = df.copy()
        for k in key_cols:
            if k in df_copy.columns and (
                pd.api.types.is_object_dtype(df_copy[k].dtype)
                or pd.api.types.is_string_dtype(df_copy[k].dtype)
                or isinstance(df_copy[k].dtype, pd.CategoricalDtype)
            ):
                df_copy[k] = _clean_str_col(df_copy[k])
        present_keys = [k for k in key_cols if k in df_copy.columns]
        if not present_keys or not df_copy.duplicated(subset=present_keys).any():
            return df_copy
        n_dupes = int(df_copy.duplicated(subset=present_keys).sum())
        logger.warning(
            f"Experiment '{name}' has {n_dupes} duplicate clonotype key row(s); "
            "aggregating duplicates before merge."
        )
        agg_spec: dict[str, str] = {}
        for col in df_copy.columns:
            if col in present_keys:
                continue
            is_num = pd.api.types.is_numeric_dtype(df_copy[col].dtype) and not pd.api.types.is_bool_dtype(df_copy[col].dtype)
            if is_num and (
                col.endswith(".count")
                or col.endswith(".sum")
                or col in {"cell_count", "til_cell_count", "num_original_entries"}
            ):
                agg_spec[col] = "sum"
            elif is_num and ("freq" in col or col.endswith(".frac")):
                agg_spec[col] = "max"
            else:
                agg_spec[col] = "first"
        if not agg_spec:
            return df_copy.drop_duplicates(subset=present_keys, ignore_index=True)
        return df_copy.groupby(present_keys, as_index=False, sort=False, dropna=False).agg(agg_spec)

    # Normalize experiments: synthesize CDR3_pair/alpha/beta when CDR3_pair is a
    # merge key OR when a requested CDR3 key column must be derived from CDR3_pair/CDR3ab.
    # Skip requiring CDR3_pair when custom key_cols (e.g. ["CDR3_beta"]) are already present.
    needs_cdr3_pair = "CDR3_pair" in key_cols
    normalized_experiments = []
    for df, name in experiments:
        missing_keys = [k for k in key_cols if k not in df.columns]
        if needs_cdr3_pair or (
            missing_keys and any(c in df.columns for c in ("CDR3_pair", "CDR3ab", "CDR3_alpha", "CDR3_beta"))
        ):
            ensured = _ensure_cdr3_pair(df, name)
        else:
            ensured = df.copy()
        still_missing = [k for k in key_cols if k not in ensured.columns]
        if still_missing:
            raise TCRsiftValidationError(
                f"Experiment '{name}' missing merge key column(s): {still_missing}",
                hint=f"Ensure all DataFrames contain key_cols={key_cols}.",
            )
        normalized_experiments.append((_deduplicate_experiment(ensured, name), name))
    experiments = normalized_experiments

    if verbose:
        logger.info(f"Merging {len(experiments)} experiments")
        for df, name in experiments:
            logger.info(f"  {name}: {len(df):,} clonotypes")

    # Collect all unique clonotypes for logging
    summary_key = "CDR3_pair" if needs_cdr3_pair else key_cols[0]
    all_clonotypes = set()
    for df, _name in experiments:
        if summary_key in df.columns:
            all_clonotypes.update(df[summary_key].dropna())

    if verbose:
        logger.info(f"  Total unique clonotypes: {len(all_clonotypes):,}")

    # Add prefixes to each DataFrame
    prefixed_dfs = []
    source_names = []

    for df, name in experiments:
        df_copy = df.copy()

        # Map standard tcrsift count columns into total_cells.count when absent
        if "total_cells.count" not in df_copy.columns:
            for fallback_cnt in ("cell_count", "til_cell_count", "num_original_entries"):
                if fallback_cnt in df_copy.columns:
                    df_copy["total_cells.count"] = df_copy[fallback_cnt]
                    break

        # Rename columns with prefix (except key columns)
        rename_dict = {col: f"{name}.{col}" for col in df_copy.columns if col not in key_cols}
        df_copy = df_copy.rename(columns=rename_dict)
        prefixed_dfs.append(df_copy)
        source_names.append(name)

    # Merge all DataFrames
    if verbose:
        logger.info("  Merging DataFrames...")

    merged = prefixed_dfs[0]
    for df in prefixed_dfs[1:]:
        merged = pd.merge(merged, df, on=key_cols, how="outer")

    if verbose:
        logger.info(f"  Merged result: {len(merged):,} rows, {len(merged.columns)} columns")

    # Add basic metadata (guard when custom key_cols omits CDR3_alpha/CDR3_beta)
    if "CDR3_alpha" in merged.columns:
        merged["has_CDR3_alpha"] = merged["CDR3_alpha"].fillna("").astype(str).str.len() > 0
    if "CDR3_beta" in merged.columns:
        merged["has_CDR3_beta"] = merged["CDR3_beta"].fillna("").astype(str).str.len() > 0
    if "has_CDR3_alpha" in merged.columns and "has_CDR3_beta" in merged.columns:
        merged["is_paired"] = merged["has_CDR3_alpha"] & merged["has_CDR3_beta"]

    # Add occurrence flags using actual key_cols (not hardcoded CDR3_pair, #447).
    # Normalize missing/NaN values to a single sentinel so NaN keys match
    # pd.merge's equality semantics instead of failing set lookup (NaN != NaN).
    present_key_cols = [c for c in key_cols if c in merged.columns]
    if add_occurrence_flags and present_key_cols:
        if verbose:
            logger.info("  Adding occurrence flags...")
        na_sentinel = object()

        def _norm_key_val(v: object) -> object:
            return na_sentinel if pd.isna(v) else v

        if len(present_key_cols) == 1:
            kcol = present_key_cols[0]
            merged_vals = [_norm_key_val(v) for v in merged[kcol].tolist()]
            for df, name in experiments:
                clone_set = (
                    {_norm_key_val(v) for v in df[kcol].tolist()}
                    if kcol in df.columns
                    else set()
                )
                col_name = f"occurs_in_{name}"
                merged[col_name] = [v in clone_set for v in merged_vals]
                if verbose:
                    n_true = merged[col_name].sum()
                    logger.info(f"    {col_name}: {n_true:,} True")
        else:
            merged_keys = [
                tuple(_norm_key_val(v) for v in row)
                for row in zip(*(merged[c].tolist() for c in present_key_cols))
            ]
            for df, name in experiments:
                if all(c in df.columns for c in present_key_cols):
                    exp_keys = {
                        tuple(_norm_key_val(v) for v in row)
                        for row in zip(*(df[c].tolist() for c in present_key_cols))
                    }
                else:
                    exp_keys = set()
                col_name = f"occurs_in_{name}"
                merged[col_name] = [k in exp_keys for k in merged_keys]
                if verbose:
                    n_true = merged[col_name].sum()
                    logger.info(f"    {col_name}: {n_true:,} True")

    # Add combined statistics
    if add_combined_stats:
        if verbose:
            logger.info("  Computing combined statistics...")

        # Combine count columns across all sources (not just those with total_cells.count)
        count_col_names = count_cols or ["total_cells", "CD4_only", "CD8_only"]
        for count_col in count_col_names:
            input_cols = [f"{source}.{count_col}.count" for source in source_names]
            input_cols = [c for c in input_cols if c in merged.columns]
            if input_cols:
                output_col = f"combined.{count_col}.count"
                merged[output_col] = (
                    merged[input_cols]
                    .apply(pd.to_numeric, errors="coerce")
                    .fillna(0)
                    .sum(axis=1)
                )
                if verbose:
                    total = merged[output_col].sum()
                    logger.info(f"    {output_col}: {total:,.0f} total")

        # Combine GEX columns across all sources
        gex_col_names = gex_cols or ["gex.CD3", "gex.CD4", "gex.CD8"]
        for gex_col in gex_col_names:
            input_cols = [f"{source}.{gex_col}.sum" for source in source_names]
            input_cols = [c for c in input_cols if c in merged.columns]
            if input_cols:
                output_col = f"combined.{gex_col}.sum"
                merged[output_col] = (
                    merged[input_cols]
                    .apply(pd.to_numeric, errors="coerce")
                    .fillna(0)
                    .sum(axis=1)
                )

        # Compute CD4/CD8 fractions
        if "combined.total_cells.count" in merged.columns:
            total_cells = merged["combined.total_cells.count"]
            for cell_type in ["CD4_only", "CD8_only"]:
                count_col = f"combined.{cell_type}.count"
                if count_col in merged.columns:
                    frac_col = f"combined.{cell_type}.frac"
                    merged[frac_col] = merged[count_col] / total_cells.replace(0, np.nan)

    return merged


def add_phenotype_confidence(
    df: pd.DataFrame,
    *,
    cd4_sum_col: str = "combined.gex.CD4.sum",
    cd8_sum_col: str = "combined.gex.CD8.sum",
    ratio_threshold: float = 10.0,
    til_evidence_cols: list[str] | None = None,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Add phenotype confidence columns based on combined evidence.

    Computes Confident_CD4, Confident_CD8, Likely_CD4, Likely_CD8 based on:
    - Gene expression ratios across all experiments
    - TIL occurrence patterns
    - Culture type evidence

    Parameters
    ----------
    df : pd.DataFrame
        Unified clonotype DataFrame
    cd4_sum_col : str
        Column with combined CD4 expression
    cd8_sum_col : str
        Column with combined CD8 expression
    ratio_threshold : float
        Ratio threshold for confident classification
    til_evidence_cols : list of str, optional
        Columns indicating TIL CD4/CD8 evidence
    verbose : bool
        Print progress

    Returns
    -------
    pd.DataFrame
        DataFrame with confidence columns added
    """
    if verbose:
        logger.info("Adding phenotype confidence columns...")

    df = df.copy()
    cd4_sum = df.get(cd4_sum_col, pd.Series(0, index=df.index)).fillna(0)
    cd8_sum = df.get(cd8_sum_col, pd.Series(0, index=df.index)).fillna(0)

    # Confident classifications based on expression ratio
    df["Confident_CD4"] = ((cd4_sum > 0) & (cd8_sum == 0)) | (
        cd4_sum > (ratio_threshold * (1 + cd8_sum))
    )
    df["Confident_CD8"] = ((cd8_sum > 0) & (cd4_sum == 0)) | (
        cd8_sum > (ratio_threshold * (1 + cd4_sum))
    )

    # TIL evidence
    til_cd8_mask = pd.Series(False, index=df.index)
    til_cd4_mask = pd.Series(False, index=df.index)

    # ``df[col].eq(True)`` is NaN -> False, matching the old ``fillna(False)``
    # but without the object-dtype downcasting FutureWarning on object columns.
    if til_evidence_cols:
        for col in til_evidence_cols:
            if col in df.columns:
                if "CD8" in col:
                    til_cd8_mask |= df[col].eq(True)
                elif "CD4" in col:
                    til_cd4_mask |= df[col].eq(True)
    else:
        # Auto-detect TIL columns
        for col in df.columns:
            if "occurs_in_TIL" in col:
                if "CD8" in col:
                    til_cd8_mask |= df[col].eq(True)
                elif "CD4" in col:
                    til_cd4_mask |= df[col].eq(True)

    # Symmetric likely classifications: a CD8-dominant clone (e.g. cd8=10, cd4=2)
    # is Likely_CD8, never misclassified as Likely_CD4.
    df["Likely_CD8"] = (
        df["Confident_CD8"]
        | til_cd8_mask
        | (~df["Confident_CD4"] & ~til_cd4_mask & (cd8_sum > cd4_sum))
    )
    df["Likely_CD4"] = (
        df["Confident_CD4"]
        | til_cd4_mask
        | (~df["Confident_CD8"] & ~til_cd8_mask & (cd4_sum > cd8_sum))
    )

    if verbose:
        logger.info(f"  Confident CD4+: {df['Confident_CD4'].sum():,}")
        logger.info(f"  Confident CD8+: {df['Confident_CD8'].sum():,}")
        logger.info(f"  Likely CD4+: {df['Likely_CD4'].sum():,}")
        logger.info(f"  Likely CD8+: {df['Likely_CD8'].sum():,}")

    return df


def compute_condition_statistics(
    df: pd.DataFrame,
    conditions: list[str],
    *,
    source_prefix: str | None = None,
    verbose: bool = True,
    show_progress: bool = True,
) -> pd.DataFrame:
    """
    Compute per-condition statistics for antigen specificity analysis.

    Parameters
    ----------
    df : pd.DataFrame
        Unified clonotype DataFrame
    conditions : list of str
        Condition names (e.g., ["pool1", "pool2", "pool3"])
    source_prefix : str, optional
        Prefix for condition columns (e.g., "culture" -> "culture.condition_pool1.count")
    verbose : bool
        Print progress
    show_progress : bool
        Show progress bar

    Returns
    -------
    pd.DataFrame
        DataFrame with condition statistics added
    """
    if verbose:
        logger.info(f"Computing statistics for {len(conditions)} conditions")

    df = df.copy()
    # Find condition columns for each condition
    for condition in conditions:
        # Match exact condition segment (including dotted condition names like
        # "v1.0") without prefix-substring leakage (pool1 vs pool10).
        suffix = f"condition_{condition}.frac"
        frac_cols = [
            c for c in df.columns
            if (c == suffix or c.endswith(f".{suffix}"))
            and (not source_prefix or c.startswith(f"{source_prefix}."))
        ]

        if not frac_cols:
            if verbose:
                logger.info(f"  No fraction columns found for {condition}")
            continue

        # Compute sum and mean of fractions across sources
        data = df[frac_cols]
        df[f"combined.{condition}.frac.sum"] = data.sum(axis=1, skipna=True)
        mean_vals = data.fillna(0).mean(axis=1)
        df[f"combined.{condition}.frac.mean"] = mean_vals

        # Standard deviation and CV (for 1 source, std is 0 rather than ddof=1 NaN)
        if len(frac_cols) == 1:
            std_vals = pd.Series(0.0, index=df.index)
        else:
            std_vals = data.fillna(0).std(axis=1)
        df[f"combined.{condition}.frac.std"] = std_vals
        mean_arr = mean_vals.to_numpy(dtype=float)
        std_arr = std_vals.to_numpy(dtype=float)
        cv = np.full(len(df), np.nan, dtype=float)
        np.divide(std_arr, mean_arr, out=cv, where=mean_arr > 0)
        df[f"combined.{condition}.frac.cv"] = cv

        # Consistency (1 / (1 + CV))
        df[f"combined.{condition}.frac.consistency"] = np.nan_to_num(1 / (1 + cv), nan=0.0)

        if verbose:
            n_nonzero = (df[f"combined.{condition}.frac.sum"] > 0).sum()
            logger.info(f"  {condition}: {n_nonzero:,} clonotypes with evidence")

    return df


def find_top_condition(
    df: pd.DataFrame,
    conditions: list[str],
    *,
    stat: str = "frac.mean",
    require_clear_winner: bool = True,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Find the top condition for each clonotype based on a statistic.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame with condition statistics
    conditions : list of str
        Condition names
    stat : str
        Statistic to use for ranking (default: "frac.mean")
    require_clear_winner : bool
        Only assign top condition if it's strictly higher than second place
    verbose : bool
        Print progress

    Returns
    -------
    pd.DataFrame
        DataFrame with top_condition column added
    """
    df = df.copy()
    stat_cols = [f"combined.{c}.{stat}" for c in conditions]
    stat_cols = [c for c in stat_cols if c in df.columns]

    if not stat_cols:
        if verbose:
            logger.warning(f"No columns found matching pattern 'combined.*.{stat}'")
        return df

    data = df[stat_cols].copy()

    def get_top(row):
        sorted_vals = row.dropna().sort_values(ascending=False)
        if len(sorted_vals) < 1 or sorted_vals.iloc[0] <= 0:
            return None
        if require_clear_winner and len(sorted_vals) >= 2:
            if sorted_vals.iloc[0] <= sorted_vals.iloc[1]:
                return None
        col_name = str(sorted_vals.index[0])
        return col_name.removeprefix("combined.").removesuffix(f".{stat}")

    df["top_condition"] = data.apply(get_top, axis=1)
    max_vals = data.max(axis=1)
    df["top_condition.value"] = max_vals.where(df["top_condition"].notna(), np.nan)

    if verbose:
        n_assigned = df["top_condition"].notna().sum()
        logger.info(f"  Top condition assigned to {n_assigned:,} clonotypes")
        if n_assigned > 0:
            top_counts = df["top_condition"].value_counts()
            for cond, count in top_counts.head(5).items():
                logger.info(f"    {cond}: {count:,}")

    return df


def get_unify_summary(df: pd.DataFrame) -> dict[str, Any]:
    """
    Get summary statistics for a unified clonotype table.

    Returns
    -------
    dict
        Summary statistics
    """
    summary = {
        "total_clonotypes": len(df),
        "paired_clonotypes": df.get("is_paired", pd.Series(False)).sum(),
    }

    # Source occurrence counts
    occurs_cols = [c for c in df.columns if c.startswith("occurs_in_")]
    for col in occurs_cols:
        source = col.replace("occurs_in_", "")
        summary[f"from_{source}"] = df[col].sum()

    # Combined counts
    if "combined.total_cells.count" in df.columns:
        summary["total_cells"] = df["combined.total_cells.count"].sum()

    # Phenotype counts
    for col in ["Confident_CD4", "Confident_CD8", "Likely_CD4", "Likely_CD8"]:
        if col in df.columns:
            summary[col] = df[col].sum()

    return summary
