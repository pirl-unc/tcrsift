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
Clonotype aggregation for TCRsift.

Groups cells by TCR CDR3 sequences to identify clonal populations.
"""

from __future__ import annotations

import json
import logging

import anndata as ad
import numpy as np
import pandas as pd
from tqdm.auto import tqdm

from ._dtypes import rehydrate_obs
from .validation import (
    TCRsiftValidationError,
    pick_representative_cell,
    safe_divide,
    validate_anndata,
    validate_numeric_param,
)

logger = logging.getLogger(__name__)


def aggregate_clonotypes(
    adata: ad.AnnData,
    group_by: str = "CDR3ab",
    min_umi: int = 2,
    handle_doublets: str = "flag",
    attribution=None,
    doublet_warn_rate: float = 0.1,
    verbose: bool = True,
    show_progress: bool = True,
) -> pd.DataFrame:
    """
    Aggregate cells into clonotypes based on CDR3 sequences.

    Parameters
    ----------
    adata : ad.AnnData
        AnnData with VDJ and phenotype information
    group_by : str
        How to group clones: "CDR3ab" (alpha+beta) or "CDR3b_only" (beta only)
    min_umi : int
        Minimum UMI count for a chain to be considered
    handle_doublets : str
        How to handle cells with multiple chains: "flag", "remove", "keep-primary"
    verbose : bool
        Print detailed progress information
    show_progress : bool
        Show progress bar

    Returns
    -------
    pd.DataFrame
        DataFrame with one row per unique clonotype
    """
    # Validate inputs
    adata = validate_anndata(adata, "input AnnData", min_cells=1)
    validate_numeric_param(min_umi, "min_umi", min_value=0)

    # Re-pin obs dtypes — h5ad round-trips can return string columns as
    # Categorical, bool as object, etc., which breaks downstream `.fillna`
    # and string concat. Idempotent.
    rehydrate_obs(adata)

    valid_group_by = ["CDR3ab", "CDR3b_only"]
    if group_by not in valid_group_by:
        raise TCRsiftValidationError(
            f"Invalid group_by: '{group_by}'",
            hint=f"Valid options are: {valid_group_by}",
        )

    valid_doublet_handling = ["flag", "remove", "keep-primary"]
    if handle_doublets not in valid_doublet_handling:
        raise TCRsiftValidationError(
            f"Invalid handle_doublets: '{handle_doublets}'",
            hint=f"Valid options are: {valid_doublet_handling}",
        )

    # Check for required columns
    if group_by == "CDR3ab":
        required = ["CDR3_alpha", "CDR3_beta"]
    else:
        required = ["CDR3_beta"]

    missing = [c for c in required if c not in adata.obs.columns]
    if missing:
        available = [c for c in adata.obs.columns if "CDR3" in c or "cdr3" in c.lower()]
        raise TCRsiftValidationError(
            f"Missing required CDR3 columns for {group_by} grouping: {missing}",
            hint=f"Available CDR3-related columns: {available}. "
            "Make sure VDJ data was loaded correctly.",
        )

    logger.info(f"Aggregating clonotypes by {group_by} from {len(adata):,} cells")

    assert isinstance(adata.obs, pd.DataFrame)
    df = adata.obs.copy()

    # Surface a high multi-chain ("doublet") rate unconditionally (#165) —
    # before any path branches, so it fires under both attribution and the
    # integer path. A high rate is a QC signal (ambient RNA / cell loading)
    # that affects clone calling and was previously hidden at default verbosity.
    _warn_high_multichain_rate(df, doublet_warn_rate)

    # Partial-information attribution (#176). Opt-in; when enabled it supersedes
    # handle_doublets (the doublet block below would otherwise drop the very
    # cells we want to redistribute). The OFF path falls through to the exact
    # integer code below, byte-identical to pre-#176 behavior.
    use_attribution = (
        attribution is not None
        and getattr(attribution, "enabled", False)
        and group_by == "CDR3ab"
    )
    if use_attribution:
        if handle_doublets == "remove" and verbose:
            logger.info(
                "  Attribution ON supersedes handle_doublets='remove' "
                "(doublet cells are redistributed, not dropped)."
            )
        return _aggregate_with_attribution(
            df, group_by, min_umi, attribution, verbose, show_progress
        )

    # Handle doublets
    if "multi_chain" in df.columns:
        n_doublets = df["multi_chain"].sum()
        if n_doublets > 0:
            if verbose:
                logger.info(
                    f"  Found {n_doublets:,} cells with multiple chains ({n_doublets / len(df) * 100:.1f}%)"
                )

            if handle_doublets == "remove":
                df = df[~df["multi_chain"]]
                if verbose:
                    logger.info(f"  Removed doublets, {len(df):,} cells remaining")
            elif handle_doublets == "flag":
                # Keep but flag
                df["is_doublet"] = df["multi_chain"]
                if verbose:
                    logger.info("  Flagging doublets (keeping all cells)")
            # keep-primary: use primary chain (already sorted by UMI)
            elif verbose:
                logger.info("  Using primary chain for doublets")

    # Apply UMI filter independently per available chain column
    if min_umi > 0:
        df["TRA_pass_umi"] = (
            df["TRA_1_umis"].fillna(0) >= min_umi
            if "TRA_1_umis" in df.columns
            else True
        )
        df["TRB_pass_umi"] = (
            df["TRB_1_umis"].fillna(0) >= min_umi
            if "TRB_1_umis" in df.columns
            else True
        )
    else:
        df["TRA_pass_umi"] = True
        df["TRB_pass_umi"] = True

    # Build clone identifier using clean_cdr3_series so stringified missing tokens
    # ("None", "nan", "<NA>", whitespace) never become bogus clonotypes (#429).
    from ._schema import clean_cdr3_series

    b_str = clean_cdr3_series(df, "CDR3_beta")
    if group_by == "CDR3ab":
        a_str = clean_cdr3_series(df, "CDR3_alpha")
        df["CDR3ab"] = a_str + "_" + b_str
        df["is_complete_clone"] = (
            (a_str != "")
            & (b_str != "")
            & df["TRA_pass_umi"]
            & df["TRB_pass_umi"]
        )
    elif group_by == "CDR3b_only":
        df["CDR3ab"] = b_str
        df["is_complete_clone"] = (b_str != "") & df["TRB_pass_umi"]
    else:
        raise ValueError(f"Invalid group_by: {group_by}. Use 'CDR3ab' or 'CDR3b_only'")

    # Filter to complete clones
    df_complete = df[df["is_complete_clone"]].copy()
    if verbose:
        complete_pct = (len(df_complete) / len(df) * 100) if len(df) > 0 else 0.0
        logger.info(
            f"  Found {len(df_complete):,} cells with complete TCR ({complete_pct:.1f}%)"
        )

    if len(df_complete) == 0:
        raise TCRsiftValidationError(
            "No complete clones found after filtering",
            hint=f"Check that cells have valid CDR3 sequences. "
            f"Grouping by: {group_by}, min_umi: {min_umi}. "
            f"Total cells: {len(df)}, cells with CDR3_beta: {df['CDR3_beta'].notna().sum() if 'CDR3_beta' in df.columns else 'N/A'}",
        )

    # Count unique clones for progress bar
    n_unique_clones = df_complete["CDR3ab"].nunique()
    if verbose:
        logger.info(f"  Aggregating {n_unique_clones:,} unique clone IDs...")

    # Aggregate by clone
    clonotypes = _aggregate_clone_data(df_complete, group_by, show_progress=show_progress)

    if verbose:
        logger.info(f"  Found {len(clonotypes):,} unique clonotypes")
        # Log clone size distribution
        if len(clonotypes) > 0:
            n_singletons = (clonotypes["cell_count"] == 1).sum()
            n_expanded = (clonotypes["cell_count"] > 1).sum()
            max_size = clonotypes["cell_count"].max()
            logger.info(
                f"    Singletons: {n_singletons:,}, Expanded clones: {n_expanded:,}, Max clone size: {max_size:,}"
            )

    return clonotypes


def _warn_high_multichain_rate(df: pd.DataFrame, threshold: float) -> None:
    """Emit a loud (warning-level, verbose-independent) QC alert when the
    multi-chain / doublet rate is high, overall and per sample (#165).

    No-op when there's no ``multi_chain`` column, no doublets, or ``threshold``
    is non-positive (disabled).
    """
    if threshold <= 0 or "multi_chain" not in df.columns or len(df) == 0:
        return
    from ._schema import truthy_flag_series

    mc = truthy_flag_series(df["multi_chain"])
    n_doublets = int(mc.sum())
    if n_doublets == 0:
        return
    rate = n_doublets / len(df)
    if rate < threshold:
        return
    logger.warning(
        f"High multi-chain rate: {rate * 100:.1f}% of cells "
        f"({n_doublets:,}/{len(df):,}) have >1 productive chain. "
        "This can indicate ambient RNA / cell-loading issues; "
        "handle_doublets='flag' keeps them (attribution redistributes them)."
    )
    if "sample" in df.columns:
        per_sample = (
            df.assign(_mc=mc).groupby("sample", observed=True)["_mc"].mean()
        )
        for sample, r in per_sample[per_sample >= threshold].sort_values(
            ascending=False
        ).items():
            logger.warning(f"    sample {sample}: {r * 100:.1f}% multi-chain")


def _pick_chain_representative(df: pd.DataFrame, tr: str, target_cdr3):
    """Return ``(column_prefix, rep_row)`` for a chain's V/J/C + VDJ source (#184, #428).

    Evaluates BOTH slots ``1`` and ``2`` where ``{tr}_{slot}_cdr3`` equals the
    clone's canonical CDR3 (``target_cdr3``) and selects the best candidate by
    ``(completeness_tier, umi_count)`` (full ``vdj_aa`` > ``partial_vdj_aa`` >
    neither, then highest UMI), breaking ties in favor of slot 1.
    """
    def _best_row_with_tier(sub: pd.DataFrame, prefix: str):
        vdj_col = f"{prefix}_vdj_aa"
        tier = 0
        if vdj_col in sub.columns:
            has_vdj = sub[vdj_col].notna() & (sub[vdj_col].astype(str) != "")
            if has_vdj.any():
                sub = sub[has_vdj]
                tier = 2
        if tier == 0:
            p_col = f"{prefix}_partial_vdj_aa"
            if p_col in sub.columns:
                has_partial = sub[p_col].notna() & (sub[p_col].astype(str) != "")
                if has_partial.any():
                    sub = sub[has_partial]
                    tier = 1
        rep = pick_representative_cell(sub, umi_cols=(f"{prefix}_umis",))
        umi_raw = rep.get(f"{prefix}_umis") if rep is not None else None
        try:
            umi_val = float(umi_raw) if umi_raw is not None and pd.notna(umi_raw) else -1.0
        except (TypeError, ValueError):
            umi_val = -1.0
        return tier, umi_val, rep

    has_target = target_cdr3 is not None and not (
        isinstance(target_cdr3, float) and pd.isna(target_cdr3)
    )
    if has_target:
        best_choice = None  # ((tier, umi_val), prefix, rep)
        for slot in ("1", "2"):
            prefix = f"{tr}_{slot}"
            cdr3col = f"{prefix}_cdr3"
            if cdr3col in df.columns:
                match = df[df[cdr3col] == target_cdr3]
                if len(match):
                    tier, umi_val, rep = _best_row_with_tier(match, prefix)
                    if best_choice is None or (tier, umi_val) > best_choice[0]:
                        best_choice = ((tier, umi_val), prefix, rep)
        if best_choice is not None:
            return best_choice[1], best_choice[2]
    prefix = f"{tr}_1"
    _, _, rep = _best_row_with_tier(df, prefix)
    return prefix, rep


def _aggregate_with_attribution(
    df: pd.DataFrame,
    group_by: str,
    min_umi: int,
    attribution,
    verbose: bool,
    show_progress: bool,
) -> pd.DataFrame:
    """Attribution-ON aggregation (#176): weighted, fractional clone counts.

    Distributes each cell's weight across complete clones via
    :func:`attribution.attribute_cells`, expands to one (cell, clone) row per
    attribution, applies the dual-alpha merge by keying on the canonical clone
    ID, and aggregates weighted. Outputs stay keyed on complete paired clones.
    """
    from .attribution import attribute_cells

    long_table, merge_map, merge_stats = attribute_cells(
        df, attribution, group_by, min_umi, include_cell_idx=True
    )
    if len(long_table) == 0:
        raise TCRsiftValidationError(
            "No complete clones found after attribution",
            hint="Check that cells have valid paired CDR3 sequences and that "
            "min_umi isn't excluding every chain.",
        )
    if verbose:
        n_clones = long_table["CDR3ab"].nunique()
        n_merged = len(set(merge_map.values()))
        logger.info(
            f"  Attribution ON: {len(long_table):,} (cell, clone) weights across "
            f"{n_clones:,} clones; {n_merged:,} merged dual-alpha clone(s); "
            f"total weight {long_table['weight'].sum():.1f}"
        )

    # Expand: attribution targets + per-cell metadata (drop the cell's own
    # primary-pair identity columns; the target CDR3ab supplies them instead).
    # Join positionally via cell_idx so identical 10x barcodes across samples
    # never produce a Cartesian fan-out.
    drop_cols = {
        "CDR3ab",
        "CDR3_alpha",
        "CDR3_beta",
        "sample",
        "weight",
        "kind",
        "cell_idx",
        "cell_barcode",
    }
    meta = df[[c for c in df.columns if c not in drop_cols]].reset_index(drop=True)
    exp = long_table.merge(
        meta, left_on="cell_idx", right_index=True, how="left"
    ).drop(columns=["cell_idx"])
    parts = exp["CDR3ab"].str.split("_", n=1, expand=True)
    exp["CDR3_alpha"] = parts[0]
    exp["CDR3_beta"] = parts[1] if parts.shape[1] > 1 else ""
    exp = exp.set_index("cell_barcode")

    sample_weight_totals = exp.groupby("sample", observed=True)["weight"].sum()

    clonotypes = _aggregate_clone_data(
        exp,
        group_by,
        show_progress=show_progress,
        weighted=True,
        sample_weight_totals=sample_weight_totals,
    )

    # Record the constituent alpha partners of each merged dual-alpha clone,
    # plus the dominance audit (#198 visibility): for each chosen dual-alpha
    # clone, what fraction of the beta's paired cells carry BOTH alphas
    # (dual_alpha_cofraction), how many distinct alphas the beta pairs with
    # (dual_alpha_beta_partners), and the dual-cell count. None for non-merged
    # clones, so a quick `dual_alpha_cofraction >= 0.5` check audits the picks.
    if merge_map or merge_stats:
        partners: dict[str, set] = {}
        for orig, canon in merge_map.items():
            partners.setdefault(canon, set()).add(orig.split("_", 1)[0])
        clonotypes["merged_alpha_partners"] = clonotypes["CDR3ab"].map(
            lambda k: ";".join(
                sorted(
                    merge_stats.get(k, {}).get("merged_alpha_partners")
                    or partners.get(k, set())
                )
            )
            or None
        )
        for col in ("dual_alpha_cofraction", "dual_alpha_beta_partners",
                    "dual_alpha_n_dual_cells"):
            clonotypes[col] = clonotypes["CDR3ab"].map(
                lambda k, _c=col: merge_stats.get(k, {}).get(_c)
            )

    if verbose:
        logger.info(f"  Found {len(clonotypes):,} unique clonotypes (weighted)")
    return clonotypes


def _aggregate_clone_data(
    df: pd.DataFrame,
    group_by: str,
    show_progress: bool = True,
    weighted: bool = False,
    sample_weight_totals: pd.Series | None = None,
) -> pd.DataFrame:
    """Aggregate cell-level data to clone-level.

    When ``weighted`` (attribution ON, #176), ``df`` carries a fractional
    ``weight`` column and counts/frequencies become weighted sums; the
    denominator for per-sample frequency is ``sample_weight_totals`` (total
    attributed weight per sample). When ``weighted`` is False this is the exact
    integer path — byte-identical to pre-#176 output.
    """

    clone_data = []

    # Precompute per-sample totals once outside the per-clone loop (O(n_cells)
    # instead of O(n_clones * n_cells)).
    sample_totals_map: dict = {}
    single_pool_total: float = 0.0
    if "sample" in df.columns:
        if weighted:
            if sample_weight_totals is not None:
                sample_totals_map = sample_weight_totals.to_dict()
            else:
                sample_totals_map = df.groupby("sample", observed=True)["weight"].sum().to_dict()
        elif "is_complete_clone" in df.columns:
            sample_totals_map = (
                df.groupby("sample", observed=True)["is_complete_clone"].sum().to_dict()
            )
        else:
            sample_totals_map = df.groupby("sample", observed=True).size().to_dict()
    else:
        if weighted:
            single_pool_total = float(df["weight"].sum())
        elif "is_complete_clone" in df.columns:
            single_pool_total = float(df["is_complete_clone"].sum())
        else:
            single_pool_total = float(len(df))

    # Per-(sample, method) or per-method total cell counts (denominator for
    # max_frequency_per_method). Grouping by (sample, enrichment_method) when
    # sample is present keeps within-sample denominators consistent with
    # build_clone_method_long instead of diluting frequencies across donors.
    sample_method_totals: pd.Series | None = None
    method_cell_totals: pd.Series | None = None
    if "enrichment_method" in df.columns:
        if "sample" in df.columns:
            if weighted:
                sample_method_totals = (
                    df.dropna(subset=["enrichment_method"])
                    .groupby(["sample", "enrichment_method"], observed=True)["weight"]
                    .sum()
                )
            else:
                sample_method_totals = (
                    df.dropna(subset=["enrichment_method"])
                    .groupby(["sample", "enrichment_method"], observed=True)
                    .size()
                )
        elif weighted:
            method_cell_totals = df.groupby(
                "enrichment_method", observed=True
            )["weight"].sum()
        else:
            method_cell_totals = df["enrichment_method"].value_counts()

    # Create iterator with optional progress bar
    grouped = df.groupby("CDR3ab", observed=True)
    if show_progress:
        grouped = tqdm(
            grouped,
            desc="Aggregating clones",
            unit="clone",
            total=df["CDR3ab"].nunique(),
        )

    for cdr3ab, clone_df in grouped:
        if cdr3ab == "_" or cdr3ab == "":
            continue

        record = {
            "CDR3ab": cdr3ab,
            "cell_count": (
                float(clone_df["weight"].sum()) if weighted else len(clone_df)
            ),
            "cell_barcodes": ";".join(clone_df.index.astype(str).unique().tolist()),
        }

        # CDR3 sequences
        if group_by == "CDR3ab":
            # Split on first underscore only to handle edge cases
            parts = str(cdr3ab).split("_", 1)
            record["CDR3_alpha"] = parts[0] if len(parts) > 0 else ""
            record["CDR3_beta"] = parts[1] if len(parts) > 1 else ""
        else:
            # For CDR3b_only grouping, pull the α-chain identity from
            # the cell with the strongest α-UMI evidence (#94). Using
            # per-column ``most_common`` here would risk decoupling
            # CDR3_alpha from V/J/AA/NT picked elsewhere if a future
            # change ever reads more α columns at this site.
            record["CDR3_beta"] = cdr3ab
            if "CDR3_alpha" in clone_df.columns:
                from ._schema import MISSING_SCALAR_TOKENS, clean_cdr3_series

                a_clean = clean_cdr3_series(clone_df, "CDR3_alpha")
                alpha_pool = clone_df[a_clean != ""]
                if "TRA_1_vdj_aa" in alpha_pool.columns:
                    vdj_s = alpha_pool["TRA_1_vdj_aa"].astype("string").fillna("").str.strip()
                    has_full = ~vdj_s.str.lower().isin(MISSING_SCALAR_TOKENS)
                    if has_full.any():
                        alpha_pool = alpha_pool[has_full]
                rep_alpha = (
                    pick_representative_cell(alpha_pool, umi_cols=("TRA_1_umis",))
                    if len(alpha_pool) > 0
                    else None
                )
                record["CDR3_alpha"] = (
                    str(rep_alpha.get("CDR3_alpha", "")).strip()
                    if rep_alpha is not None else ""
                )
            else:
                record["CDR3_alpha"] = ""

        # Sample and condition information
        if "sample" in clone_df.columns:
            record["samples"] = ";".join(clone_df["sample"].dropna().astype(str).unique())
            record["n_samples"] = clone_df["sample"].nunique()
        else:
            record["samples"] = ""
            record["n_samples"] = 1
        record["n_conditions"] = record["n_samples"]

        # Donor / enrichment-method aggregations (#8). Only populated when
        # the corresponding sample-sheet fields were supplied.
        has_donor = "patient_id" in clone_df.columns
        has_method = "enrichment_method" in clone_df.columns

        if has_donor:
            donors = sorted(clone_df["patient_id"].dropna().astype(str).unique())
            record["donors"] = ";".join(donors)
            record["n_donors"] = len(donors)

        if has_method:
            methods = sorted(
                clone_df["enrichment_method"].dropna().astype(str).unique()
            )
            record["methods"] = ";".join(methods)
            record["n_methods"] = len(methods)

        if has_donor and has_method:
            # methods_per_donor is the dict-shape view from #8/#9:
            # {donor: sorted list of distinct methods seen for this clone in
            # that donor}. Stored as a JSON string for clean h5ad/CSV
            # serialization. max_methods_per_donor is the derived scalar
            # used by the planned --min-methods-per-donor filter.
            methods_per_donor: dict[str, list[str]] = {}
            grouped_dm = clone_df.dropna(subset=["patient_id", "enrichment_method"])
            for donor, group in grouped_dm.groupby("patient_id", observed=True):
                donor_methods = sorted(
                    group["enrichment_method"].astype(str).unique()
                )
                if donor_methods:
                    methods_per_donor[str(donor)] = donor_methods
            record["methods_per_donor"] = json.dumps(
                methods_per_donor, sort_keys=True
            )
            record["max_methods_per_donor"] = max(
                (len(m) for m in methods_per_donor.values()), default=0
            )

        # Per-method cell counts and frequencies (#15 chunk 3).
        # max_cells_per_method backs --min-cells-per-method;
        # max_frequency_per_method backs --min-frequency-per-method.
        if has_method:
            if weighted:
                method_cell_counts = clone_df.groupby(
                    "enrichment_method", observed=True
                )["weight"].sum()
                method_cell_counts = method_cell_counts[method_cell_counts > 0]
                record["max_cells_per_method"] = (
                    float(method_cell_counts.max()) if len(method_cell_counts) else 0.0
                )
            else:
                method_cell_counts = clone_df["enrichment_method"].value_counts()
                record["max_cells_per_method"] = (
                    int(method_cell_counts.max()) if len(method_cell_counts) else 0
                )
            if sample_method_totals is not None and "sample" in clone_df.columns:
                sub_m = clone_df.dropna(subset=["enrichment_method"])
                if len(sub_m):
                    sm_counts = (
                        sub_m.groupby(["sample", "enrichment_method"], observed=True)["weight"].sum()
                        if weighted
                        else sub_m.groupby(["sample", "enrichment_method"], observed=True).size()
                    )
                    denoms = sample_method_totals.reindex(sm_counts.index)
                    freqs = sm_counts / denoms.where(denoms > 0, np.nan)
                    record["max_frequency_per_method"] = (
                        float(freqs.max()) if freqs.notna().any() else 0.0
                    )
                else:
                    record["max_frequency_per_method"] = 0.0
            elif method_cell_totals is not None and len(method_cell_counts):
                freqs = method_cell_counts / method_cell_totals.reindex(
                    method_cell_counts.index
                )
                record["max_frequency_per_method"] = float(freqs.max())
            else:
                record["max_frequency_per_method"] = 0.0

        # Timepoint / APC / tissue axis aggregations (#9 chunk 2). Each block
        # only fires when the corresponding sample-sheet field was supplied
        # — same conditional-emission convention as the donor/method block
        # above so designs that don't use these axes don't get NaN columns.
        has_timepoint = "timepoint" in clone_df.columns
        has_apc = "apc_type" in clone_df.columns
        has_tissue = "tissue" in clone_df.columns

        if has_timepoint:
            timepoints = sorted(
                clone_df["timepoint"].dropna().astype(str).unique()
            )
            record["timepoints"] = ";".join(timepoints)
            record["n_timepoints"] = len(timepoints)

        if has_apc:
            apcs = sorted(clone_df["apc_type"].dropna().astype(str).unique())
            record["apcs"] = ";".join(apcs)
            record["n_apcs"] = len(apcs)

        if has_tissue:
            tissues = sorted(clone_df["tissue"].dropna().astype(str).unique())
            record["tissues"] = ";".join(tissues)
            record["n_tissues"] = len(tissues)

        # Nested timepoint-per-donor aggregation (mirrors methods_per_donor).
        # Backs the planned --min-timepoints-per-donor filter knob.
        if has_donor and has_timepoint:
            timepoints_per_donor: dict[str, list[str]] = {}
            grouped_td = clone_df.dropna(subset=["patient_id", "timepoint"])
            for donor, group in grouped_td.groupby("patient_id", observed=True):
                donor_tps = sorted(group["timepoint"].astype(str).unique())
                if donor_tps:
                    timepoints_per_donor[str(donor)] = donor_tps
            record["timepoints_per_donor"] = json.dumps(
                timepoints_per_donor, sort_keys=True
            )
            record["max_timepoints_per_donor"] = max(
                (len(t) for t in timepoints_per_donor.values()), default=0
            )

        # Nested apc-per-donor aggregation. Backs --min-apcs-per-donor.
        if has_donor and has_apc:
            apcs_per_donor: dict[str, list[str]] = {}
            grouped_ad = clone_df.dropna(subset=["patient_id", "apc_type"])
            for donor, group in grouped_ad.groupby("patient_id", observed=True):
                donor_apcs = sorted(group["apc_type"].astype(str).unique())
                if donor_apcs:
                    apcs_per_donor[str(donor)] = donor_apcs
            record["apcs_per_donor"] = json.dumps(
                apcs_per_donor, sort_keys=True
            )
            record["max_apcs_per_donor"] = max(
                (len(a) for a in apcs_per_donor.values()), default=0
            )

        # Antigen information if available
        if "antigen_description" in clone_df.columns or "antigen_name" in clone_df.columns:
            antigen_desc = (
                clone_df["antigen_description"]
                if "antigen_description" in clone_df.columns
                else pd.Series(index=clone_df.index, dtype=object)
            )
            antigen_name = (
                clone_df["antigen_name"]
                if "antigen_name" in clone_df.columns
                else pd.Series(index=clone_df.index, dtype=object)
            )
            antigens_series = antigen_desc.where(
                antigen_desc.notna() & (antigen_desc != ""), antigen_name
            )
            antigens = antigens_series.dropna().unique()
            record["antigens"] = ";".join(str(a) for a in antigens)
            record["n_antigens"] = len(antigens)
            if record["n_antigens"] > 0:
                record["n_conditions"] = record["n_antigens"]

        # Source information
        if "source" in clone_df.columns:
            record["sources"] = ";".join(
                clone_df["source"].dropna().astype(str).unique()
            )

        # T cell type consensus
        if "Tcell_type" in clone_df.columns:
            if weighted:
                type_counts = (
                    clone_df.groupby("Tcell_type", observed=True)["weight"]
                    .sum()
                    .sort_values(ascending=False)
                )
                type_counts = type_counts[type_counts > 0]
                denom = float(clone_df["weight"].sum())
            else:
                type_counts = clone_df["Tcell_type"].value_counts()
                denom = len(clone_df)
            if len(type_counts) > 0:
                record["Tcell_type_consensus"] = type_counts.index[0]
                record["Tcell_type_purity"] = safe_divide(
                    type_counts.iloc[0], denom, default=0.0
                )
            else:
                record["Tcell_type_consensus"] = "Unknown"
                record["Tcell_type_purity"] = 0.0

            # CD4/CD8 counts (weighted when attribution is on).
            def _count(col):
                if col not in clone_df.columns:
                    return 0
                if weighted:
                    return float((clone_df[col].astype(float) * clone_df["weight"]).sum())
                return clone_df[col].sum()

            record["n_CD8"] = _count("is_CD8")
            record["n_CD4"] = _count("is_CD4")

        # Gene calls + VDJ AA/NT (#94). All coupled per-chain columns must come
        # from a SINGLE representative cell (independent per-column modes break
        # ties differently per column, so AA and NT can end up from different
        # cells → translate(NT) != AA).
        #
        # The representative must also carry the clone's OWN CDR3 for that chain
        # (#184): the cell+slot whose ``{chain}_cdr3 == CDR3_{chain}`` — the
        # primary slot for a normal clone, or the *secondary* slot for a merged
        # dual-alpha clone whose canonical alpha is a cell's TRA_2. Otherwise the
        # assembled VDJ can hold the wrong alpha (a2's instead of the canonical
        # a1) and the construct's CDR3 wouldn't match the reported clone.
        for chain, tr in [("alpha", "TRA"), ("beta", "TRB")]:
            prefix, rep = _pick_chain_representative(
                clone_df, tr, record.get(f"CDR3_{chain}")
            )
            genes_to_copy = ["v_gene", "j_gene", "c_gene"] + (
                ["d_gene"] if chain == "beta" else []
            )
            for gene in genes_to_copy:
                col = f"{prefix}_{gene}"
                if col in clone_df.columns:
                    record[f"{chain}_{gene}"] = (
                        rep.get(col) if rep is not None else None
                    )
            vdj_col = f"{prefix}_vdj_aa"
            if vdj_col in clone_df.columns:
                record[f"VDJ_{chain}_aa"] = (
                    rep.get(vdj_col) if rep is not None else None
                )
            vdj_nt_col = f"{prefix}_vdj_nt"
            if vdj_nt_col in clone_df.columns:
                record[f"VDJ_{chain}_nt"] = (
                    rep.get(vdj_nt_col) if rep is not None else None
                )
            p_vdj_col = f"{prefix}_partial_vdj_aa"
            if p_vdj_col in clone_df.columns:
                record[f"partial_VDJ_{chain}_aa"] = (
                    rep.get(p_vdj_col) if rep is not None else None
                )
            p_vdj_nt_col = f"{prefix}_partial_vdj_nt"
            if p_vdj_nt_col in clone_df.columns:
                record[f"partial_VDJ_{chain}_nt"] = (
                    rep.get(p_vdj_nt_col) if rep is not None else None
                )

        # Quality metrics (prefer the slot matching this clone's canonical CDR3
        # per cell so merged dual-alpha clones in slot 2 report their own UMIs/reads, #428)
        for chain, tr in [("alpha", "TRA"), ("beta", "TRB")]:
            target_cdr3 = record.get(f"CDR3_{chain}")
            c1, c2 = f"{tr}_1_cdr3", f"{tr}_2_cdr3"
            use_slot2_mask = None
            if target_cdr3 and c1 in clone_df.columns and c2 in clone_df.columns:
                use_slot2_mask = (clone_df[c1] != target_cdr3) & (clone_df[c2] == target_cdr3)
            for metric in ["umis", "reads"]:
                col1 = f"{tr}_1_{metric}"
                col2 = f"{tr}_2_{metric}"
                if col1 in clone_df.columns:
                    vals = pd.to_numeric(clone_df[col1], errors="coerce").astype(float)
                    if use_slot2_mask is not None and col2 in clone_df.columns and use_slot2_mask.any():
                        vals2 = pd.to_numeric(clone_df[col2], errors="coerce").astype(float)
                        vals = vals.where(~use_slot2_mask, vals2)
                    record[f"{chain}_{metric}_mean"] = vals.mean()
                    record[f"{chain}_{metric}_sum"] = vals.sum()

        # Contig IDs (matching the clone's own CDR3 slot when slot CDR3 columns exist)
        for chain, tr in [("alpha", "TRA"), ("beta", "TRB")]:
            target_cdr3 = record.get(f"CDR3_{chain}")
            has_slot_cdr3 = any(f"{tr}_{s}_cdr3" in clone_df.columns for s in ("1", "2"))
            collected: list[str] = []
            if has_slot_cdr3 and target_cdr3:
                for slot in ("1", "2"):
                    c_col = f"{tr}_{slot}_contig_id"
                    s_col = f"{tr}_{slot}_cdr3"
                    if c_col in clone_df.columns and s_col in clone_df.columns:
                        matched_contigs = clone_df.loc[
                            clone_df[s_col] == target_cdr3, c_col
                        ].dropna().astype(str).tolist()
                        collected.extend(matched_contigs)
            if not collected and f"{tr}_1_contig_id" in clone_df.columns:
                collected = clone_df[f"{tr}_1_contig_id"].dropna().astype(str).tolist()
            if collected or f"{tr}_1_contig_id" in clone_df.columns:
                record[f"{chain}_contig_ids"] = ";".join(dict.fromkeys(collected))

        # Doublet information
        if "is_doublet" in clone_df.columns:
            record["n_doublet_cells"] = clone_df["is_doublet"].sum()

        # Calculate clone frequency within each sample.
        sample_freqs = []
        if "sample" in clone_df.columns:
            if weighted:
                clone_sample_w = clone_df.groupby("sample", observed=True)["weight"].sum()
                for sample, w in clone_sample_w.items():
                    sample_total = sample_totals_map.get(sample, 0.0)
                    sample_freqs.append(safe_divide(w, sample_total, default=0.0))
            else:
                clone_sample_counts = clone_df["sample"].value_counts()
                for sample, sample_count in clone_sample_counts.items():
                    sample_total = sample_totals_map.get(sample, 0)
                    sample_freqs.append(safe_divide(sample_count, sample_total, default=0.0))
        else:
            sample_freqs.append(
                safe_divide(record["cell_count"], single_pool_total, default=0.0)
            )
        record["max_frequency"] = max(sample_freqs) if sample_freqs else 0
        record["mean_frequency"] = np.mean(sample_freqs) if sample_freqs else 0

        clone_data.append(record)

    return pd.DataFrame(clone_data)


def calculate_clone_frequencies(
    clonotypes: pd.DataFrame,
    adata: ad.AnnData,
    *,
    group_by: str | None = None,
    min_umi: int = 2,
) -> pd.DataFrame:
    """
    Calculate detailed frequency information for each clone.

    Parameters
    ----------
    clonotypes : pd.DataFrame
        Clonotype DataFrame from aggregate_clonotypes
    adata : ad.AnnData
        Original AnnData with cell-level data
    group_by : str | None
        ``"CDR3ab"`` or ``"CDR3b_only"``. When ``None`` (default), inferred
        from ``clonotypes["CDR3ab"]`` (``"CDR3b_only"`` if no entry contains ``"_"``).
    min_umi : int
        Minimum UMI threshold applied when ``TRA_1_umis``/``TRB_1_umis`` exist (default: 2).

    Returns
    -------
    pd.DataFrame
        Clonotypes with additional frequency columns
    """
    from ._schema import clean_cdr3_series, valid_clone_mask

    rehydrate_obs(adata)
    assert isinstance(adata.obs, pd.DataFrame)
    df = adata.obs.copy()

    if group_by is None:
        if (
            len(clonotypes) > 0
            and "CDR3ab" in clonotypes.columns
            and not clonotypes["CDR3ab"].dropna().astype(str).str.contains("_", regex=False).any()
        ):
            eff_group_by = "CDR3b_only"
        else:
            eff_group_by = "CDR3ab"
    else:
        eff_group_by = group_by

    tra_pass = (
        df["TRA_1_umis"].fillna(0).astype(float) >= min_umi
        if "TRA_1_umis" in df.columns
        else pd.Series(True, index=df.index)
    )
    trb_pass = (
        df["TRB_1_umis"].fillna(0).astype(float) >= min_umi
        if "TRB_1_umis" in df.columns
        else pd.Series(True, index=df.index)
    )

    if eff_group_by == "CDR3b_only":
        if "CDR3_beta" in df.columns:
            b_clean = clean_cdr3_series(df, "CDR3_beta")
            df["_freq_clone_key"] = b_clean
            df["is_complete_clone"] = (b_clean != "") & trb_pass
        elif "CDR3ab" in df.columns:
            key_clean = clean_cdr3_series(df, "CDR3ab")
            df["_freq_clone_key"] = key_clean
            df["is_complete_clone"] = (key_clean != "") & trb_pass
        else:
            df["_freq_clone_key"] = ""
            df["is_complete_clone"] = False
    else:
        if "CDR3_alpha" in df.columns and "CDR3_beta" in df.columns:
            a_clean = clean_cdr3_series(df, "CDR3_alpha")
            b_clean = clean_cdr3_series(df, "CDR3_beta")
            df["_freq_clone_key"] = a_clean + "_" + b_clean
            df["is_complete_clone"] = (a_clean != "") & (b_clean != "") & tra_pass & trb_pass
        elif "CDR3ab" in df.columns:
            df["_freq_clone_key"] = df["CDR3ab"].astype("string").fillna("").astype(object)
            df["is_complete_clone"] = (
                valid_clone_mask(df["CDR3ab"], clone_col="CDR3ab") & tra_pass & trb_pass
            )
        else:
            df["_freq_clone_key"] = ""
            df["is_complete_clone"] = False

    # Calculate total complete TCRs per sample
    if "sample" not in df.columns:
        df["sample"] = "sample"
    sample_totals = df.groupby(
        "sample", observed=True,
    )["is_complete_clone"].sum().to_dict()
    df_complete = df[df["is_complete_clone"].astype(bool)]

    # Compute per-clone (or per-(donor, clone) when both frames carry donor IDs)
    # without duplicate join keys or stale *_new columns on re-annotation.
    clonotypes = clonotypes.drop(
        columns=[c for c in ("sample_frequencies", "n_conditions_present") if c in clonotypes.columns]
    )
    donor_col_clono = next((c for c in ("donor", "patient_id") if c in clonotypes.columns), None)
    donor_col_obs = next((c for c in ("donor", "patient_id") if c in df.columns), None)

    if donor_col_clono is not None and donor_col_obs is not None:
        obs_d = df_complete[donor_col_obs].astype("string").fillna("").str.strip()
        clono_d = clonotypes[donor_col_clono].astype("string").fillna("").str.strip()
        clono_k = clonotypes["CDR3ab"]
        unique_pairs = (
            pd.DataFrame({"_d": clono_d, "_k": clono_k})
            .drop_duplicates()
            .itertuples(index=False, name=None)
        )
        sample_freqs_map: dict[tuple[str, object], dict[str, float]] = {}
        n_cond_map: dict[tuple[str, object], int] = {}
        for d_val, cdr3ab in unique_pairs:
            if pd.isna(cdr3ab):
                continue
            clone_cells = df_complete[(obs_d == d_val) & (df_complete["_freq_clone_key"] == cdr3ab)]
            sample_freqs: dict[str, float] = {}
            for sample in clone_cells["sample"].unique():
                sample_count = (clone_cells["sample"] == sample).sum()
                sample_total = sample_totals.get(sample, 0)
                sample_freqs[sample] = safe_divide(sample_count, sample_total, default=0.0)
            sample_freqs_map[(d_val, cdr3ab)] = sample_freqs
            n_cond_map[(d_val, cdr3ab)] = len(sample_freqs)
        pair_keys = list(zip(clono_d.to_numpy(), clono_k.to_numpy()))
        clonotypes["sample_frequencies"] = pd.Series(
            [sample_freqs_map.get(k, {}) for k in pair_keys],
            index=clonotypes.index,
            dtype=object,
        )
        clonotypes["n_conditions_present"] = [n_cond_map.get(k, 0) for k in pair_keys]
    else:
        freq_data = []
        seen_keys: set[object] = set()
        for cdr3ab in clonotypes["CDR3ab"]:
            if pd.isna(cdr3ab) or cdr3ab in seen_keys:
                continue
            seen_keys.add(cdr3ab)
            clone_cells = df_complete[df_complete["_freq_clone_key"] == cdr3ab]

            sample_freqs = {}
            for sample in clone_cells["sample"].unique():
                sample_count = (clone_cells["sample"] == sample).sum()
                sample_total = sample_totals.get(sample, 0)
                sample_freqs[sample] = safe_divide(sample_count, sample_total, default=0.0)

            freq_data.append(
                {
                    "CDR3ab": cdr3ab,
                    "sample_frequencies": sample_freqs,
                    "max_frequency": max(sample_freqs.values()) if sample_freqs else 0,
                    "n_conditions_present": len(sample_freqs),
                }
            )

        freq_df = (
            pd.DataFrame(freq_data)
            if freq_data
            else pd.DataFrame(
                columns=["CDR3ab", "sample_frequencies", "max_frequency", "n_conditions_present"]
            )
        )

        # Merge back (many_to_one prevents Cartesian explosion on multi-donor CDR3ab rows)
        clonotypes = clonotypes.merge(
            freq_df[["CDR3ab", "sample_frequencies", "n_conditions_present"]],
            on="CDR3ab",
            how="left",
            validate="many_to_one",
        )

    return clonotypes


def build_clone_sample_long(adata: ad.AnnData, attribution=None, *, min_umi: int = 2) -> pd.DataFrame:
    """Build a long-format (clone, sample) DataFrame from adata.obs.

    One row per (CDR3ab, sample) pair where the clone has at least one
    cell in that sample. Includes ``donor`` and ``method`` columns when
    ``patient_id`` and ``enrichment_method`` are populated; same for
    ``timepoint`` and ``apc_type``. UMI sums (``n_alpha_umis`` /
    ``n_beta_umis``) are emitted when the per-chain UMI columns are
    present.

    Both the per-clone cell count (numerator) and the frequency
    denominator are restricted to complete-clone cells (both CDR3s
    present and both chains >=min_umi UMI, default 2), mirroring the convention used by
    ``max_frequency`` in ``aggregate_clonotypes`` so the two are directly
    comparable. Consequently per-sample frequencies sum to 1.0 and
    single-chain clones do not appear in the table (#175).

    Implements #20 chunk 1 — surfaces the per-(clone, sample) view that
    users were previously reconstructing by parsing the semicolon-
    delimited ``samples`` string on ``clonotypes.csv``.
    """
    validate_numeric_param(min_umi, "min_umi", min_value=0)
    rehydrate_obs(adata)
    assert isinstance(adata.obs, pd.DataFrame)
    obs = adata.obs.copy()

    if "sample" not in obs.columns:
        raise TCRsiftValidationError(
            "adata.obs missing 'sample' column",
            hint="Run load_samples first.",
        )

    # Build CDR3ab if not already present (aggregate_clonotypes works on a
    # copy and doesn't write CDR3ab back to adata.obs).
    from ._schema import clean_cdr3_series, valid_clone_mask

    if "CDR3ab" not in obs.columns:
        if "CDR3_alpha" in obs.columns and "CDR3_beta" in obs.columns:
            a_clean = clean_cdr3_series(obs, "CDR3_alpha")
            b_clean = clean_cdr3_series(obs, "CDR3_beta")
            obs["CDR3ab"] = a_clean + "_" + b_clean
        elif "CDR3_beta" in obs.columns:
            obs["CDR3ab"] = clean_cdr3_series(obs, "CDR3_beta")
        else:
            raise TCRsiftValidationError(
                "adata.obs missing CDR3 columns; cannot build long table",
                hint="Make sure VDJ data was loaded.",
            )

    # Filter to rows with a real CDR3ab using centralized schema cleaning (#80, #429).
    valid_mask = valid_clone_mask(obs["CDR3ab"], clone_col="CDR3ab")
    valid = obs[valid_mask].copy()

    # Frequency denominator: re-derive ``is_complete_clone`` with the
    # same UMI-gated rule ``aggregate_clonotypes`` uses (#80). The
    # column already present on ``adata.obs`` from an earlier pipeline
    # step often lacks the UMI gate, which made the denominator
    # diverge from ``clonotypes.csv:max_frequency``. Doing it locally
    # here keeps the two paths in lockstep.
    def _has(col):
        return col in valid.columns

    tra_pass_umi = (
        valid["TRA_1_umis"].fillna(0).astype(float) >= min_umi
        if _has("TRA_1_umis") else pd.Series(True, index=valid.index)
    )
    trb_pass_umi = (
        valid["TRB_1_umis"].fillna(0).astype(float) >= min_umi
        if _has("TRB_1_umis") else pd.Series(True, index=valid.index)
    )
    if _has("CDR3_alpha") and _has("CDR3_beta"):
        a_valid = clean_cdr3_series(valid, "CDR3_alpha") != ""
        b_valid = clean_cdr3_series(valid, "CDR3_beta") != ""
        is_complete = a_valid & b_valid & tra_pass_umi & trb_pass_umi
    elif _has("CDR3_beta"):
        b_valid = clean_cdr3_series(valid, "CDR3_beta") != ""
        is_complete = b_valid & trb_pass_umi
    else:
        # No chain columns at all — fall back to the raw row count.
        is_complete = pd.Series(True, index=valid.index)
    valid["is_complete_clone"] = is_complete
    complete = valid[is_complete]

    attribution_on = attribution is not None and getattr(attribution, "enabled", False)
    if attribution_on:
        # Weighted numerator AND denominator from partial-information
        # attribution (#176): fractional cell weights distributed across
        # complete clones. Per-sample weighted frequencies still sum to 1.0.
        from .attribution import attribute_cells

        long_table, _, _ = attribute_cells(
            obs, attribution, "CDR3ab", min_umi=min_umi, include_cell_idx=True
        )
        if len(long_table) == 0:
            out = pd.DataFrame(columns=["CDR3ab", "sample", "cells", "frequency"])
        else:
            sample_totals = long_table.groupby("sample", observed=True)["weight"].sum()
            out = (
                long_table.groupby(["CDR3ab", "sample"], observed=True)["weight"]
                .sum()
                .rename("cells")
                .to_frame()
            )
            umi_cols = [
                c
                for c in (
                    "TRA_1_umis",
                    "TRA_2_umis",
                    "TRA_1_cdr3",
                    "TRA_2_cdr3",
                    "TRB_1_umis",
                    "TRB_2_umis",
                    "TRB_1_cdr3",
                    "TRB_2_cdr3",
                )
                if c in obs.columns
            ]
            if any(c in obs.columns for c in ("TRA_1_umis", "TRB_1_umis")):
                umi_meta = obs[umi_cols].reset_index(drop=True)
                umi_src = long_table.merge(
                    umi_meta, left_on="cell_idx", right_index=True, how="left"
                )
                parts = umi_src["CDR3ab"].astype(str).str.partition("_")
                target_map = {"TRA": parts[0], "TRB": parts[2]}
                for tr, dst in (("TRA", "n_alpha_umis"), ("TRB", "n_beta_umis")):
                    src1 = f"{tr}_1_umis"
                    src2 = f"{tr}_2_umis"
                    c1, c2 = f"{tr}_1_cdr3", f"{tr}_2_cdr3"
                    if src1 in umi_src.columns:
                        raw_u = umi_src[src1]
                        if (
                            src2 in umi_src.columns
                            and c1 in umi_src.columns
                            and c2 in umi_src.columns
                        ):
                            use2 = (umi_src[c1] != target_map[tr]) & (umi_src[c2] == target_map[tr])
                            raw_u = raw_u.where(~use2, umi_src[src2])
                        umi_src[dst] = raw_u.fillna(0).astype(float) * umi_src["weight"]
                        out[dst] = umi_src.groupby(
                            ["CDR3ab", "sample"], observed=True
                        )[dst].sum()
            out = out.reset_index()
            out["frequency"] = out.apply(
                lambda r: safe_divide(r["cells"], sample_totals.get(r["sample"], 0), default=0.0),
                axis=1,
            )
    else:
        sample_totals = complete.groupby("sample", observed=True).size()

        # Cell counts and UMI sums per (clone, sample). The numerator must use
        # the SAME complete-cell rule as ``sample_totals`` (the denominator).
        # Grouping over ``valid`` instead admitted single-chain clones and
        # both-chain cells failing the UMI>=2 gate — cells the denominator
        # drops — so per-sample frequencies summed to >1 and un-synthesizable
        # single-chain "clones" leaked into the table (#175). Restricting to
        # ``complete`` restores the invariant (per-sample freqs sum to 1.0).
        #
        # Keep the (CDR3ab, sample) MultiIndex while assigning the UMI sums so
        # pandas aligns them by key rather than by position, then flatten.
        grouped = complete.groupby(["CDR3ab", "sample"], observed=True)
        out = grouped.size().rename("cells").to_frame()

        if "TRA_1_umis" in complete.columns:
            out["n_alpha_umis"] = grouped["TRA_1_umis"].sum().fillna(0).astype(int)
        if "TRB_1_umis" in complete.columns:
            out["n_beta_umis"] = grouped["TRB_1_umis"].sum().fillna(0).astype(int)

        out = out.reset_index()

        out["frequency"] = out.apply(
            lambda r: safe_divide(r["cells"], sample_totals.get(r["sample"], 0), default=0.0),
            axis=1,
        )

    # Propagate per-sample axis metadata (one value per sample) from full obs
    # so attribution-only samples (0 rows in `valid`) keep donor/method/etc. (#437).
    axis_to_short = {
        "patient_id": "donor",
        "enrichment_method": "method",
        "timepoint": "timepoint",
        "apc_type": "apc",
    }
    sample_meta_cols = [c for c in axis_to_short if c in obs.columns]
    if sample_meta_cols:
        sample_meta = obs.groupby("sample", observed=True)[sample_meta_cols].first()
        for col in sample_meta_cols:
            out[axis_to_short[col]] = out["sample"].map(sample_meta[col])

    # Column order matches the issue spec, with optional axes inserted.
    leading = ["CDR3ab", "sample"]
    for col in ("donor", "method", "timepoint", "apc"):
        if col in out.columns:
            leading.append(col)
    leading.extend(["cells", "frequency"])
    for col in ("n_alpha_umis", "n_beta_umis"):
        if col in out.columns:
            leading.append(col)
    extra = [c for c in out.columns if c not in leading]
    out = out[leading + extra]

    return out.sort_values(["CDR3ab", "sample"]).reset_index(drop=True)


def build_clone_method_long(
    long_df: pd.DataFrame,
    *,
    method_col: str = "method",
    clone_col: str = "CDR3ab",
    cells_col: str = "cells",
    freq_col: str = "frequency",
    sample_col: str = "sample",
) -> pd.DataFrame:
    """Per-(clone, method) cell-count + frequency table (#81).

    Aggregates ``long_df`` (one row per (clone, sample)) into one row
    per (clone, method) using the same denominator the clone_sample
    table uses. This is the authoritative input for per-method picks,
    selection-route heatmaps, per-method tier-eligibility queries.

    Columns emitted:

    - ``CDR3ab``, ``method``
    - ``cells_in_method`` — sum of cells across samples within the method
    - ``max_freq_in_method`` — max per-sample frequency observed in the method
    - ``n_samples_in_method`` — count of samples in which the clone appears

    Downstream code was rolling this aggregation by hand in multiple
    places, drifting on ``cells=max`` vs ``cells=sum``. This function
    is the single source of truth (see #81).
    """
    if long_df.empty:
        return pd.DataFrame(
            columns=[
                clone_col, method_col, "cells_in_method",
                "max_freq_in_method", "n_samples_in_method",
            ]
        )
    if method_col not in long_df.columns:
        raise ValueError(
            f"build_clone_method_long: missing {method_col!r} column "
            "(populate enrichment_method on the sample sheet)"
        )

    agg = (
        long_df.groupby([clone_col, method_col], observed=True)
        .agg(
            cells_in_method=(cells_col, "sum"),
            max_freq_in_method=(freq_col, "max"),
            n_samples_in_method=(sample_col, "nunique"),
        )
        .reset_index()
    )
    return agg.sort_values([clone_col, method_col]).reset_index(drop=True)


def compute_sample_overlap_matrices(
    long_df: pd.DataFrame,
    *,
    clone_col: str = "CDR3ab",
    sample_col: str = "sample",
    cells_col: str = "cells",
    restrict_clones: set | None = None,
) -> dict[str, pd.DataFrame]:
    """Sample × sample overlap matrices (#82).

    Returns a dict with two square DataFrames indexed by sample:

    - ``"jaccard"`` — clone-set Jaccard. |A ∩ B| / |A ∪ B| over the
      sets of clones observed in each sample.
    - ``"cell_weighted_jaccard"`` — cell-weighted Jaccard.
      Σ min(cells_A[c], cells_B[c]) / Σ max(cells_A[c], cells_B[c])
      over clones in A ∪ B. Captures abundance similarity, not just
      presence/absence.

    Parameters
    ----------
    long_df : pd.DataFrame
        Output of :func:`build_clone_sample_long`.
    clone_col, sample_col, cells_col : str
        Column names.
    restrict_clones : set | None
        When set, restrict the matrices to clones in this set. Useful
        for "selected clones only" / "tier1 only" variants.

    Returns
    -------
    dict[str, pd.DataFrame]
        ``{"jaccard": …, "cell_weighted_jaccard": …}``. Diagonal is
        always 1.0.
    """
    valid_all = long_df.dropna(subset=[sample_col, clone_col])
    sub = valid_all
    if restrict_clones is not None:
        sub = sub[sub[clone_col].isin(restrict_clones)]

    samples = sorted(valid_all[sample_col].astype(str).unique())
    if not samples or sub.empty:
        empty = pd.DataFrame(0.0, index=samples, columns=samples)
        for s in samples:
            empty.loc[s, s] = 1.0
        return {"jaccard": empty, "cell_weighted_jaccard": empty.copy()}

    # Cast sample_col to str so integer sample/donor IDs align with `samples`.
    sub = sub.assign(**{sample_col: sub[sample_col].astype(str)})

    # Pivot to (sample × clone) matrix of cell counts.
    pivot = (
        sub.pivot_table(
            index=sample_col, columns=clone_col,
            values=cells_col, aggfunc="sum", fill_value=0,
        )
        .reindex(samples, fill_value=0)
    )
    sets = {s: set(pivot.columns[pivot.loc[s] > 0]) for s in samples}

    jaccard = pd.DataFrame(0.0, index=samples, columns=samples)
    cw_jaccard = pd.DataFrame(0.0, index=samples, columns=samples)
    for a in samples:
        a_vec = pivot.loc[a].astype(float).to_numpy()
        for b in samples:
            if a == b:
                jaccard.loc[a, b] = 1.0
                cw_jaccard.loc[a, b] = 1.0
                continue
            inter = sets[a] & sets[b]
            union = sets[a] | sets[b]
            jaccard.loc[a, b] = (
                len(inter) / len(union) if union else 0.0
            )
            b_vec = pivot.loc[b].astype(float).to_numpy()
            min_sum = float(np.minimum(a_vec, b_vec).sum())
            max_sum = float(np.maximum(a_vec, b_vec).sum())
            cw_jaccard.loc[a, b] = min_sum / max_sum if max_sum > 0 else 0.0

    return {"jaccard": jaccard, "cell_weighted_jaccard": cw_jaccard}


def build_per_method_rankings(
    filtered: pd.DataFrame,
    long_df: pd.DataFrame,
    top_n: int = 100,
) -> dict[tuple[str, str], pd.DataFrame]:
    """Build per-(donor, method) ranked clone tables.

    For each populated ``(donor, method)`` pair in ``long_df``, returns up
    to ``top_n`` clones (those that survived filtering) ranked by their
    max within-(donor, method) frequency descending. Each row is annotated
    with the clone's tier (when ``filter_mode='fdr'``) and a derived
    ``sharing`` label ("private" / "public" based on ``n_donors``) so
    output CSVs are self-describing regardless of which filter mode
    produced ``filtered``.

    Returns ``{}`` when the long table doesn't carry a ``method`` axis —
    designs that don't supply ``enrichment_method`` get no per-method
    output. Implements #20 chunk 2.
    """
    # The long table uses the short-name 'donor' / 'method' columns from
    # build_clone_sample_long, not the upstream patient_id /
    # enrichment_method.
    if "method" not in long_df.columns:
        return {}
    if "donor" not in long_df.columns:
        # Method axis present but no donor info — fold a synthetic "all"
        # donor key so file naming stays uniform and downstream consumers
        # don't need a special case.
        long_df = long_df.copy()
        long_df["donor"] = "all"

    if filtered is None or len(filtered) == 0:
        return {}

    # Aggregate to one row per (donor, method, CDR3ab): max freq across
    # any sample replicates within that (donor, method) bucket; sum cells.
    grouped = (
        long_df.groupby(["donor", "method", "CDR3ab"], as_index=False, observed=True)
        .agg(cells=("cells", "sum"), frequency=("frequency", "max"))
    )

    # Pull useful annotation columns from `filtered`.
    annot_cols = ["CDR3ab"]
    for col in ("tier", "max_frequency", "cell_count", "n_donors", "n_methods"):
        if col in filtered.columns:
            annot_cols.append(col)
    annot = filtered[annot_cols].drop_duplicates("CDR3ab").copy()

    # Derive a private/public sharing label when n_donors is on the
    # filtered table; mode-agnostic.
    if "n_donors" in annot.columns:
        annot["sharing"] = (
            annot["n_donors"].fillna(1).astype(int).apply(
                lambda n: "public" if n >= 2 else "private"
            )
        )

    grouped = grouped.merge(annot, on="CDR3ab", how="inner")

    rankings: dict[tuple[str, str], pd.DataFrame] = {}
    for (donor, method), group in grouped.groupby(["donor", "method"], observed=True):
        ranked = (
            group.sort_values("frequency", ascending=False)
            .head(top_n)
            .reset_index(drop=True)
        )
        # Drop donor/method from the row schema since they're encoded in
        # the file name.
        ranked = ranked.drop(columns=["donor", "method"])
        rankings[(str(donor), str(method))] = ranked

    return rankings


def build_method_overlap_matrices(
    filtered: pd.DataFrame,
    long_df: pd.DataFrame,
    similarity: str = "jaccard",
) -> dict[str, pd.DataFrame]:
    """Per-donor method × method overlap matrices over filter-passing clones.

    For each donor that has at least two distinct methods in ``long_df``,
    builds a symmetric (n_methods × n_methods) DataFrame whose off-diagonal
    cells are pairwise overlap of selected-clone sets and whose diagonal is
    the per-method count.

    ``similarity`` ∈ {``"jaccard"``, ``"dice"``, ``"count"``}:
      - ``jaccard``: ``|A ∩ B| / |A ∪ B|`` — defaults to 0 when both empty.
        Diagonal = 1.0.
      - ``dice``:    ``2|A ∩ B| / (|A| + |B|)`` — defaults to 0 when both
        empty. Diagonal = 1.0.
      - ``count``:   raw intersection counts. Diagonal = per-method clone
        count for clarity.

    Returns ``{}`` when ``long_df`` lacks the method axis or ``filtered``
    is empty. Implements #27 chunk 3.
    """
    if similarity not in ("jaccard", "dice", "count"):
        raise TCRsiftValidationError(
            f"Invalid similarity: {similarity!r}",
            hint="Valid options: 'jaccard', 'dice', 'count'.",
        )

    if "method" not in long_df.columns:
        return {}
    if filtered is None or len(filtered) == 0:
        return {}

    # Restrict long_df to filter-passing clones.
    selected = long_df[long_df["CDR3ab"].isin(set(filtered["CDR3ab"]))]
    if "donor" not in selected.columns:
        # Fold under a synthetic 'all' donor so output naming stays uniform.
        selected = selected.assign(donor="all")

    matrices: dict[str, pd.DataFrame] = {}
    for donor, donor_df in selected.groupby("donor", observed=True):
        method_to_clones: dict[str, set[str]] = {
            str(m): set(g["CDR3ab"].unique())
            for m, g in donor_df.groupby("method", observed=True)
        }
        methods = sorted(method_to_clones)
        n = len(methods)
        if n == 0:
            continue

        dtype = int if similarity == "count" else float
        mat = pd.DataFrame(
            np.zeros((n, n), dtype=dtype), index=methods, columns=methods
        )
        for i, mi in enumerate(methods):
            ci = method_to_clones[mi]
            for j, mj in enumerate(methods):
                cj = method_to_clones[mj]
                if i == j:
                    mat.iat[i, j] = len(ci) if similarity == "count" else 1.0
                    continue
                inter = len(ci & cj)
                if similarity == "count":
                    mat.iat[i, j] = inter
                elif similarity == "jaccard":
                    union = len(ci | cj)
                    mat.iat[i, j] = inter / union if union else 0.0
                else:  # dice
                    denom = len(ci) + len(cj)
                    mat.iat[i, j] = (2 * inter) / denom if denom else 0.0
        matrices[str(donor)] = mat
    return matrices


def build_selection_sets(
    long_df: pd.DataFrame,
    *,
    set_col: str = "method",
    clone_col: str = "CDR3ab",
    clones: set[str] | None = None,
) -> dict[str, set[str]]:
    """Map each value of ``set_col`` to its set of clones (#208).

    The building block for N-way overlap (UpSet) over selected-clone sets keyed
    by e.g. method, condition, or donor. When ``clones`` is given, restricts to
    that clone universe first (e.g. the filter-passing / selected clones).
    Returns ``{}`` when ``set_col`` is absent. Empty sets are dropped.
    """
    if long_df is None or len(long_df) == 0 or set_col not in long_df.columns:
        return {}
    df = long_df
    if clones is not None:
        df = df[df[clone_col].isin(set(clones))]
    out: dict[str, set[str]] = {}
    for key, grp in df.groupby(set_col, observed=True):
        members = set(grp[clone_col].dropna().astype(str).unique())
        if members:
            out[str(key)] = members
    return out


def set_overlap_table(sets: dict[str, set[str]]) -> pd.DataFrame:
    """Tidy intersection-pattern table for N-way overlap (#208).

    Given ``{set_name: {clones}}``, returns one row per *observed* membership
    pattern — the exact UpSet decomposition where every clone is counted once,
    under the unique combination of sets it belongs to. Columns: ``sets``
    (``+``-joined sorted set names), ``degree`` (number of sets in the pattern),
    and ``n_clones``. Sorted by descending ``n_clones``. Empty when no sets.
    """
    from .format import order_conditions

    cols = ["sets", "degree", "n_clones"]
    if not sets:
        return pd.DataFrame(columns=cols)
    names = order_conditions(sets)
    # Map each clone -> the tuple of sets it appears in.
    membership: dict[str, list[str]] = {}
    for name in names:
        for clone in sets[name]:
            membership.setdefault(clone, []).append(name)
    counts: dict[tuple[str, ...], int] = {}
    for mem in membership.values():
        # Consistent within-pattern order (baseline markers last), not raw
        # alphabetical, so e.g. CTY⁻ always reads last in a combination.
        key = tuple(order_conditions(mem))
        counts[key] = counts.get(key, 0) + 1
    rows = [
        {"sets": "+".join(key), "degree": len(key), "n_clones": n}
        for key, n in counts.items()
    ]
    return (
        pd.DataFrame(rows, columns=cols)
        # Final ``sets`` key makes equal-(n_clones, degree) rows deterministic:
        # ``counts`` iteration order depends on set iteration, so without it the
        # CSV row order churns across runs with no semantic change (#230).
        .sort_values(["n_clones", "degree", "sets"], ascending=[False, True, True])
        .reset_index(drop=True)
    )


def build_method_recovery_table(
    filtered: pd.DataFrame,
    long_df: pd.DataFrame,
    tier: str = "tier1",
) -> pd.DataFrame:
    """Per-(donor, method) recovery of ``tier``-level filtered clones.

    Returns a long DataFrame ``[donor, method, recovered, total, fraction]``
    where ``total`` is the number of clones in ``filtered`` carrying
    ``tier`` for that donor (or all of ``filtered`` when ``tier=='*'``),
    and ``recovered`` is how many of those clones appear in ``long_df`` for
    that ``(donor, method)`` bucket.

    Implements #27 chunk 4 — backs the method-recovery report panel.
    """
    if "method" not in long_df.columns or filtered is None or len(filtered) == 0:
        return pd.DataFrame(
            columns=["donor", "method", "recovered", "total", "fraction"]
        )
    if "donor" not in long_df.columns:
        long_df = long_df.assign(donor="all")

    if tier == "*":
        target = filtered
    elif "tier" in filtered.columns:
        target = filtered[filtered["tier"] == tier]
    else:
        # No tier annotation; fall back to the full filtered set (so the
        # panel still works under non-FDR filter modes).
        target = filtered

    if len(target) == 0:
        return pd.DataFrame(
            columns=["donor", "method", "recovered", "total", "fraction"]
        )

    target_clones = set(target["CDR3ab"])

    # Restrict long_df to those clones; group by (donor, method).
    selected = long_df[long_df["CDR3ab"].isin(target_clones)]
    rows = []
    for donor in sorted(long_df["donor"].dropna().astype(str).unique()):
        # Total per donor: target clones that appear at all in this donor.
        # If a donor has zero target clones, total is 0 and fraction is 0 —
        # don't fall back to the cohort-wide target count, which would
        # produce misleading "0/N" denominators that imply the donor was
        # supposed to recover a target it never had access to.
        donor_rows = long_df[long_df["donor"].astype(str) == donor]
        donor_clones_total = set(donor_rows["CDR3ab"])
        donor_target = target_clones & donor_clones_total
        donor_total = len(donor_target)
        for method in sorted(
            donor_rows["method"].dropna().astype(str).unique()
        ):
            sub = selected[
                (selected["donor"].astype(str) == donor)
                & (selected["method"].astype(str) == method)
            ]
            recovered = sub["CDR3ab"].nunique()
            rows.append(
                {
                    "donor": donor,
                    "method": method,
                    "recovered": int(recovered),
                    "total": int(donor_total),
                    "fraction": (
                        recovered / donor_total if donor_total else 0.0
                    ),
                }
            )
    return pd.DataFrame(
        rows, columns=["donor", "method", "recovered", "total", "fraction"]
    )


def get_clonotype_summary(clonotypes: pd.DataFrame) -> dict:
    """
    Get summary statistics for clonotypes.

    Returns
    -------
    dict
        Summary statistics
    """
    # cell_count is float under attribution (#176); round for the singleton /
    # expanded split while keeping positive fractional clones (<= 0.5) in
    # n_singletons instead of banker's-rounding them to 0 (#437).
    counts = pd.to_numeric(clonotypes["cell_count"], errors="coerce").fillna(0.0)
    rounded = counts.round()
    return {
        "n_clonotypes": len(clonotypes),
        "n_cells": clonotypes["cell_count"].sum(),
        "median_clone_size": clonotypes["cell_count"].median(),
        "max_clone_size": clonotypes["cell_count"].max(),
        "n_singletons": ((counts > 0) & (rounded <= 1)).sum(),
        "n_expanded": (rounded > 1).sum(),
        "n_multi_sample": (clonotypes["n_samples"] > 1).sum()
        if "n_samples" in clonotypes.columns
        else 0,
    }


def export_clonotypes_airr(clonotypes: pd.DataFrame, output_path: str):
    """
    Export clonotypes in AIRR format.

    Parameters
    ----------
    clonotypes : pd.DataFrame
        Clonotype DataFrame
    output_path : str
        Output file path (.tsv)
    """
    # Map to AIRR standard columns
    airr_mapping = {
        "CDR3ab": "clone_id",
        "CDR3_alpha": "junction_aa_tra",
        "CDR3_beta": "junction_aa_trb",
        "alpha_v_gene": "v_call_tra",
        "alpha_j_gene": "j_call_tra",
        "beta_v_gene": "v_call_trb",
        "beta_d_gene": "d_call_trb",
        "beta_j_gene": "j_call_trb",
        "cell_count": "clone_count",
    }

    airr_df = pd.DataFrame(index=clonotypes.index)
    for src_col, dst_col in airr_mapping.items():
        if src_col in clonotypes.columns:
            airr_df[dst_col] = clonotypes[src_col]

    # Ensure core AIRR schema columns exist even when exporting an empty table.
    for req_col in ("clone_id", "junction_aa_tra", "junction_aa_trb"):
        if req_col not in airr_df.columns:
            airr_df[req_col] = pd.Series(dtype=object)

    # Normalize MGI TitleCase V/D/J calls (e.g. Trav14-1*01 -> TRAV14-1*01) to IMGT uppercase.
    for call_col in ("v_call_tra", "j_call_tra", "v_call_trb", "d_call_trb", "j_call_trb"):
        if call_col in airr_df.columns:
            airr_df[call_col] = airr_df[call_col].map(
                lambda v: v.strip().upper() if isinstance(v, str) and v.strip() else v
            )

    # AIRR clone_count is an integer; round the (possibly fractional under
    # attribution, #176) weighted cell_count at export only, clamping positive
    # weights to >= 1 so 0.5-weight clones aren't exported as 0 (#437).
    if "clone_count" in airr_df.columns:
        vals = pd.to_numeric(airr_df["clone_count"], errors="coerce").fillna(0.0)
        airr_df["clone_count"] = np.where(
            vals > 0, np.maximum(1, np.floor(vals + 0.5)), 0
        ).astype(int)

    # Add required AIRR fields with defaults
    if "sequence_id" not in airr_df.columns:
        airr_df["sequence_id"] = [f"clone_{i}" for i in range(len(airr_df))]
    if "productive" not in airr_df.columns:
        airr_df["productive"] = ["T"] * len(airr_df)

    airr_df = airr_df.reset_index(drop=True)
    airr_df.to_csv(output_path, sep="\t", index=False)
    logger.info(f"Exported {len(airr_df)} clonotypes to AIRR format: {output_path}")
