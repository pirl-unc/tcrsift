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

"""Prioritize clonotypes from paired 10x VDJ + GEX samples.

This workflow produces an auditable shortlist for experimental validation. It combines:

- observed expansion (cells and within-sample frequency),
- context-appropriate expression signatures with round-robin selection,
- exact public-database annotation,
- sequence-background publicness and alpha-chain promiscuity flags.

It writes every scored clone before writing the filtered shortlist, so no
exclusion is hidden.
"""

from __future__ import annotations

import argparse
import json
import logging
import re
from pathlib import Path

import numpy as np
import pandas as pd

from ._schema import paired_cdr3ab_key, truthy_flag_series
from .prioritize import (
    BACKFILL_CONTEXT_SIGNATURES,
    PRIORITY_CONTEXT_SIGNATURES,
    QC_DEFAULTS,
    SIGNATURE_LINEAGE,
    PrioritizeConfig,
    filter_cells,
    gene_filter_mask,
    parse_expression_limits,
    resolve_signatures,
    select_round_robin,
    signature_pass_mask,
)

logger = logging.getLogger(__name__)

MART1_PATTERN = re.compile(
    r"MART[- ]?1|MELAN[- ]?A|MLANA|E(?:AA|LA)GIGILTV|AAGIGILTV",
    flags=re.IGNORECASE,
)


def _score_within_samples(adata, name: str) -> np.ndarray:
    """Score one signature separately within each sample and compatible lineage."""
    from .signature_methods import NEOANTIGEN_SIGNATURES, score_by_name

    sp = getattr(adata, "uns", {}).get("species", "human")
    is_broad_published = (
        name in NEOANTIGEN_SIGNATURES
        and len(NEOANTIGEN_SIGNATURES[name].all_genes) >= 15
    )
    missing_policy = (
        "warn"
        if (name in NEOANTIGEN_SIGNATURES and (sp == "mouse" or is_broad_published))
        else "error"
    )
    scores = np.full(adata.n_obs, np.nan, dtype=float)
    group_frame = pd.DataFrame(
        {
            "donor": _analysis_units(adata).to_numpy(),
            "sample": adata.obs["sample"].to_numpy(),
            "lineage": adata.obs["lineage"].to_numpy(),
        }
    )
    for key, positions in group_frame.groupby(
        ["donor", "sample", "lineage"], observed=True
    ).indices.items():
        lineage = key[2] if isinstance(key, tuple) else key
        if SIGNATURE_LINEAGE.get(name, lineage) != lineage:
            continue
        sample_adata = adata[positions].copy()
        values = score_by_name(
            sample_adata,
            name,
            log1p=False,  # the caller has already made log1p(CP10K)
            on_missing=missing_policy,
            species=sp,
        )
        scores[positions] = values.to_numpy(dtype=float)
    return scores


def _analysis_units(adata) -> pd.Series:
    """Return a complete per-cell patient key, or one cohort-wide unit."""
    if "patient_id" not in adata.obs:
        return pd.Series("cohort", index=adata.obs_names, dtype="string")
    units = adata.obs["patient_id"].astype("string").str.strip()
    missing = units.isna() | units.eq("")
    if missing.any():
        missing_samples = sorted(adata.obs.loc[missing, "sample"].dropna().astype(str).unique())
        raise ValueError(
            "patient_id must be populated for every sample when the column is "
            f"used; missing for {missing_samples}"
        )
    return units


def _aggregate_within_patients(
    adata,
    aggregate_clonotypes,
    build_clone_sample_long,
    min_umi=2,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Aggregate shared samples together without merging clones across patients."""
    units = _analysis_units(adata)
    clonotype_tables = []
    clone_sample_tables = []
    for patient in pd.unique(units):
        patient_adata = adata[units.eq(patient).to_numpy()].copy()
        patient_clones = aggregate_clonotypes(patient_adata, min_umi=min_umi)
        patient_clones.insert(0, "donor", patient)
        clonotype_tables.append(patient_clones)

        lineages = patient_adata.obs.get("lineage", pd.Series("both", index=patient_adata.obs_names))
        for lineage in pd.unique(lineages):
            subset = patient_adata[lineages.eq(lineage).to_numpy()].copy()
            patient_long = build_clone_sample_long(subset, min_umi=min_umi)
            patient_long["donor"] = patient
            patient_long["lineage"] = lineage
            clone_sample_tables.append(patient_long)

    return (
        pd.concat(clonotype_tables, ignore_index=True),
        pd.concat(clone_sample_tables, ignore_index=True),
    )


def _ensure_clone_key(adata) -> None:
    if "CDR3ab" in adata.obs:
        return
    required = {"CDR3_alpha", "CDR3_beta"}
    if not required.issubset(adata.obs):
        raise ValueError("Loaded cells have no CDR3ab or paired CDR3_alpha/CDR3_beta columns")
    keys, valid = paired_cdr3ab_key(adata.obs, "CDR3_alpha", "CDR3_beta")
    adata.obs["CDR3ab"] = keys.where(valid, other=pd.NA)


def _known_mart1_mask(df: pd.DataFrame) -> pd.Series:
    annotation_cols = [
        col
        for col in (
            "db_epitope",
            "db_protein",
            "db_protein_canonical",
            "db_species",
            "db_category_detail",
        )
        if col in df
    ]
    if not annotation_cols:
        return pd.Series(False, index=df.index)
    text = df[annotation_cols].fillna("").astype(str).agg(" ".join, axis=1)
    return text.str.contains(MART1_PATTERN, na=False)


def _trav12_2_mask(df: pd.DataFrame) -> pd.Series:
    if "alpha_v_gene" not in df:
        return pd.Series(False, index=df.index)
    gene = df["alpha_v_gene"].fillna("").astype(str).str.upper().str.split("*", n=1).str[0]
    return gene.eq("TRAV12-2")


def _join_flags(df: pd.DataFrame, columns: list[tuple[str, str]]) -> pd.Series:
    values = [
        ";".join(label for col, label in columns if bool(row[col]))
        for row in df.to_dict(orient="records")
    ]
    return pd.Series(values, index=df.index, dtype="string")


def _attach_external_scores(
    scored_adata,
    external_scores_path: Path | None,
    external_score_cols: list[str] | None,
    existing_names: list[str],
) -> list[str]:
    """Attach external per-cell or per-clone numeric score columns onto ``scored_adata.obs``.

    Supports reading a CSV/TSV file keyed by ``(sample, barcode)``, ``barcode`` / ``obs_name``,
    ``(donor, CDR3ab)``, ``CDR3ab``, or ``CDR3_beta``, or consuming numeric columns already
    present on ``scored_adata.obs`` via ``external_score_cols``. Each attached score is stored
    under ``signature_<name>`` so it flows through TCRsift's empirical-null calibration,
    PRISM chain-exclusivity deflation, Treg filtering, and Tier-1 round-robin budgeting.
    """
    req_cols = [str(c).strip() for c in (external_score_cols or []) if str(c).strip()]
    if external_scores_path is None and not req_cols:
        return []

    added: list[str] = []
    existing_lower = {n.lower() for n in existing_names}

    if external_scores_path is not None:
        sep = "\t" if str(external_scores_path).lower().endswith((".tsv", ".tsv.gz")) else ","
        ext_df = pd.read_csv(external_scores_path, sep=sep)
        key_candidates = (
            ("sample", "barcode"),
            ("barcode",),
            ("obs_name",),
            ("donor", "CDR3ab"),
            ("CDR3ab",),
            ("CDR3_beta",),
        )
        key_cols: tuple[str, ...] | None = None
        for cand in key_candidates:
            if all(k in ext_df.columns for k in cand):
                key_cols = cand
                break
        if key_cols is None:
            raise ValueError(
                f"External scores file {external_scores_path} must contain one of the join keys: "
                "(sample, barcode), barcode, obs_name, (donor, CDR3ab), CDR3ab, or CDR3_beta"
            )
        if req_cols:
            missing = [c for c in req_cols if c not in ext_df.columns]
            if missing:
                raise ValueError(
                    f"Requested --external-score-cols {missing} not found in {external_scores_path}"
                )
            score_cols = req_cols
        else:
            key_set = set(key_candidates[0]) | {k for c in key_candidates for k in c}
            score_cols = [
                c
                for c in ext_df.columns
                if c not in key_set and pd.api.types.is_numeric_dtype(ext_df[c])
            ]
            if not score_cols:
                raise ValueError(
                    f"No numeric score columns found in {external_scores_path}; "
                    "specify --external-score-cols explicitly"
                )

        # Build clean cell-key frame from scored_adata.obs
        from ._schema import MISSING_CLONE_TOKENS, MISSING_SCALAR_TOKENS

        def _clean_join_series(
            s: pd.Series, *, is_cdr3: bool = False
        ) -> pd.Series:
            out_s = s.astype("string").str.strip()
            tokens = MISSING_CLONE_TOKENS if is_cdr3 else MISSING_SCALAR_TOKENS
            bad = out_s.isna() | out_s.str.lower().isin(tokens)
            if is_cdr3:
                out_s = out_s.str.upper()
            return out_s.mask(bad, pd.NA)

        obs_keys = pd.DataFrame(index=scored_adata.obs_names)
        obs_keys["obs_name"] = _clean_join_series(pd.Series(scored_adata.obs_names, index=scored_adata.obs_names))
        obs_keys["barcode"] = _clean_join_series(
            scored_adata.obs["barcode"]
            if "barcode" in scored_adata.obs.columns
            else pd.Series(scored_adata.obs_names, index=scored_adata.obs_names)
        )
        if "sample" in scored_adata.obs.columns:
            obs_keys["sample"] = _clean_join_series(scored_adata.obs["sample"])
        obs_keys["donor"] = _clean_join_series(_analysis_units(scored_adata))
        if "CDR3ab" in scored_adata.obs.columns:
            cdr3ab_raw = scored_adata.obs["CDR3ab"].astype("string").str.strip()
            parts = cdr3ab_raw.str.split("_", n=1, expand=True)
            if parts.shape[1] == 2:
                a_norm = _clean_join_series(parts[0], is_cdr3=True)
                b_norm = _clean_join_series(parts[1], is_cdr3=True)
                obs_keys["CDR3ab"] = (a_norm + "_" + b_norm).where(a_norm.notna() & b_norm.notna(), pd.NA)
                derived_beta = b_norm
            else:
                obs_keys["CDR3ab"] = _clean_join_series(cdr3ab_raw, is_cdr3=True)
                derived_beta = pd.Series(pd.NA, index=scored_adata.obs_names, dtype="string")
        else:
            derived_beta = pd.Series(pd.NA, index=scored_adata.obs_names, dtype="string")

        if "CDR3_beta" in scored_adata.obs.columns:
            obs_keys["CDR3_beta"] = _clean_join_series(scored_adata.obs["CDR3_beta"], is_cdr3=True)
        elif "CDR3ab" in obs_keys.columns:
            obs_keys["CDR3_beta"] = derived_beta

        missing_obs_keys = [k for k in key_cols if k not in obs_keys.columns]
        if missing_obs_keys:
            raise ValueError(
                f"Cannot join external scores on {key_cols}: missing {missing_obs_keys} on adata.obs"
            )

        if key_cols == ("barcode",) and "sample" in obs_keys.columns:
            if obs_keys["sample"].nunique(dropna=True) > 1 and obs_keys["barcode"].dropna().duplicated().any():
                logger.warning(
                    "External scores file %s joins on bare 'barcode' across multiple samples "
                    "with duplicate 10x barcodes; include a 'sample' column in the external file "
                    "to avoid cross-sample barcode collisions",
                    external_scores_path,
                )

        ext_sub = ext_df[[*key_cols, *score_cols]].copy()
        for k in key_cols:
            if k == "CDR3ab":
                raw_k = ext_sub[k].astype("string").str.strip()
                k_parts = raw_k.str.split("_", n=1, expand=True)
                if k_parts.shape[1] == 2:
                    a_k = _clean_join_series(k_parts[0], is_cdr3=True)
                    b_k = _clean_join_series(k_parts[1], is_cdr3=True)
                    ext_sub[k] = (a_k + "_" + b_k).where(a_k.notna() & b_k.notna(), pd.NA)
                else:
                    ext_sub[k] = _clean_join_series(raw_k, is_cdr3=True)
            else:
                ext_sub[k] = _clean_join_series(ext_sub[k], is_cdr3=(k == "CDR3_beta"))
        ext_sub = ext_sub.dropna(subset=list(key_cols))
        for c in score_cols:
            ext_sub[c] = pd.to_numeric(ext_sub[c], errors="coerce")
        ext_sub = ext_sub.groupby(list(key_cols), as_index=False, observed=True)[score_cols].mean()

        # Left-join only on rows with complete non-missing keys so NA keys never match
        valid_obs_mask = obs_keys[list(key_cols)].notna().all(axis=1)
        merged_scores = pd.DataFrame(
            {c: np.full(len(obs_keys), np.nan, dtype=float) for c in score_cols},
            index=obs_keys.index,
        )
        if bool(valid_obs_mask.any()) and not ext_sub.empty:
            sub_merged = obs_keys.loc[valid_obs_mask, list(key_cols)].merge(
                ext_sub, on=list(key_cols), how="left"
            )
            for c in score_cols:
                merged_scores.loc[valid_obs_mask, c] = sub_merged[c].to_numpy(dtype=float)

        for c in score_cols:
            clean_name = c[len("signature_") :] if c.startswith("signature_") else c
            if clean_name.lower() in existing_lower:
                clean_name = f"ext_{clean_name}"
            scored_adata.obs[f"signature_{clean_name}"] = merged_scores[c].to_numpy(dtype=float)
            existing_lower.add(clean_name.lower())
            added.append(clean_name)
    else:
        # Consume pre-attached numeric columns directly from scored_adata.obs
        missing = [c for c in req_cols if c not in scored_adata.obs.columns]
        if missing:
            raise ValueError(
                f"Requested external_score_cols {missing} not found in adata.obs "
                "(or supply --external-scores PATH)"
            )
        for c in req_cols:
            clean_name = c[len("signature_") :] if c.startswith("signature_") else c
            if clean_name.lower() in existing_lower:
                clean_name = f"ext_{clean_name}"
            scored_adata.obs[f"signature_{clean_name}"] = pd.to_numeric(
                scored_adata.obs[c], errors="coerce"
            ).to_numpy(dtype=float)
            existing_lower.add(clean_name.lower())
            added.append(clean_name)

    return added


def run_til_prioritize(
    args: PrioritizeConfig | argparse.Namespace,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Score and prioritize clones from a standard CellRanger sample sheet."""
    from .species import normalize_species, resolve_species

    func_name = getattr(getattr(args, "func", None), "__name__", "run_til_prioritize")
    args = PrioritizeConfig.from_namespace(args)
    arg_species = normalize_species(args.species, allow_auto=True)
    initial_species = "human" if arg_species == "auto" else arg_species
    names = resolve_signatures(
        args.context,
        args.tcell_type,
        args.signatures,
        args.exclude_signatures,
        species=initial_species,
    )
    evidence = args.signature_evidence or ("either" if args.signature_cutoff == "background" else "mean")
    if args.signature_cutoff == "legacy" and evidence != "mean":
        raise ValueError("--signature-evidence subset/either requires --signature-cutoff background")
    if not 0 < args.signature_high_quantile < 1:
        raise ValueError("--signature-high-quantile must be between 0 and 1 (exclusive)")
    if args.min_signature_high_cells < 1:
        raise ValueError("--min-signature-high-cells must be >= 1")
    if not 0 <= args.min_signature_high_fraction <= 1:
        raise ValueError("--min-signature-high-fraction must be in [0, 1]")
    if not 0 < args.signature_subset_pvalue < 1:
        raise ValueError("--signature-subset-pvalue must be between 0 and 1 (exclusive)")
    if not 0 <= args.signature_quantile <= 1:
        raise ValueError("--signature-quantile must be in [0, 1]")
    if args.min_signature_score is not None and not np.isfinite(args.min_signature_score):
        raise ValueError("--min-signature-score must be finite")
    from .signature_background import calibrate_signature_background, validate_background_parameters

    validate_background_parameters(args.signature_background_quantile,
                                   args.signature_background_draws, args.signature_background_seed)
    if args.round_robin_mode not in ("tiered", "flat"):
        raise ValueError(
            f"--round-robin-mode must be 'tiered' or 'flat'; got {args.round_robin_mode!r}"
        )
    if args.database_match not in ("strict_ab", "ab_with_partial", "b_only"):
        raise ValueError(
            f"--database-match must be 'strict_ab', 'ab_with_partial', or 'b_only'; got {args.database_match!r}"
        )
    if args.call_multimers:
        if args.multimer_min_umi < 0 or not np.isfinite(args.multimer_min_umi):
            raise ValueError("--multimer-min-umi must be finite and >= 0")
        if args.multimer_min_nc_ratio <= 0 or not np.isfinite(args.multimer_min_nc_ratio):
            raise ValueError("--multimer-min-nc-ratio must be finite and > 0")
        if not (0 <= args.multimer_min_concordance <= 1):
            raise ValueError("--multimer-min-concordance must be in [0, 1]")
        if args.multimer_min_specific_cells < 1:
            raise ValueError("--multimer-min-specific-cells must be >= 1")
    if args.exclude_public_quantile is not None and not (0 < args.exclude_public_quantile <= 1):
        raise ValueError("--exclude-public-quantile must be in (0, 1]")
    if not np.isfinite(args.treg_foxp3_fraction) or not (0 < args.treg_foxp3_fraction <= 1):
        raise ValueError("--treg-foxp3-fraction must be in (0, 1]")
    valid_linkers = {"T2A", "P2A", "E2A", "F2A", "NONE"}
    if args.single_chain_linker is not None and str(args.single_chain_linker).strip().upper() not in valid_linkers:
        raise ValueError(
            f"--single-chain-linker must be one of T2A, P2A, E2A, F2A, or none; got {args.single_chain_linker!r}"
        )
    if not 0 <= args.min_frequency <= 1:
        raise ValueError("--min-frequency must be in [0, 1]")
    if args.min_cells < 1:
        raise ValueError("--min-cells must be >= 1")
    max_possible_names = len(names)
    if arg_species == "auto":
        try:
            mouse_names = resolve_signatures(
                args.context,
                args.tcell_type,
                args.signatures,
                args.exclude_signatures,
                species="mouse",
            )
            max_possible_names = max(max_possible_names, len(mouse_names))
        except ValueError:
            pass
    has_external_scores = bool(
        getattr(args, "external_scores", None) or getattr(args, "external_score_cols", None)
    )
    if args.min_signature_support < 1:
        raise ValueError(f"--min-signature-support must be >= 1, got {args.min_signature_support}")
    if not has_external_scores and args.min_signature_support > max_possible_names:
        raise ValueError(f"--min-signature-support must be between 1 and {max_possible_names}")
    for key in ("max_clones", "min_vdj_umis", "min_vdj_reads", "min_cd3",
                "min_alpha_cdr3_length", "min_beta_cdr3_length", *QC_DEFAULTS):
        if not np.isfinite(getattr(args, key)) or getattr(args, key) < 0:
            raise ValueError(f"--{key.replace('_', '-')} must be finite and >= 0")
    for low, high in (("min_genes", "max_genes"), ("min_counts", "max_counts"),
                      ("min_mito_pct", "max_mito_pct")):
        if getattr(args, low) > getattr(args, high):
            raise ValueError(f"--{low.replace('_', '-')} must not exceed --{high.replace('_', '-')}")
    if args.max_mito_pct > 100:
        raise ValueError("--max-mito-pct must not exceed 100")
    for option in ("min_expression", "max_expression"):
        try:
            parse_expression_limits(getattr(args, option))
        except ValueError as exc:
            raise ValueError(f"--{option.replace('_', '-')}: {exc}") from exc

    import scanpy as sc

    from .annotate import annotate_clonotypes
    from .annotate_tcrs import add_paired_ppost, add_pairing_promiscuity, add_pgen_ppost
    from .clonotype import aggregate_clonotypes, build_clone_sample_long
    from .datacache import ensure_cached
    from .loader import load_samples
    from .phenotype import phenotype_cells
    from .sample_sheet import load_sample_sheet

    args.output_dir.mkdir(parents=True, exist_ok=True)

    sheet = load_sample_sheet(args.sample_sheet)
    sample_names = [s.sample for s in sheet]
    if len(set(sample_names)) != len(sample_names):
        raise ValueError("Each sample must have a unique name")
    if any(not (s.gex_dir or s.gex_path) or not s.vdj_dir for s in sheet):
        raise ValueError("Every sample requires paired GEX (gex_dir or gex_path) and vdj_dir inputs")
    if any(s.patient_id is not None for s in sheet) and any(
        s.patient_id is None or not str(s.patient_id).strip() for s in sheet
    ):
        raise ValueError("patient_id must be populated for every sample when the column is used")
    adata = load_samples(sheet, **{key: getattr(args, key) for key in QC_DEFAULTS})
    sheet_species = getattr(sheet, "species", None)
    requested_species = arg_species if arg_species != "auto" else (sheet_species or "auto")
    assert isinstance(adata.obs, pd.DataFrame)
    resolved_species = resolve_species(
        requested_species,
        adata=adata if adata.n_vars > 0 else None,
        df=adata.obs,
        warn_mismatch=bool(requested_species != "auto"),
        context="til-prioritize",
    )
    adata.uns["species"] = resolved_species
    if resolved_species != initial_species:
        names = resolve_signatures(
            args.context,
            args.tcell_type,
            args.signatures,
            args.exclude_signatures,
            species=resolved_species,
        )
    if not has_external_scores and not 1 <= args.min_signature_support <= len(names):
        raise ValueError(f"--min-signature-support must be between 1 and {len(names)}")
    logger.info(
        "Species: %s; Context: %s; T cells: %s; signatures: %s",
        resolved_species, args.context, args.tcell_type, ", ".join(names),
    )
    if "sample" not in adata.obs or adata.obs["sample"].isna().any() or adata.obs["sample"].nunique() < 1:
        raise ValueError("prioritize requires at least one named sample")
    _analysis_units(adata)  # Validate before a cell filter can hide missing donors.
    _ensure_clone_key(adata)
    adata = phenotype_cells(adata, min_cd3_reads=args.min_cd3)
    adata, cell_filters, sample_counts = filter_cells(adata, args)

    clonotypes, clone_sample = _aggregate_within_patients(
        adata,
        aggregate_clonotypes,
        build_clone_sample_long,
        min_umi=args.min_vdj_umis,
    )
    # Compute symmetric α/β pairing promiscuity and abundance-weighted chain
    # exclusivity per donor on the FULL paired clonotype repertoire BEFORE any
    # abundance/frequency/eligibility filtering so a public chain's lower-count
    # partners remain visible while 1-cell droplet doublets never penalize large
    # expanded clones.
    clonotypes = add_pairing_promiscuity(clonotypes, group_col="donor", weight_col="cell_count")
    prom_cols = [
        c for c in (
            "alpha_beta_promiscuity",
            "beta_alpha_promiscuity",
            "chain_promiscuity",
            "alpha_exclusivity",
            "beta_exclusivity",
            "chain_exclusivity",
        )
        if c in clonotypes.columns
    ]
    if prom_cols:
        clone_sample = clone_sample.merge(
            clonotypes[["donor", "CDR3ab", *prom_cols]].drop_duplicates(
                subset=["donor", "CDR3ab"], keep="first"
            ),
            on=["donor", "CDR3ab"],
            how="left",
            validate="many_to_one",
        )
        clone_sample["chain_promiscuity"] = (
            pd.to_numeric(clone_sample["chain_promiscuity"], errors="coerce")
            .fillna(1)
            .clip(lower=1)
            .astype(int)
        )
        clone_sample["chain_exclusivity"] = (
            pd.to_numeric(clone_sample["chain_exclusivity"], errors="coerce")
            .fillna(1.0)
            .clip(lower=0.0, upper=1.0)
            .astype(float)
        )
    else:
        clone_sample["chain_promiscuity"] = 1
        clone_sample["chain_exclusivity"] = 1.0

    # score_genes expects log-normalized expression. Using a copy preserves the
    # raw-count matrix used by the rest of the workflow.
    scored_adata = adata.copy()
    sc.pp.normalize_total(scored_adata, target_sum=10_000)
    sc.pp.log1p(scored_adata)

    signature_cols = []
    for name in names:
        col = f"signature_{name}"
        scored_adata.obs[col] = _score_within_samples(scored_adata, name)
        signature_cols.append(col)

    external_names = _attach_external_scores(
        scored_adata,
        getattr(args, "external_scores", None),
        getattr(args, "external_score_cols", None),
        names,
    )
    if external_names:
        names = [*external_names, *names]
        signature_cols = [*(f"signature_{n}" for n in external_names), *signature_cols]
        logger.info("Attached %d external score column(s) to Tier 1: %s", len(external_names), ", ".join(external_names))

    if not 1 <= args.min_signature_support <= len(names):
        raise ValueError(f"--min-signature-support must be between 1 and {len(names)}")

    scored_adata.obs["donor"] = _analysis_units(scored_adata)
    per_cell_scores = scored_adata.obs[["donor", "CDR3ab", "sample", "lineage", *signature_cols]].dropna(
        subset=["CDR3ab"]
    )
    per_sample_scores = (
        per_cell_scores.groupby(["donor", "CDR3ab", "sample", "lineage"], observed=True)[signature_cols]
        .mean()
        .reset_index()
    )
    clone_sample = clone_sample.merge(
        per_sample_scores,
        on=["donor", "CDR3ab", "sample", "lineage"],
        how="left",
        validate="one_to_one",
    )
    signature_percentile_cols = []
    signature_prism_percentile_cols = []
    excl_sample = (
        pd.to_numeric(clone_sample["chain_exclusivity"], errors="coerce")
        .fillna(1.0)
        .clip(lower=1e-12, upper=1.0)
    )
    for col in signature_cols:
        percentile_col = f"{col}_percentile"
        clone_sample[percentile_col] = clone_sample.groupby(
            ["donor", "sample", "lineage"],
            observed=True,
        )[col].rank(method="average", pct=True)
        signature_percentile_cols.append(percentile_col)
        prism_pct_col = f"{col}_prism_percentile"
        clone_sample[prism_pct_col] = clone_sample[percentile_col] * excl_sample
        signature_prism_percentile_cols.append(prism_pct_col)
    if args.signature_cutoff == "background":
        clone_sample, calibration = calibrate_signature_background(
            clone_sample, per_cell_scores, names, quantile=args.signature_background_quantile,
            draws=args.signature_background_draws, seed=args.signature_background_seed,
            high_quantile=args.signature_high_quantile,
        )
        for col in signature_cols:
            sub_col = f"{col}_subset_tail_probability"
            if sub_col in clone_sample.columns:
                clone_sample[f"{col}_prism_tail_probability"] = (
                    clone_sample[sub_col] / excl_sample
                ).clip(upper=1.0)
        calibration.to_csv(args.output_dir / "signature_background.csv", index=False)
    else:
        # A rerun in the same output directory must not leave a previous run's
        # calibration table looking like evidence for this legacy selection.
        (args.output_dir / "signature_background.csv").unlink(missing_ok=True)
    pass_cols, evidence_cols = [], []
    for name in names:
        for route in ("mean", "subset"):
            route_col = f"signature_{name}_{route}_passes_cutoff"
            clone_sample[route_col] = False
            if route == "mean" or args.signature_cutoff == "background":
                clone_sample[route_col] = signature_pass_mask(
                    clone_sample, name, args.signature_quantile, args.min_signature_score, args.signature_cutoff,
                    route, args.min_signature_high_cells, args.min_signature_high_fraction, args.signature_subset_pvalue,
                )
            evidence_cols.append(route_col)
        col = f"signature_{name}_passes_cutoff"
        routes = ("mean", "subset") if evidence == "either" else (evidence,)
        clone_sample[col] = clone_sample[[f"signature_{name}_{route}_passes_cutoff" for route in routes]].any(axis=1)
        pass_cols.append(col)
    clone_sample.to_csv(args.output_dir / "clone_sample_scores.csv", index=False)

    # A strong signal in any sample is retained in the clone-level review table;
    # the long table above shows which sample supplied it.
    signature_max = (
        clone_sample.groupby(["donor", "CDR3ab"], observed=True)[
            [*signature_cols, *signature_percentile_cols, *signature_prism_percentile_cols, *pass_cols, *evidence_cols]
        ]
        .max()
        .add_suffix("_max")
        .reset_index()
    )
    clonotypes = clonotypes.merge(
        signature_max,
        on=["donor", "CDR3ab"],
        how="left",
        validate="one_to_one",
    )

    clonotypes = add_pgen_ppost(clonotypes, backend="kmer", species=resolved_species)
    clonotypes = add_paired_ppost(clonotypes)
    cache_dir = getattr(args, "cache_dir", None)
    auto_dl = bool(getattr(args, "auto_download", False))
    vdjdb_path = args.vdjdb or ensure_cached("vdjdb", cache_dir, auto_download=auto_dl)
    iedb_path = args.iedb or ensure_cached("iedb", cache_dir, auto_download=auto_dl)
    cedar_path = args.cedar or ensure_cached("cedar", cache_dir, auto_download=auto_dl)
    iedb_epitope_path = getattr(args, "iedb_epitope", None) or ensure_cached(
        "iedb_epitope", cache_dir, auto_download=auto_dl
    )
    clonotypes = annotate_clonotypes(
        clonotypes,
        vdjdb_path=vdjdb_path,
        iedb_path=iedb_path,
        cedar_path=cedar_path,
        iedb_epitope_path=iedb_epitope_path,
        match_strictness=args.database_match,
        flag_only=True,
        species=resolved_species,
        host_species_filter="same",
    )
    clonotypes["known_viral_match"] = truthy_flag_series(clonotypes["is_viral"])
    clonotypes["known_mart1_match"] = _known_mart1_mask(clonotypes)

    if args.call_multimers:
        from .multimer import call_multimers_for_adata

        adata_for_multimer = adata.copy()
        adata_for_multimer.obs["donor"] = _analysis_units(adata_for_multimer)
        mm_summary = call_multimers_for_adata(
            adata_for_multimer,
            sheet,
            clone_col="CDR3ab",
            group_col="donor",
            min_umi=args.multimer_min_umi,
            min_nc_ratio=args.multimer_min_nc_ratio,
            min_specific_cells=args.multimer_min_specific_cells,
            min_concordance=args.multimer_min_concordance,
        )
        if not mm_summary.empty:
            mm_summary.to_csv(args.output_dir / "multimer_specificity.csv", index=False)
            clonotypes = clonotypes.merge(
                mm_summary.drop(columns=["clone_cells"], errors="ignore"),
                on=["donor", "CDR3ab"],
                how="left",
                validate="one_to_one",
            )
            clonotypes["multimer_confident"] = truthy_flag_series(
                clonotypes.get("multimer_confident", pd.Series(False, index=clonotypes.index))
            )
    clonotypes["uses_trav12_2"] = (
        _trav12_2_mask(clonotypes)
        if resolved_species == "human"
        else pd.Series(False, index=clonotypes.index)
    )

    # Audit per-clone regulatory T-cell fraction on raw counts:
    # primary FOXP3/Foxp3 detection plus optional canonical co-marker rescue
    # (RTKN2 >= treg_foxp3_fraction, or IL2RA >= 0.30 paired with FOXP3 > 0,
    # RTKN2 > 0, or IKZF2 > 0) to catch intratumoral Tregs affected by 10x
    # FOXP3 transcript dropout.
    from .signature_methods import expression_frame_from_adata

    treg_markers = ["FOXP3", "IL2RA", "RTKN2", "IKZF2"]
    treg_expr = (
        expression_frame_from_adata(adata, treg_markers, on_missing="ignore")
        if adata.n_obs > 0 and adata.n_vars > 0
        else pd.DataFrame()
    )
    foxp3_detected_in_matrix = "FOXP3" in treg_expr.columns
    if not treg_expr.empty:
        treg_obs = pd.DataFrame(
            {
                "donor": _analysis_units(adata).to_numpy(),
                "CDR3ab": adata.obs["CDR3ab"].to_numpy(),
            }
        )
        present_treg_cols: list[str] = []
        for marker in treg_markers:
            col_frac = f"{marker.lower()}_pos_fraction"
            if marker in treg_expr.columns:
                treg_obs[col_frac] = (treg_expr[marker].to_numpy(dtype=float) > 0).astype(float)
                present_treg_cols.append(col_frac)
        treg_obs = treg_obs.dropna(subset=["CDR3ab"])
        if present_treg_cols and not treg_obs.empty:
            treg_by_clone = (
                treg_obs.groupby(["donor", "CDR3ab"], observed=True)[present_treg_cols]
                .mean()
                .reset_index()
            )
            clonotypes = clonotypes.merge(
                treg_by_clone, on=["donor", "CDR3ab"], how="left", validate="one_to_one"
            )
    for marker in treg_markers:
        col_frac = f"{marker.lower()}_pos_fraction"
        if col_frac not in clonotypes.columns:
            clonotypes[col_frac] = 0.0
        else:
            clonotypes[col_frac] = clonotypes[col_frac].fillna(0.0)
    if not foxp3_detected_in_matrix and args.exclude_treg:
        logger.warning(
            "--exclude-treg requested, but FOXP3/Foxp3 is absent from the expression matrix; "
            "using available Treg co-markers (IL2RA/RTKN2/IKZF2) if present."
        )
    is_treg_foxp3 = clonotypes["foxp3_pos_fraction"].ge(args.treg_foxp3_fraction)
    if bool(getattr(args, "treg_comarker_rescue", True)):
        is_treg_comarker = clonotypes["rtkn2_pos_fraction"].ge(args.treg_foxp3_fraction) | (
            clonotypes["il2ra_pos_fraction"].ge(0.30)
            & (
                clonotypes["foxp3_pos_fraction"].gt(0.0)
                | clonotypes["rtkn2_pos_fraction"].gt(0.0)
                | clonotypes["ikzf2_pos_fraction"].gt(0.0)
            )
        )
    else:
        is_treg_comarker = pd.Series(False, index=clonotypes.index)
    clonotypes["treg_comarker_rescued"] = is_treg_comarker & ~is_treg_foxp3
    clonotypes["is_treg_like"] = is_treg_foxp3 | is_treg_comarker

    # ppost_either is ln(P) for the more common of the two chains. Higher
    # (less negative) values are more public; the percentile is cohort-relative.
    clonotypes["publicness_percentile"] = clonotypes.groupby("donor", observed=True)[
        "ppost_either"
    ].rank(method="average", pct=True)
    clonotypes["high_publicness"] = False
    if args.exclude_public_quantile is not None:
        donor_clone_counts = clonotypes.groupby("donor", observed=True)["CDR3ab"].transform("count")
        clonotypes["high_publicness"] = (
            (donor_clone_counts >= 2)
            & (clonotypes["publicness_percentile"] >= args.exclude_public_quantile)
        ).fillna(False)

    clonotypes["signature_support_count"] = (
        clonotypes[[f"{col}_max" for col in pass_cols]].sum(axis=1)
    )
    clonotypes["meets_abundance"] = clonotypes["cell_count"].ge(args.min_cells) & clonotypes[
        "max_frequency"
    ].ge(args.min_frequency)
    for chain in ("alpha", "beta"):
        clonotypes[f"{chain}_cdr3_length"] = clonotypes[f"CDR3_{chain}"].str.len()
        clonotypes[f"short_{chain}_cdr3"] = clonotypes[f"{chain}_cdr3_length"].lt(
            getattr(args, f"min_{chain}_cdr3_length")
        )
    clonotypes["gene_filter_failed"] = ~(
        gene_filter_mask(clonotypes, args.include_v_gene, args.exclude_v_gene, "v")
        & gene_filter_mask(clonotypes, args.include_j_gene, args.exclude_j_gene, "j")
    )

    risk_flags = [
        ("known_viral_match", "known_viral"),
        ("known_mart1_match", "known_MART1"),
        ("uses_trav12_2", "TRAV12-2"),
        ("high_publicness", "high_publicness"),
        ("alpha_promiscuous", "promiscuous_alpha"),
        ("is_treg_like", "treg_FOXP3"),
    ]
    clonotypes["risk_flags"] = _join_flags(clonotypes, risk_flags)

    excluded = pd.Series(False, index=clonotypes.index)
    exclusion_flags = [("short_alpha_cdr3", "short_alpha_cdr3"),
                       ("short_beta_cdr3", "short_beta_cdr3"),
                       ("gene_filter_failed", "gene_filter")]
    for col, _ in exclusion_flags:
        excluded |= clonotypes[col]
    if args.exclude_known_viral:
        excluded |= clonotypes["known_viral_match"]
        exclusion_flags.append(("known_viral_match", "known_viral"))
    if args.exclude_known_mart1:
        excluded |= clonotypes["known_mart1_match"]
        exclusion_flags.append(("known_mart1_match", "known_MART1"))
    if args.exclude_trav12_2:
        excluded |= clonotypes["uses_trav12_2"]
        exclusion_flags.append(("uses_trav12_2", "TRAV12-2"))
    if args.exclude_public_quantile is not None:
        excluded |= clonotypes["high_publicness"]
        exclusion_flags.append(("high_publicness", "high_publicness"))
    if args.exclude_treg:
        excluded |= clonotypes["is_treg_like"]
        exclusion_flags.append(("is_treg_like", "treg_FOXP3"))
    elif (
        args.tcell_type in ("cd4", "both")
        and args.context in ("solid-tumor", "mpe")
        and bool(clonotypes["is_treg_like"].any())
    ):
        n_treg = int(clonotypes["is_treg_like"].sum())
        logger.warning(
            "Detected %d FOXP3+ Treg-like clone(s) in %s (%s) with --exclude-treg disabled; "
            "intratumoral Tregs score high on AIM/TumorReactive. Pass --exclude-treg to filter them.",
            n_treg,
            args.context,
            args.tcell_type,
        )
    clonotypes["excluded_reason"] = _join_flags(clonotypes, exclusion_flags)

    use_tiered_context = args.round_robin_mode == "tiered" and args.signatures is None
    priority_sigs = (
        [*external_names, *(s for s in PRIORITY_CONTEXT_SIGNATURES.get(args.context, ()) if s in names)]
        if use_tiered_context
        else list(external_names)
    )
    ctx_backfill = BACKFILL_CONTEXT_SIGNATURES.get(args.context) if use_tiered_context else None
    backfill_sigs = (
        [s for s in ctx_backfill if s in names and s not in set(priority_sigs)]
        if ctx_backfill is not None and priority_sigs
        else None
    )
    active_selection_sigs = (
        [*priority_sigs, *backfill_sigs] if backfill_sigs is not None else names
    )
    active_pass_cols = [f"signature_{s}_passes_cutoff_max" for s in active_selection_sigs]
    active_support_count = clonotypes[active_pass_cols].sum(axis=1)

    clonotypes["eligible_for_review"] = (
        clonotypes["meets_abundance"]
        & active_support_count.ge(args.min_signature_support)
        & ~excluded
    )
    clonotypes = select_round_robin(
        clonotypes, clone_sample, names, args.max_clones, args.signature_quantile,
        args.min_signature_score, args.signature_cutoff,
        evidence, args.min_signature_high_cells, args.min_signature_high_fraction, args.signature_subset_pvalue,
        priority_signatures=priority_sigs or None,
        backfill_signatures=backfill_sigs,
        prism_deflate=bool(args.prism_deflate),
    )
    candidates = clonotypes[clonotypes["selected_for_review"]].copy()

    clonotypes.to_csv(args.output_dir / "all_scored_clones.csv", index=False)
    candidates.to_csv(args.output_dir / "candidate_clones.csv", index=False)
    from .repertoire import summarize_repertoire

    repertoire_summary = summarize_repertoire(clonotypes, group_col="donor", count_col="cell_count")
    repertoire_summary.to_csv(args.output_dir / "repertoire_summary.csv", index=False)

    assembly_meta: dict[str, object] = {"enabled": bool(args.assemble)}
    constructs_csv = args.output_dir / "candidate_constructs.csv"
    constructs_fasta = args.output_dir / "candidate_constructs.fasta"
    if not args.assemble:
        constructs_csv.unlink(missing_ok=True)
        constructs_fasta.unlink(missing_ok=True)
    else:
        from .assemble import (
            assemble_fidelity_summary,
            assemble_full_sequences,
            enforce_contig_fidelity,
            export_fasta,
            validate_sequences,
        )
        from .pipeline import _common_contig_root

        def _has_contig_source(path_str: str) -> bool:
            p = Path(path_str)
            if not p.exists():
                return False
            if p.is_file():
                low = p.name.lower()
                if low.endswith((".fasta", ".fasta.gz", ".json", ".json.gz")):
                    return True
                p = p.parent
            return any(
                any(p.rglob(pat))
                for pat in (
                    "*contig*.fasta",
                    "*contig*.fasta.gz",
                    "*contig_annotations*.json",
                    "*contig_annotations*.json.gz",
                )
            )

        raw_linker = (
            str(args.single_chain_linker).strip().upper()
            if args.single_chain_linker is not None
            else None
        )
        linker_arg = None if raw_linker in (None, "", "NONE") else raw_linker

        if len(candidates) > 0:
            sheet_base_dir = Path(args.sample_sheet).resolve().parent
            resolved_sheet_vdj: list[tuple[str, Path]] = []
            for s in sheet:
                if not s.vdj_dir:
                    continue
                p_vdj = Path(str(s.vdj_dir))
                if not p_vdj.is_absolute():
                    p_vdj = (sheet_base_dir / p_vdj).resolve()
                if p_vdj.exists():
                    resolved_sheet_vdj.append((s.sample, p_vdj))
            existing_vdj_dirs = [str(p) for _, p in resolved_sheet_vdj]
            has_contigs = any(_has_contig_source(d) for d in existing_vdj_dirs)
            contig_root = _common_contig_root(existing_vdj_dirs) if has_contigs else None
            contig_sheet = (
                pd.DataFrame(
                    [
                        {"sample": sample_name, "vdj_dir": str(p)}
                        for sample_name, p in resolved_sheet_vdj
                    ]
                )
                if contig_root
                else None
            )
            constructs = assemble_full_sequences(
                candidates,
                contigs_dir=contig_root,
                sample_name_from="sheet" if contig_root else "parent",
                sample_sheet=contig_sheet,
                alpha_leader="from_contig" if contig_root else "CD28",
                beta_leader="from_contig" if contig_root else "CD8A",
                include_constant=True,
                linker=linker_arg,
                species=resolved_species,
                germline_vdj_fallback=bool(args.germline_vdj_fallback),
                data_dir=cache_dir,
                auto_download_germline=auto_dl,
                verbose=args.verbose,
                show_progress=False,
            )
            fidelity = assemble_fidelity_summary(constructs)
            fidelity_note = enforce_contig_fidelity(
                constructs,
                allow_canonical_fallback=bool(
                    getattr(args, "allow_canonical_fallback", True)
                ),
                context="prioritize",
            )
            if fidelity_note:
                logger.warning("%s", fidelity_note)
            val_errors = [
                m for m in validate_sequences(constructs, species=resolved_species)
                if m.severity == "load_bearing"
            ]
            constructs.to_csv(constructs_csv, index=False)
            if linker_arg:
                export_fasta(constructs, constructs_fasta, sequence_col="single_chain_aa")
                n_complete = (
                    int(constructs["single_chain_aa"].notna().sum())
                    if "single_chain_aa" in constructs.columns
                    else 0
                )
            else:
                with open(constructs_fasta, "w") as fh:
                    for idx_r, row_r in zip(constructs.index, constructs.to_dict(orient="records")):
                        cab = row_r.get("CDR3ab", idx_r)
                        ca = row_r.get("CDR3_alpha", "")
                        cb = row_r.get("CDR3_beta", "")
                        fb = row_r.get("full_beta_aa", "")
                        fa = row_r.get("full_alpha_aa", "")
                        if isinstance(fb, str) and fb.strip():
                            fh.write(f">{cab}|beta CDR3b={cb}\n{fb}\n")
                        if isinstance(fa, str) and fa.strip():
                            fh.write(f">{cab}|alpha CDR3a={ca}\n{fa}\n")
                has_a = (
                    constructs["full_alpha_aa"].notna()
                    if "full_alpha_aa" in constructs.columns
                    else pd.Series(False, index=constructs.index)
                )
                has_b = (
                    constructs["full_beta_aa"].notna()
                    if "full_beta_aa" in constructs.columns
                    else pd.Series(False, index=constructs.index)
                )
                n_complete = int((has_a & has_b).sum())
            n_verified = int(fidelity["n_verified"])
            n_err = len(val_errors)
        else:
            empty_constructs = candidates.copy()
            for col in (
                "full_alpha_aa",
                "full_beta_aa",
                "single_chain_aa",
                "single_chain_nt",
                "construct_contig_verified",
                "qc_warnings",
            ):
                if col not in empty_constructs.columns:
                    empty_constructs[col] = pd.Series(dtype=object)
            empty_constructs.to_csv(constructs_csv, index=False)
            constructs_fasta.write_text("")
            n_complete = 0
            n_verified = 0
            n_err = 0

        assembly_meta = {
            "enabled": True,
            "candidate_count": len(candidates),
            "complete_constructs": n_complete,
            "contig_verified_constructs": n_verified,
            "load_bearing_validation_errors": n_err,
            "germline_vdj_fallback": bool(args.germline_vdj_fallback),
            "single_chain_linker": linker_arg,
            "constructs_csv": str(constructs_csv.name),
            "constructs_fasta": str(constructs_fasta.name),
        }

    from .version import __version__

    config = {
        "version": __version__, "arguments": args.to_dict() | {"func": func_name},
        "species": resolved_species,
        "resolved_signatures": names,
        "external_score_signatures": external_names,
        "priority_signatures": priority_sigs,
        "backfill_signatures": backfill_sigs,
        "round_robin_mode": args.round_robin_mode,
        "prism_deflate": bool(args.prism_deflate),
        "database_match": args.database_match,
        "signature_lineages": SIGNATURE_LINEAGE,
        "cell_filters": cell_filters, "sample_cell_counts": sample_counts,
        "selection": "one total budget; round-robin over signature/evidence/patient/sample/lineage lists",
        "signature_cutoff": {
            "method": args.signature_cutoff,
            "evidence": evidence,
            "rule": "pass all thresholds for any enabled evidence route within the same sample/lineage",
            "mean_rule": ("score > background floor AND optional minimum score" if args.signature_cutoff == "background"
                          else "score > explicit minimum score, defaulting to 0")
                         + "; mean percentile gate; flat lists excluded",
            "subset_rule": "high-cell count and fraction floors; exact hypergeometric tail <= pvalue; subset percentile gate; optional mean score floor",
            "high_cells": "score strictly above within-patient/sample/lineage cell quantile; ties excluded",
            "background": "uniform cell subsets without replacement within patient/sample/lineage, matched to clone cell count",
            "interpretation": "competitive expression enrichment; not technical-noise estimation, antigen specificity, or FDR control",
        },
        "database_annotation_available": bool(
            vdjdb_path or iedb_path or iedb_epitope_path or cedar_path
        ),
        "foxp3_detected_in_matrix": bool(foxp3_detected_in_matrix),
        "candidate_count": len(candidates),
        "assembly": assembly_meta,
    }
    (args.output_dir / "prioritization.json").write_text(json.dumps(config, indent=2, default=str) + "\n")
    if args.exclude_known_mart1 and not config["database_annotation_available"]:
        logger.warning("MART-1 exclusion is enabled, but no reference database was supplied; "
                       "unannotated clones cannot be identified as MART-1 matches")
    return clonotypes, candidates


def add_cli_args(parser: argparse.ArgumentParser, *, context="generic") -> None:
    """Register the sample-sheet workflow options on a CLI parser."""
    from .cli.til import add_til_prioritize_args

    add_til_prioritize_args(parser, context=context)
