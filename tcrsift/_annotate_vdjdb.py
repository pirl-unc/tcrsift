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
"""VDJdb loader and schema normalization helpers for :mod:`tcrsift.annotate`."""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

from ._annotate_taxonomy import _flag_viral
from .validation import TCRsiftValidationError, validate_file_exists

logger = logging.getLogger("tcrsift.annotate")


def load_vdjdb(path: str | Path, verbose: bool = True) -> pd.DataFrame:
    """
    Load VDJdb database.

    VDJdb ships two on-disk shapes with **different row semantics**:

    - ``vdjdb_full.txt`` — *paired-chain* format: one row per
      clonotype, with ``cdr3.alpha`` and ``cdr3.beta`` as separate
      columns. This is what αβ matching needs.
    - ``vdjdb.txt`` — *long/slim* format: one row per **chain**, keyed
      by ``complex.id`` and ``gene`` (``TRA``/``TRB``). Output rows are
      restricted to ``gene == TRB`` so ``cdr3_beta`` only carries actual
      β-CDR3s; when ``complex.id > 0`` links a ``TRB`` row to a paired
      ``TRA`` row, ``cdr3_alpha`` and ``v_alpha`` are reconstructed onto
      that row (unpaired ``complex.id == 0`` rows keep ``cdr3_alpha = pd.NA``).

    When given a directory, looks for canonical filenames in priority
    order (``vdjdb_full.txt``, ``vdjdb.txt``, ``vdjdb.slim.txt``, or a
    date-stamped ``vdjdb-YYYY-MM-DD.txt``). Other sidecar files in the
    directory (``.meta.txt``, ``.scored.txt``, etc.) are ignored.

    Parameters
    ----------
    path : str or Path
        Path to VDJdb directory or single file.
    verbose : bool
        Print progress information.

    Returns
    -------
    pd.DataFrame
        VDJdb entries with standardized columns (``cdr3_alpha``,
        ``cdr3_beta``, ``epitope``, ``antigen_gene``, ``species``,
        ``mhc_allele``, ``database``, ``is_viral``).
    """
    path = Path(path)

    relational_pair: tuple[Path, Path] | None = None
    if path.is_dir():
        resolved_source = _pick_vdjdb_source(path)
        if isinstance(resolved_source, tuple):
            relational_pair = resolved_source
            db_file = relational_pair[0]
        else:
            db_file = resolved_source
    else:
        db_file = validate_file_exists(path, "VDJdb database file")
        lower_name = db_file.name.lower()
        if lower_name in ("chains.tsv.gz", "chains.tsv", "records.tsv.gz", "records.tsv"):
            parent = db_file.parent
            chains_cand = next(
                (parent / n for n in ("chains.tsv.gz", "chains.tsv") if (parent / n).is_file()),
                None,
            )
            records_cand = next(
                (parent / n for n in ("records.tsv.gz", "records.tsv") if (parent / n).is_file()),
                None,
            )
            if chains_cand is not None and records_cand is not None:
                relational_pair = (chains_cand, records_cand)
                db_file = chains_cand

    if verbose:
        logger.info(
            f"Loading VDJdb from {relational_pair[0].parent if relational_pair else db_file}"
        )

    if relational_pair is not None:
        chains_path, records_path = relational_pair
        try:
            chains_df = pd.read_csv(chains_path, sep="\t", low_memory=False)
            records_df = pd.read_csv(records_path, sep="\t", low_memory=False)
        except Exception as e:
            raise TCRsiftValidationError(
                f"Failed to read VDJdb relational tables in {chains_path.parent}",
                hint=f"Error: {e}. Expected valid TSV/TSV.GZ files for chains and records.",
            ) from e
        if len(chains_df) == 0 or len(records_df) == 0:
            raise TCRsiftValidationError(
                f"VDJdb relational tables are empty in {chains_path.parent}",
                hint="Re-run `tcrsift data download --db vdjdb --force`.",
            )
        df = _normalize_vdjdb_relational(chains_df, records_df)
        if verbose:
            n_paired = int(df["cdr3_alpha"].notna().sum()) if "cdr3_alpha" in df.columns else 0
            logger.info(
                f"  Relational VDJdb format: loaded {len(df):,} TRB entries "
                f"({n_paired:,} paired αβ via record_id)."
            )
    elif db_file.name.lower().endswith(".parquet"):
        try:
            pq_df = pd.read_parquet(db_file)
        except Exception as e:
            raise TCRsiftValidationError(
                f"Failed to read VDJdb parquet file: {db_file}",
                hint=f"Error: {e}. Ensure pyarrow or fastparquet is installed.",
            ) from e
        if len(pq_df) == 0:
            raise TCRsiftValidationError(
                f"VDJdb file is empty: {db_file}",
                hint="Download a fresh copy from https://vdjdb.cdr3.net/",
            )
        if "cdr3.beta" in pq_df.columns:
            df = _normalize_vdjdb_paired(pq_df)
        elif "record_id" in pq_df.columns and "cdr3" in pq_df.columns and "gene" in pq_df.columns:
            df = _normalize_vdjdb_relational(pq_df, None)
        elif "cdr3" in pq_df.columns and "gene" in pq_df.columns:
            df = _normalize_vdjdb_long(pq_df)
        else:
            raise TCRsiftValidationError(
                f"Unrecognized VDJdb schema in {db_file}",
                hint=(
                    "Expected paired-chain columns (`cdr3.alpha` + `cdr3.beta`), "
                    "long-format columns (`cdr3` + `gene`), or relational `record_id` + `cdr3` + `gene`. Got: "
                    f"{list(pq_df.columns[:10])}"
                ),
            )
    else:
        try:
            df = pd.read_csv(db_file, sep="\t", low_memory=False)
        except Exception as e:
            raise TCRsiftValidationError(
                f"Failed to read VDJdb file: {db_file}",
                hint=f"Error: {e}. Make sure the file is a valid TSV file.",
            )

        if len(df) == 0:
            raise TCRsiftValidationError(
                f"VDJdb file is empty: {db_file}",
                hint="Download a fresh copy from https://vdjdb.cdr3.net/",
            )

        # Format-specific normalization, dispatched by column presence:
        # the paired file has ``cdr3.beta``, the long file has
        # ``cdr3`` + ``gene`` (+ ``record_id`` in 2026+ or ``complex.id`` in legacy).
        if "cdr3.beta" in df.columns:
            df = _normalize_vdjdb_paired(df)
        elif "record_id" in df.columns and "cdr3" in df.columns and "gene" in df.columns:
            sibling_rec = None
            if "antigen_epitope" not in df.columns and "antigen.epitope" not in df.columns:
                rec_cand = next(
                    (
                        db_file.parent / n
                        for n in ("records.tsv.gz", "records.tsv")
                        if (db_file.parent / n).is_file()
                    ),
                    None,
                )
                if rec_cand is not None:
                    sibling_rec = pd.read_csv(rec_cand, sep="\t", low_memory=False)
            df = _normalize_vdjdb_relational(df, sibling_rec)
        elif "cdr3" in df.columns and "gene" in df.columns:
            n_total = len(df)
            df = _normalize_vdjdb_long(df)
            n_paired = int(df["cdr3_alpha"].notna().sum()) if "cdr3_alpha" in df.columns else 0
            if verbose:
                logger.info(
                    f"  Long/slim VDJdb format: kept {len(df):,} TRB rows "
                    f"({n_paired:,} paired αβ via complex.id) out of {n_total:,} total rows."
                )
        else:
            raise TCRsiftValidationError(
                f"Unrecognized VDJdb schema in {db_file}",
                hint=(
                    "Expected paired-chain columns (`cdr3.alpha` + `cdr3.beta`), "
                    "long-format columns (`cdr3` + `gene`), or relational `chains`/`records` tables. Got: "
                    f"{list(df.columns)[:10]}{'...' if len(df.columns) > 10 else ''}"
                ),
            )

    df["database"] = "VDJdb"
    df["is_viral"] = _flag_viral(df)

    if verbose:
        logger.info(f"  Loaded {len(df):,} VDJdb entries ({df['is_viral'].sum():,} viral)")
    return df


def _normalize_vdjdb_paired(df: pd.DataFrame) -> pd.DataFrame:
    """Standardize the paired-chain ``vdjdb_full.txt`` format.

    VDJdb's full export carries two species columns: the TCR donor's
    species and the epitope's source organism. We propagate
    ``antigen.species`` → ``species`` (the convention used throughout
    the codebase) and preserve the donor species as ``host_species``
    (#83 — needed for cross-species match-strength detection).
    """
    if "species" in df.columns:
        df["host_species"] = df["species"]
        if "antigen.species" in df.columns:
            df = df.drop(columns=["species"])

    column_mapping = {
        "cdr3.alpha": "cdr3_alpha",
        "cdr3.beta": "cdr3_beta",
        "v.alpha": "v_alpha",
        "v.beta": "v_beta",
        "antigen.epitope": "epitope",
        "antigen.gene": "antigen_gene",
        "mhc.a": "mhc_allele",
        "mhc.class": "mhc_class",
        "reference.id": "reference",
    }
    for old, new in column_mapping.items():
        if old in df.columns:
            df[new] = df[old]

    if "antigen.species" in df.columns:
        df["species"] = df["antigen.species"]
    return df


def _normalize_vdjdb_long(df: pd.DataFrame) -> pd.DataFrame:
    """Standardize the long/slim ``vdjdb.txt`` format.

    The long format has one row per chain. We filter output rows to
    ``gene == TRB`` so ``cdr3_beta`` only contains actual β-CDR3s
    (α-CDR3s share the same ``cdr3`` column under ``gene == TRA`` rows
    and must never leak into ``cdr3_beta``). When ``complex.id > 0``
    links a ``TRB`` row to a paired ``TRA`` row in the same file, we
    join the ``TRA`` row's ``cdr3`` and ``v.segm`` onto ``cdr3_alpha``
    and ``v_alpha``; unpaired rows (``complex.id == 0``) keep
    ``cdr3_alpha = pd.NA``.
    """
    tra_cdr3_by_complex: dict[int, object] = {}
    tra_v_by_complex: dict[int, object] = {}
    if "complex.id" in df.columns:
        cid_num = pd.to_numeric(df["complex.id"], errors="coerce")
        has_cdr3 = (
            df["cdr3"].notna() & (df["cdr3"].astype(str).str.strip() != "")
            if "cdr3" in df.columns
            else pd.Series(False, index=df.index)
        )
        tra_rows = df[(df["gene"] == "TRA") & cid_num.gt(0) & has_cdr3].copy()
        if not tra_rows.empty:
            tra_rows["_cid_int"] = cid_num.loc[tra_rows.index].astype(int)
            tra_rows = tra_rows.drop_duplicates("_cid_int", keep="first")
            tra_cdr3_by_complex = dict(zip(tra_rows["_cid_int"], tra_rows["cdr3"]))
            if "v.segm" in tra_rows.columns:
                tra_v_by_complex = dict(zip(tra_rows["_cid_int"], tra_rows["v.segm"]))

    # Exact-string match on the canonical VDJdb labels (``TRA``/``TRB``).
    # Any other gene (``TRG``/``TRD`` etc.) is silently dropped — αβ
    # matching can't consume them anyway.
    df = df[df["gene"] == "TRB"].copy()

    if "species" in df.columns:
        df["host_species"] = df["species"]
        if "antigen.species" in df.columns:
            df = df.drop(columns=["species"])

    column_mapping = {
        "cdr3": "cdr3_beta",
        "v.segm": "v_beta",  # long format calls the V-gene column 'v.segm'
        "antigen.epitope": "epitope",
        "antigen.gene": "antigen_gene",
        "mhc.a": "mhc_allele",
        "mhc.class": "mhc_class",
        "reference.id": "reference",
    }
    for old, new in column_mapping.items():
        if old in df.columns:
            df[new] = df[old]

    if "antigen.species" in df.columns:
        df["species"] = df["antigen.species"]

    if tra_cdr3_by_complex and "complex.id" in df.columns:
        trb_cid = pd.to_numeric(df["complex.id"], errors="coerce")
        valid_cid = trb_cid.where(trb_cid.gt(0))
        df["cdr3_alpha"] = valid_cid.map(
            lambda x: tra_cdr3_by_complex.get(int(x), pd.NA) if pd.notna(x) else pd.NA
        )
        df["v_alpha"] = valid_cid.map(
            lambda x: tra_v_by_complex.get(int(x), pd.NA) if pd.notna(x) else pd.NA
        )
    else:
        df["cdr3_alpha"] = pd.NA
        df["v_alpha"] = pd.NA
    return df


def _normalize_vdjdb_relational(
    chains_df: pd.DataFrame, records_df: pd.DataFrame | None = None
) -> pd.DataFrame:
    """Standardize the 2026+ VDJdb relational release (``chains.tsv.gz`` + ``records.tsv.gz`` or ``vdjdb.parquet``).

    Each clonotype record is keyed by ``record_id`` with up to one ``TRA`` row
    and one ``TRB`` row in ``chains``. Output rows correspond to ``TRB`` chains
    enriched with paired ``TRA`` (``cdr3_alpha``, ``v_alpha``) via ``record_id``
    and record-level epitope/MHC/species/reference metadata.
    """
    has_cdr3 = (
        chains_df["cdr3"].notna() & (chains_df["cdr3"].astype(str).str.strip() != "")
        if "cdr3" in chains_df.columns
        else pd.Series(False, index=chains_df.index)
    )
    tra = chains_df[(chains_df["gene"] == "TRA") & has_cdr3 & chains_df["record_id"].notna()].copy()
    tra = tra.drop_duplicates("record_id", keep="first")
    tra_cdr3 = dict(zip(tra["record_id"], tra["cdr3"]))
    v_col = "v_segm" if "v_segm" in tra.columns else ("v.segm" if "v.segm" in tra.columns else None)
    tra_v = (
        {
            rid: val
            for rid, val in zip(tra["record_id"], tra[v_col])
            if pd.notna(val) and str(val).strip() != ""
        }
        if v_col
        else {}
    )

    df = chains_df[chains_df["gene"] == "TRB"].copy()
    if records_df is not None:
        rec_dedup = records_df.drop_duplicates("record_id", keep="first")
        extra_cols = [c for c in rec_dedup.columns if c == "record_id" or c not in df.columns]
        df = df.merge(rec_dedup[extra_cols], on="record_id", how="left")

    # Normalize empty strings in parquet/TSV string columns to pd.NA
    for col in (
        "cdr3",
        "v_segm",
        "v.segm",
        "j_segm",
        "j.segm",
        "species",
        "antigen_epitope",
        "antigen.epitope",
        "antigen_gene",
        "antigen.gene",
        "antigen_species",
        "antigen.species",
        "mhc_a",
        "mhc.a",
        "mhc_b",
        "mhc.b",
        "mhc_class",
        "mhc.class",
        "reference_id",
        "reference.id",
    ):
        if col in df.columns:
            s = df[col]
            df[col] = s.mask(s.astype("string").str.strip().eq(""), pd.NA)

    antigen_sp_col = (
        "antigen_species"
        if "antigen_species" in df.columns
        else ("antigen.species" if "antigen.species" in df.columns else None)
    )
    if "species" in df.columns:
        df["host_species"] = df["species"]
        if antigen_sp_col is not None:
            df = df.drop(columns=["species"])

    column_mapping = {
        "cdr3": "cdr3_beta",
        "v_segm": "v_beta",
        "v.segm": "v_beta",
        "j_segm": "j_beta",
        "j.segm": "j_beta",
        "antigen_epitope": "epitope",
        "antigen.epitope": "epitope",
        "antigen_gene": "antigen_gene",
        "antigen.gene": "antigen_gene",
        "mhc_a": "mhc_allele",
        "mhc.a": "mhc_allele",
        "mhc_class": "mhc_class",
        "mhc.class": "mhc_class",
        "reference_id": "reference",
        "reference.id": "reference",
        "vdjdb_score": "vdjdb.score",
    }
    for old, new in column_mapping.items():
        if old in df.columns and new not in df.columns:
            df[new] = df[old]

    if antigen_sp_col is not None:
        df["species"] = df[antigen_sp_col]

    if tra_cdr3:
        df["cdr3_alpha"] = df["record_id"].map(lambda rid: tra_cdr3.get(rid, pd.NA))
        df["v_alpha"] = (
            df["record_id"].map(lambda rid: tra_v.get(rid, pd.NA))
            if tra_v
            else pd.NA
        )
    else:
        df["cdr3_alpha"] = pd.NA
        df["v_alpha"] = pd.NA
    return df


# Canonical VDJdb data filenames in resolution priority order. The
# release zip drops a swarm of processed sidecars (``vdjdb.meta.txt``,
# ``vdjdb.scored.txt``, ``vdjdb_full_*_broken.txt`` etc.) alongside
# these, or (2026+ releases) extracts into a ``vdjdb-YYYY-MM-DD/``
# directory containing ``chains.tsv.gz`` + ``records.tsv.gz`` + ``vdjdb.parquet``.
_VDJDB_CANONICAL_FILENAMES = ("vdjdb_full.txt", "vdjdb.txt", "vdjdb.slim.txt")
_VDJDB_SIDECAR_SUFFIXES = (".meta.txt", ".scored.txt", "_broken.txt", ".meta.tsv", ".scored.tsv")


def _probe_vdjdb_dir_single_level(dir_path: Path) -> Path | tuple[Path, Path] | None:
    """Probe a single directory (non-recursive) for legacy TSV, relational TSV(.gz), or parquet VDJdb."""
    for name in _VDJDB_CANONICAL_FILENAMES:
        candidate = dir_path / name
        if candidate.is_file():
            return candidate

    for chains_name, records_name in (
        ("chains.tsv.gz", "records.tsv.gz"),
        ("chains.tsv", "records.tsv"),
    ):
        c_path = dir_path / chains_name
        r_path = dir_path / records_name
        if c_path.is_file() and r_path.is_file():
            return (c_path, r_path)

    dated_candidates = sorted(
        p
        for p in (*dir_path.glob("vdjdb-*.txt"), *dir_path.glob("vdjdb-*.tsv"))
        if p.is_file() and not p.name.lower().endswith(_VDJDB_SIDECAR_SUFFIXES)
    )
    if dated_candidates:
        return dated_candidates[-1]

    pq_candidate = dir_path / "vdjdb.parquet"
    if pq_candidate.is_file():
        return pq_candidate
    return None


def _pick_vdjdb_source(dir_path: Path) -> Path | tuple[Path, Path]:
    """Choose the canonical VDJdb file or ``(chains, records)`` pair from a cache/release dir."""
    direct = _probe_vdjdb_dir_single_level(dir_path)
    if direct is not None:
        return direct

    for subdir in reversed(sorted(p for p in dir_path.glob("vdjdb-*") if p.is_dir())):
        nested = _probe_vdjdb_dir_single_level(subdir)
        if nested is not None:
            return nested

    available = [f.name for f in dir_path.iterdir()][:15]
    raise TCRsiftValidationError(
        f"No canonical VDJdb data file found in directory: {dir_path}",
        hint=(
            f"Expected one of {list(_VDJDB_CANONICAL_FILENAMES)} or relational "
            f"`chains.tsv.gz` + `records.tsv.gz`. Available entries: {available}. "
            "Re-run `tcrsift data download --db vdjdb` to refresh, "
            "or pass the path to your VDJdb file directly with --vdjdb."
        ),
    )
