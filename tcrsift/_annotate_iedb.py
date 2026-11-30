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
"""IEDB and CEDAR database loaders and epitope-override helpers for
:mod:`tcrsift.annotate`."""

from __future__ import annotations

import csv
import gzip
import logging
from pathlib import Path

import pandas as pd

from ._annotate_taxonomy import _flag_viral, canonicalize_species
from .validation import TCRsiftValidationError

logger = logging.getLogger("tcrsift.annotate")


def load_iedb(
    path: str | Path,
    epitope_path: str | Path | None = None,
) -> pd.DataFrame:
    """
    Load IEDB TCR database.

    Handles two on-disk shapes:

    1. The current `receptor_full_v3.zip` export (cached as
       ``tcr_full_v3.csv``): comma-separated with a two-row hierarchical
       header — top row is the section (``Receptor``/``Epitope``/
       ``Assay``/``Chain 1``/``Chain 2``…), second row is the field
       (e.g. ``CDR3 Curated``, ``Source Organism``).
    2. Older flat-TSV exports kept around for compatibility.

    The format is sniffed from the first byte of the file rather than
    the extension, so a user-supplied path is treated correctly
    regardless of suffix.

    Parameters
    ----------
    path : str or Path
        Path to IEDB receptor file (v3 CSV or legacy flat TSV).
    epitope_path : str or Path, optional
        Path to the IEDB epitope-level CSV
        (``epitope_full_v3.csv`` — companion to the receptor file,
        cached by ``tcrsift data download --db iedb_epitope``).
        When provided, the receptor file's ``antigen_gene`` / ``species``
        fields are overridden with the epitope table's values
        wherever the epitope table has them. Empirically, the
        epitope-table names are shorter and more publication-canonical
        (e.g. ``Protein Tax-1`` vs the receptor file's
        ``transcriptional activator Tax``), which reduces downstream
        synonym sprawl (#54).

    Returns
    -------
    pd.DataFrame
        IEDB entries with standardized columns (``cdr3_alpha``,
        ``cdr3_beta``, ``epitope``, ``antigen_gene``, ``species``,
        ``mhc_allele``, ``is_viral``, ``database``).
    """
    path = Path(path)
    logger.info(f"Loading IEDB from {path}")

    if _looks_like_iedb_v3(path):
        df = _load_iedb_v3(path)
    else:
        df = _load_iedb_legacy_tsv(path)

    if epitope_path is not None:
        df = _apply_iedb_epitope_overrides(df, Path(epitope_path))

    df["database"] = "IEDB"
    df["is_viral"] = _flag_viral(df)

    logger.info(f"Loaded {len(df)} IEDB entries ({df['is_viral'].sum()} viral)")
    return df


def _looks_like_iedb_v3(path: Path) -> bool:
    """Detect the v3 hierarchical-header CSV by sniffing the first line.

    Handles gzip-compressed ``.csv.gz``, UTF-8 BOM, and CSV-quoted headers
    (e.g. ``"Receptor","Receptor",...``) (#435). Anything else (notably the
    older flat TSV) falls through to the legacy loader.
    """
    try:
        with open(path, "rb") as fb:
            magic = fb.read(2)
        if magic == b"\x1f\x8b":
            with gzip.open(path, "rt", encoding="utf-8-sig") as f:
                first = f.readline()
        else:
            with open(path, encoding="utf-8-sig") as f:
                first = f.readline()
    except (OSError, UnicodeDecodeError, EOFError):
        return False
    if not first:
        return False
    row = next(csv.reader([first]), [])
    return len(row) >= 2 and row[0].strip() == "Receptor" and row[1].strip() == "Receptor"


def _infer_iedb_host_species(
    host_name: pd.Series, host_iri: pd.Series, mhc_allele: pd.Series
) -> pd.Series:
    """Infer TCR host species on IEDB/CEDAR v3 exports from Host Name, Host IRI, or MHC."""
    known_hosts = {"Homo sapiens", "Mus musculus", "Macaca mulatta", "Rattus norvegicus", "Pan troglodytes"}
    out = pd.Series([pd.NA] * len(host_name), index=host_name.index, dtype=object)
    for idx in out.index:
        hn = host_name.at[idx]
        if pd.notna(hn) and str(hn).strip():
            canon = canonicalize_species(hn)
            if canon in known_hosts:
                out.at[idx] = canon
                continue
        iri = str(host_iri.at[idx]).strip() if pd.notna(host_iri.at[idx]) else ""
        if iri:
            if "NCBITaxon_9606" in iri:
                out.at[idx] = "Homo sapiens"
                continue
            if "NCBITaxon_10090" in iri:
                out.at[idx] = "Mus musculus"
                continue
            if "NCBITaxon_9544" in iri:
                out.at[idx] = "Macaca mulatta"
                continue
            if "NCBITaxon_10116" in iri:
                out.at[idx] = "Rattus norvegicus"
                continue
        mhc = str(mhc_allele.at[idx]).strip().upper() if pd.notna(mhc_allele.at[idx]) else ""
        if mhc.startswith("HLA-"):
            out.at[idx] = "Homo sapiens"
            continue
        if mhc.startswith(("H2-", "H-2")):
            out.at[idx] = "Mus musculus"
            continue
        if mhc.startswith("MAMU-"):
            out.at[idx] = "Macaca mulatta"
            continue
        # IEDB inbred mouse strain IRIs (e.g. ONTIE_0000462 for C57BL/6) when MHC is absent.
        if "/ONTIE_" in iri:
            out.at[idx] = "Mus musculus"
            continue
        if pd.notna(hn) and str(hn).strip():
            out.at[idx] = canonicalize_species(hn)
    return out


_VALID_CDR3_ANCHOR_ENDS = frozenset({"F", "W", "C", "L", "Y"})


def _upgrade_iedb_cdr3_with_junction(
    cdr3: pd.Series, junction: pd.Series
) -> pd.Series:
    """Restore C...F/W anchors on IEDB v3 CDR3s when Curated/Calculated stripped them.

    Over half of IEDB v3 entries store anchorless core CDR3s (e.g. ``ASSIRSSYEQY``)
    in ``CDR3 Curated`` / ``CDR3 Calculated`` while storing the IMGT-anchored
    sequence (``CASSIRSSYEQYF``) in ``Junction Calculated``; CellRanger and VDJdb
    always emit IMGT-anchored ``C...F/W`` CDR3s. Upgrade to ``Junction Calculated``
    only when it is a valid IMGT junction (length 7..30, starts with ``C``, ends
    with a valid J-anchor residue ``F/W/C/L/Y``, and adds at most the two N/C
    anchor residues over a non-empty core ``cdr3`` so trailing J-framework
    ``FGXG`` tails are never grafted).
    """
    out = cdr3.astype(object).copy()
    for idx in out.index:
        c_val = out.at[idx]
        j_val = junction.at[idx] if idx in junction.index else pd.NA
        c_str = str(c_val).strip().upper() if pd.notna(c_val) else ""
        j_str = str(j_val).strip().upper() if pd.notna(j_val) else ""
        if c_str:
            out.at[idx] = c_str
        if (
            not j_str
            or not (7 <= len(j_str) <= 30)
            or not j_str.startswith("C")
            or j_str[-1] not in _VALID_CDR3_ANCHOR_ENDS
        ):
            continue
        if not c_str:
            out.at[idx] = j_str
        elif j_str in (f"C{c_str}{j_str[-1]}", f"C{c_str}", f"{c_str}{j_str[-1]}"):
            # Explicit N/C anchor-wrapping check restores stripped terminal F even
            # when the core CDR3 ends in Y/F/L/W/C (over half of human TRBJs) while
            # still refusing FGXG framework tails (#435).
            out.at[idx] = j_str
    return out


def _load_iedb_v3(path: Path) -> pd.DataFrame:
    raw = pd.read_csv(path, header=[0, 1], low_memory=False)

    # IEDB v3 puts the alpha chain in "Chain 1" and the beta chain in
    # "Chain 2" for alphabeta receptors. Drop gammadelta/construct
    # rows — they aren't matchable against αβ clonotypes.
    receptor_type = raw[("Receptor", "Type")] if ("Receptor", "Type") in raw.columns else None
    if receptor_type is not None:
        raw = raw[receptor_type == "alphabeta"].copy()

    def _pick_optional(col_section: str, *field_options: str) -> pd.Series | None:
        """Pull the first present (section, field) combo, else None."""
        for field in field_options:
            key = (col_section, field)
            if key in raw.columns:
                return raw[key]
        return None

    def _pick(col_section: str, *field_options: str) -> pd.Series:
        """Pull the first present (section, field) combo, else all-NA Series."""
        found = _pick_optional(col_section, *field_options)
        if found is not None:
            return found
        return pd.Series([pd.NA] * len(raw), index=raw.index, dtype="object")

    def _coalesce(primary: pd.Series | None, fallback: pd.Series | None) -> pd.Series:
        if primary is None and fallback is None:
            return pd.Series([pd.NA] * len(raw), index=raw.index, dtype="object")
        if primary is None:
            return fallback
        if fallback is None:
            return primary
        return primary.combine_first(fallback)

    cdr3_alpha_raw = _coalesce(
        _pick_optional("Chain 1", "CDR3 Curated"),
        _pick_optional("Chain 1", "CDR3 Calculated"),
    )
    cdr3_beta_raw = _coalesce(
        _pick_optional("Chain 2", "CDR3 Curated"),
        _pick_optional("Chain 2", "CDR3 Calculated"),
    )
    cdr3_alpha = _upgrade_iedb_cdr3_with_junction(
        cdr3_alpha_raw, _pick("Chain 1", "Junction Calculated", "Junction Curated")
    )
    cdr3_beta = _upgrade_iedb_cdr3_with_junction(
        cdr3_beta_raw, _pick("Chain 2", "Junction Calculated", "Junction Curated")
    )
    v_alpha = _coalesce(
        _pick_optional("Chain 1", "Curated V Gene"),
        _pick_optional("Chain 1", "Calculated V Gene"),
    )
    v_beta = _coalesce(
        _pick_optional("Chain 2", "Curated V Gene"),
        _pick_optional("Chain 2", "Calculated V Gene"),
    )
    mhc_allele = _pick("Assay", "MHC Allele Names")
    host_name = _coalesce(
        _pick_optional("Host", "Name"),
        _pick_optional("Assay", "Host Name", "Host"),
    )
    host_iri = _coalesce(
        _pick_optional("Host", "IRI", "IEDB IRI"),
        _pick_optional("Assay", "Host IRI"),
    )
    host_species = _infer_iedb_host_species(
        host_name,
        host_iri,
        mhc_allele,
    )

    out = pd.DataFrame(
        {
            "cdr3_alpha": cdr3_alpha,
            "cdr3_beta": cdr3_beta,
            "v_alpha": v_alpha,
            "v_beta": v_beta,
            "epitope": _pick("Epitope", "Name"),
            "epitope_iri": _pick("Epitope", "IEDB IRI"),
            "antigen_gene": _pick("Epitope", "Source Molecule"),
            "species": _pick("Epitope", "Source Organism"),
            "host_species": host_species,
            "mhc_allele": mhc_allele,
            "reference": _pick("Reference", "IEDB IRI", "PMID"),
        }
    )
    # Drop rows with no CDR3 at all — they can't participate in matching.
    out = out[out["cdr3_alpha"].notna() | out["cdr3_beta"].notna()].reset_index(drop=True)
    return out


def _load_iedb_legacy_tsv(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", low_memory=False)

    column_mapping = {
        "Chain 2 CDR3 Curated": "cdr3_beta",
        "Chain 1 CDR3 Curated": "cdr3_alpha",
        "Epitope - Name": "epitope",
        "Epitope - Source Molecule Name": "antigen_gene",
        "Epitope - Source Organism Name": "species",
        "MHC Allele Names": "mhc_allele",
    }
    for old, new in column_mapping.items():
        if old in df.columns:
            df[new] = df[old]
    return df


def _normalize_iedb_iri(s: pd.Series) -> pd.Series:
    """Normalize IEDB epitope IRIs to a comparable form.

    The receptor file (``tcr_full_v3.csv``) emits ``https://`` IRIs;
    the epitope file (``epitope_full_v3.csv``) emits ``http://``.
    Same epitope, different scheme — the join needs them aligned.
    """
    return s.fillna("").astype(str).str.replace("https://", "http://", regex=False)


def load_iedb_epitope_lookup(path: str | Path) -> pd.DataFrame:
    """Load the IEDB epitope-level table as a (canonical) name lookup.

    The epitope file has hierarchical CSV headers like the receptor
    file. Returns a deduplicated frame indexed by normalized IRI with
    columns ``antigen_gene`` and ``species`` — the values the
    receptor-level loader should defer to when present.

    Parameters
    ----------
    path : str or Path
        Path to ``epitope_full_v3.csv``.

    Returns
    -------
    pd.DataFrame
        Indexed by ``epitope_iri`` (string, ``http://...`` form),
        columns ``antigen_gene`` and ``species``.
    """
    raw = pd.read_csv(path, header=[0, 1], low_memory=False)

    iri_col = ("Epitope ID", "IEDB IRI")
    sm_col = ("Epitope", "Source Molecule")
    so_col = ("Epitope", "Source Organism")
    for required in (iri_col, sm_col, so_col):
        if required not in raw.columns:
            raise TCRsiftValidationError(
                f"IEDB epitope file at {path} is missing required column {required}",
                hint="Expected the v3 epitope CSV with hierarchical headers.",
            )

    lookup = pd.DataFrame(
        {
            "iri": _normalize_iedb_iri(raw[iri_col]),
            "antigen_gene": raw[sm_col],
            "species": raw[so_col],
        }
    )
    # Multiple rows per IRI exist (one per Related Object); keep the
    # row that actually carries a Source Molecule value (sorting NaNs
    # last and dropping later duplicates).
    lookup = (
        lookup.sort_values("antigen_gene", na_position="last")
        .drop_duplicates("iri", keep="first")
        .set_index("iri")
    )
    return lookup


def _apply_iedb_epitope_overrides(
    receptor_df: pd.DataFrame, epitope_path: Path
) -> pd.DataFrame:
    """Override receptor antigen_gene/species with epitope-table values.

    Strategy: for each receptor row that has an ``epitope_iri``, look
    it up in the epitope table. If the epitope table has a non-null
    value for that field, use it; otherwise keep the receptor value.
    This catches the ~80K receptor rows where the epitope table's
    name is shorter/more canonical, and the ~200 receptor rows where
    the receptor was blank but the epitope table had data (#54).
    """
    if "epitope_iri" not in receptor_df.columns:
        logger.warning(
            "IEDB receptor frame has no epitope_iri column; skipping "
            "epitope-table override (epitope_path was provided but "
            "the receptor loader didn't capture IRIs)."
        )
        return receptor_df

    logger.info(f"Loading IEDB epitope table from {epitope_path}")
    lookup = load_iedb_epitope_lookup(epitope_path)

    df = receptor_df.copy()
    rec_iri = _normalize_iedb_iri(df["epitope_iri"])

    for field in ("antigen_gene", "species"):
        overrides = rec_iri.map(lookup[field])
        # Keep receptor value where the epitope table is NaN.
        df[field] = overrides.where(overrides.notna(), df[field])

    n_changed = (rec_iri.isin(lookup.index)).sum()
    logger.info(
        f"  Applied epitope-table overrides to {n_changed:,} receptor rows."
    )
    return df


def load_cedar(path: str | Path) -> pd.DataFrame:
    """
    Load the CEDAR TCR database.

    Handles two on-disk shapes, sniffed from the file's first line (not the
    extension):

    1. The **bulk** receptor export (``doc/receptor_full_v3.zip`` →
       ``tcr_full_v3.csv``, cached by ``tcrsift data download --db cedar``):
       comma-separated with the same v3 two-row hierarchical header as IEDB, so
       it is parsed by the shared :func:`_load_iedb_v3`.
    2. A **manual web-UI export** ``cedar.tsv`` — tab-separated, flat header with
       fields like ``cdr3_b_aa`` / ``epitope_sequence`` (the original supported
       shape; kept for back-compat).

    Parameters
    ----------
    path : str or Path
        Path to a CEDAR receptor file (bulk v3 CSV or manual flat TSV).

    Returns
    -------
    pd.DataFrame
        CEDAR entries with standardized columns (``cdr3_alpha``, ``cdr3_beta``,
        ``epitope``, ``antigen_gene``, ``species``, ``is_viral``, ``database``).
    """
    path = Path(path)
    logger.info(f"Loading CEDAR from {path}")

    if _looks_like_iedb_v3(path):
        # CEDAR's bulk export IS the IEDB v3 receptor schema (cancer-scoped).
        df = _load_iedb_v3(path)
    else:
        df = pd.read_csv(path, sep="\t", low_memory=False)
        # Standardize the manual web-export columns.
        column_mapping = {
            "cdr3_b_aa": "cdr3_beta",
            "cdr3_a_aa": "cdr3_alpha",
            "epitope_sequence": "epitope",
            "antigen_name": "antigen_gene",
            "organism": "species",
        }
        for old, new in column_mapping.items():
            if old in df.columns:
                df[new] = df[old]

    df["database"] = "CEDAR"
    df["is_viral"] = _flag_viral(df)

    logger.info(f"Loaded {len(df)} CEDAR entries ({df['is_viral'].sum()} viral)")
    return df
