#!/usr/bin/env python3
"""Harmonized public benchmark cohort registry backed by ``datacache``.

Tracks all 15 distinct public human and mouse single-cell TCR + GEX validation
cohorts (spanning 16 biological contrasts across 5 benchmark suites) in one
simple, inspectable location managed via ``datacache``:

    <datacache_dir>/
      raw/
        public_til/           # Meng, Chiffelle, Caushi, Eberhardt, Pulliam
        public_blood_cd4/     # Pulliam blood, Chiffelle T0/T30, Veatch, Oh
        public_infectious/    # 10x Donors 1-2, Minervina, Fischer
        public_mouse/         # MC38, Kasmani, Khatun
        public_trm_blood/     # Boland colon TRM/UC, Ramaswamy MIS-C
      runs/                   # tcrsift prioritize working outputs per suite
      harmonized/
        cohorts.csv           # 15-dataset harmonized metadata catalog
        cohorts_manifest.json # versions, provenance, and cache verification
        signature_aurocs.csv  # unified clone-level AUROC table across all suites
        labelled_clones.csv.gz# harmonized clone-level ground-truth tables
        tcrsift_benchmarks.db # SQLite database built via datacache.db_from_dataframes

Usage:
    python benchmarks/cohorts.py status
    python benchmarks/cohorts.py sync
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import datacache
import pandas as pd

BENCH_ROOT = Path(__file__).resolve().parent
REPO_ROOT = BENCH_ROOT.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

LEGACY_RAW_ROOT = Path.home() / ".cache" / "tcrsift" / "benchmarks"
DATACACHE_SUBDIR = "tcrsift_benchmarks"


@dataclass(frozen=True)
class CohortSpec:
    """Harmonized metadata descriptor for a public scTCR + scRNA validation cohort."""

    cohort_id: str
    suite: str
    study: str
    year: int
    pmid: str
    accession: str
    species: str
    tissue: str
    lineage: str
    regime: str
    antigen_class: str
    ground_truth_tier: int
    positive_label: str
    negative_label: str
    raw_subpath: str
    circularity_note: str = ""


COHORT_SPECS: tuple[CohortSpec, ...] = (
    CohortSpec(
        cohort_id="meng_2023_pdac",
        suite="public_til",
        study="Meng et al., Sci Transl Med 2023",
        year=2023,
        pmid="37992152",
        accession="GSE254250",
        species="human",
        tissue="PDAC TIL",
        lineage="CD8",
        regime="chronic_solid_tumor",
        antigen_class="tumor_neoantigen",
        ground_truth_tier=1,
        positive_label="Autologous tumor-reactive (TR)",
        negative_label="Tested non-reactive (NTR)",
        raw_subpath="public_til/meng",
    ),
    CohortSpec(
        cohort_id="chiffelle_2024_melanoma",
        suite="public_til",
        study="Chiffelle et al., Immunity 2024",
        year=2024,
        pmid="39321802",
        accession="GSE222448",
        species="human",
        tissue="Melanoma TIL (T0 & T30 ACT)",
        lineage="CD8",
        regime="chronic_solid_tumor",
        antigen_class="tumor_neoantigen",
        ground_truth_tier=1,
        positive_label="Autologous melanoma-reactive (TR)",
        negative_label="Tested non-reactive (NTR)",
        raw_subpath="public_til/chiffelle",
    ),
    CohortSpec(
        cohort_id="caushi_2021_nsclc",
        suite="public_til",
        study="Caushi et al., Nature 2021",
        year=2021,
        pmid="34290408",
        accession="GSE176021",
        species="human",
        tissue="NSCLC TIL, LN & normal lung",
        lineage="CD8",
        regime="chronic_solid_tumor",
        antigen_class="tumor_neoantigen",
        ground_truth_tier=1,
        positive_label="MANAFEST neoantigen (MANA)",
        negative_label="MANAFEST Flu/EBV/CMV (viral)",
        raw_subpath="public_til/caushi",
        circularity_note="MANAscore 3-gene model was derived on Caushi 2021",
    ),
    CohortSpec(
        cohort_id="veatch_2022_melanoma_cd4",
        suite="public_blood_cd4",
        study="Veatch et al., Cancer Cell 2022",
        year=2022,
        pmid="35413271",
        accession="GSE198265",
        species="human",
        tissue="Melanoma CD4 TIL",
        lineage="CD4",
        regime="chronic_solid_tumor",
        antigen_class="tumor_neoantigen",
        ground_truth_tier=1,
        positive_label="Cloned neoantigen-reactive CD4",
        negative_label="Melanoma self-antigen / untested CD4 & Tregs",
        raw_subpath="public_blood_cd4/veatch",
        circularity_note="397-gene targeted BD Rhapsody mRNA panel",
    ),
    CohortSpec(
        cohort_id="eberhardt_2021_hpv_hnscc",
        suite="public_til",
        study="Eberhardt et al., Nature 2021",
        year=2021,
        pmid="34471285",
        accession="GSE180268",
        species="human",
        tissue="HPV+ HNSCC primary & LN TIL",
        lineage="CD8",
        regime="oncovirus_til",
        antigen_class="oncovirus",
        ground_truth_tier=2,
        positive_label="HLA-A*01:01 HPV16 E2 tetramer+",
        negative_label="Unlabeled >=2-cell bulk PD-1+ TIL",
        raw_subpath="public_til/eberhardt",
        circularity_note="No tested negative clones",
    ),
    CohortSpec(
        cohort_id="pulliam_2024_mcc",
        suite="public_til",
        study="Pulliam et al., Cell Rep Med 2024",
        year=2024,
        pmid="38340723",
        accession="GSE227708",
        species="human",
        tissue="Merkel cell carcinoma tumor & blood",
        lineage="CD8",
        regime="oncovirus_til",
        antigen_class="oncovirus",
        ground_truth_tier=2,
        positive_label="MCPyV T-antigen pMHC multimer+",
        negative_label="CMV/EBV/Flu (blood) or unlabeled TIL (tumor)",
        raw_subpath="public_til/pulliam",
    ),
    CohortSpec(
        cohort_id="tenx_healthy_blood",
        suite="public_infectious",
        study="10x Genomics 50-Dextramer Donors 1-2",
        year=2019,
        pmid="",
        accession="10x-Donors-1-2",
        species="human",
        tissue="Resting healthy PBMC",
        lineage="CD8",
        regime="resting_blood",
        antigen_class="vaccine_pathogen",
        ground_truth_tier=2,
        positive_label="Influenza/EBV/CMV memory dextramer+",
        negative_label="Naive MART-1 dextramer+ & 6 NC multimers",
        raw_subpath="public_infectious/tenx_dextramer",
        circularity_note="10x study held out of VDJdb for annotation checks",
    ),
    CohortSpec(
        cohort_id="minervina_2022_sarscov2",
        suite="public_infectious",
        study="Minervina et al., Nat Immunol 2022",
        year=2022,
        pmid="35383307",
        accession="Zenodo:6232103",
        species="human",
        tissue="Longitudinal SARS-CoV-2 PBMC",
        lineage="CD8",
        regime="acute_blood_stim",
        antigen_class="vaccine_pathogen",
        ground_truth_tier=2,
        positive_label="Acute post-dose-2 SARS-CoV-2 dextramer+",
        negative_label="Convalescent SARS-CoV-2 dextramer+",
        raw_subpath="public_infectious/minervina_2022_covid_flu",
        circularity_note="PMID:35383307 held out of VDJdb for annotation checks",
    ),
    CohortSpec(
        cohort_id="kasmani_2022_nod_islet",
        suite="public_mouse",
        study="Kasmani et al., Life Sci Alliance 2022",
        year=2022,
        pmid="35667687",
        accession="GSE200608",
        species="mouse",
        tissue="NOD pancreatic islet & spleen",
        lineage="CD8",
        regime="chronic_nontumor_trm",
        antigen_class="autoimmune_self",
        ground_truth_tier=2,
        positive_label="Islet H-2Kd IGRP tetramer+",
        negative_label="Spleen IGRP tetramer+ & islet tetramer-",
        raw_subpath="public_mouse/kasmani",
        circularity_note="PMID:35667687 held out of VDJdb for annotation checks",
    ),
    CohortSpec(
        cohort_id="khatun_2021_lcmv_cd4",
        suite="public_mouse",
        study="Khatun et al., J Exp Med 2021",
        year=2021,
        pmid="33201171",
        accession="GSE158896",
        species="mouse",
        tissue="Acute LCMV spleen CD4",
        lineage="CD4",
        regime="acute_blood_stim",
        antigen_class="vaccine_pathogen",
        ground_truth_tier=2,
        positive_label="I-Ab GP66-77 tetramer+ CD44hi",
        negative_label="Th1 vs Tfh clonal state & cross-mouse sharing",
        raw_subpath="public_mouse/khatun",
    ),
    CohortSpec(
        cohort_id="fischer_2021_spike_16h",
        suite="public_infectious",
        study="Fischer et al., Nat Commun 2021",
        year=2021,
        pmid="34301934",
        accession="GSE171037",
        species="human",
        tissue="COVID-19 PBMC (16h Spike restim)",
        lineage="CD8+CD4",
        regime="acute_blood_stim",
        antigen_class="vaccine_pathogen",
        ground_truth_tier=3,
        positive_label="16h Spike peptide-stimulated well",
        negative_label="Paired unstimulated control well",
        raw_subpath="public_infectious/fischer_2021_covid",
    ),
    CohortSpec(
        cohort_id="oh_2020_bladder_cd4",
        suite="public_blood_cd4",
        study="Oh et al., Cell 2020",
        year=2020,
        pmid="32497499",
        accession="GSE149652",
        species="human",
        tissue="Bladder tumor & normal CD4",
        lineage="CD4",
        regime="cd4_treg_control",
        antigen_class="unassigned_state",
        ground_truth_tier=4,
        positive_label="Author cytotoxic/CXCL13 effector CD4 states",
        negative_label="Author CD4IL2RAHI Treg & CD4CM/TH17 states",
        raw_subpath="public_blood_cd4/oh",
        circularity_note="State proxy; 88.5% CD4 transcript dropout in FACS-sorted CD4",
    ),
    CohortSpec(
        cohort_id="mc38_2021_multiorgan",
        suite="public_mouse",
        study="MC38 Syngeneic Multi-Organ",
        year=2021,
        pmid="",
        accession="GSE168944",
        species="mouse",
        tissue="MC38 tumor, blood, dLN & spleen",
        lineage="CD8",
        regime="chronic_solid_tumor",
        antigen_class="unassigned_state",
        ground_truth_tier=4,
        positive_label="Tumor-exclusive expanded clones (>=5 cells)",
        negative_label="Lymphoid-shared non-enriched clones",
        raw_subpath="public_mouse/mc38",
        circularity_note="Compartment-enrichment proxy",
    ),
    CohortSpec(
        cohort_id="boland_2020_colon_trm",
        suite="public_trm_blood",
        study="Boland et al., Sci Immunol 2020",
        year=2020,
        pmid="32948673",
        accession="GSE125527",
        species="human",
        tissue="Rectal colon TRM & matched PBMC (HC & UC)",
        lineage="CD8",
        regime="chronic_nontumor_trm",
        antigen_class="autoimmune_self",
        ground_truth_tier=4,
        positive_label="Colon TRM (and UC inflamed vs healthy TRM)",
        negative_label="Matched blood PBMC (and healthy colon TRM)",
        raw_subpath="public_trm_blood/boland_gse125527",
        circularity_note="Non-malignant TRM / autoimmune specificity control",
    ),
    CohortSpec(
        cohort_id="ramaswamy_2021_misc_blood",
        suite="public_trm_blood",
        study="Ramaswamy et al., Immunity 2021",
        year=2021,
        pmid="33891889",
        accession="GSE166489",
        species="human",
        tissue="Pediatric SARS-CoV-2 MIS-C PBMC",
        lineage="CD8",
        regime="acute_blood_stim",
        antigen_class="vaccine_pathogen",
        ground_truth_tier=4,
        positive_label="Acute hyperinflammatory MIS-C blood",
        negative_label="Recovered & healthy pediatric PBMC",
        raw_subpath="public_trm_blood/ramaswamy_gse166489",
        circularity_note="Acute non-tumor blood control",
    ),
)

SUITES: tuple[str, ...] = (
    "public_til",
    "public_blood_cd4",
    "public_infectious",
    "public_mouse",
    "public_trm_blood",
)


def benchmark_cache_root(cache_dir: Path | str | None = None) -> Path:
    """Resolve the single harmonized benchmark root via ``datacache``.

    Resolution order:
    1. Explicit ``cache_dir`` argument
    2. ``TCRSIFT_BENCHMARK_CACHE_DIR`` environment variable
    3. ``datacache.get_data_dir("tcrsift_benchmarks")``
    """
    if cache_dir is not None:
        root = Path(cache_dir).expanduser()
    elif os.environ.get("TCRSIFT_BENCHMARK_CACHE_DIR"):
        root = Path(os.environ["TCRSIFT_BENCHMARK_CACHE_DIR"]).expanduser()
    else:
        root = Path(datacache.get_data_dir(DATACACHE_SUBDIR))
    root.mkdir(parents=True, exist_ok=True)
    return root


def ensure_raw_suite_links(cache_dir: Path | str | None = None) -> Path:
    """Ensure ``<datacache_root>/raw/<suite>`` resolves to cached public datasets.

    If raw downloads already exist under ``~/.cache/tcrsift/benchmarks/<suite>``,
    links them into the ``datacache`` directory with zero data duplication.
    """
    root = benchmark_cache_root(cache_dir)
    raw_root = root / "raw"
    raw_root.mkdir(parents=True, exist_ok=True)
    for suite in SUITES:
        dst = raw_root / suite
        legacy = LEGACY_RAW_ROOT / suite
        if not dst.exists() and not dst.is_symlink() and legacy.exists():
            dst.symlink_to(legacy)
    return raw_root


def suite_data_dir(suite: str, cache_dir: Path | str | None = None) -> Path:
    """Return the harmonized raw data directory for ``suite`` via ``datacache``."""
    raw_root = ensure_raw_suite_links(cache_dir)
    path = raw_root / suite
    if not path.exists():
        path.mkdir(parents=True, exist_ok=True)
    return path


def suite_work_dir(suite: str, cache_dir: Path | str | None = None) -> Path:
    """Return the harmonized working output directory for ``suite`` via ``datacache``."""
    root = benchmark_cache_root(cache_dir)
    path = root / "runs" / suite
    path.mkdir(parents=True, exist_ok=True)
    return path


def cohort_catalog_df(cache_dir: Path | str | None = None) -> pd.DataFrame:
    """Return the 15-cohort harmonized catalog with live cache availability."""
    raw_root = ensure_raw_suite_links(cache_dir)
    rows = []
    for spec in COHORT_SPECS:
        d = asdict(spec)
        raw_path = raw_root / spec.raw_subpath
        d["raw_path"] = str(raw_path)
        d["raw_present"] = raw_path.exists() and any(raw_path.iterdir())
        rows.append(d)
    return pd.DataFrame(rows)


def _load_labelled_clones_harmonized() -> pd.DataFrame:
    """Collect and harmonize per-clone ground-truth tables emitted by benchmark suites."""
    frames: list[pd.DataFrame] = []
    til_dir = BENCH_ROOT / "public_til" / "results"
    mapping = [
        ("meng_2023_pdac", til_dir / "meng_labelled_clones.csv"),
        ("chiffelle_2024_melanoma", til_dir / "chiffelle_labelled_clones.csv"),
        ("caushi_2021_nsclc", til_dir / "caushi_labelled_clones.csv"),
        ("eberhardt_2021_hpv_hnscc", til_dir / "eberhardt_labelled_clones.csv"),
        ("pulliam_2024_mcc", til_dir / "pulliam_labelled_clones.csv"),
    ]
    spec_by_id = {s.cohort_id: s for s in COHORT_SPECS}
    for cohort_id, csv_path in mapping:
        if not csv_path.exists():
            continue
        df = pd.read_csv(csv_path)
        spec = spec_by_id[cohort_id]
        out = pd.DataFrame(
            {
                "cohort_id": cohort_id,
                "suite": spec.suite,
                "species": spec.species,
                "regime": spec.regime,
                "antigen_class": spec.antigen_class,
                "ground_truth_tier": spec.ground_truth_tier,
                "donor": df["donor"].astype(str) if "donor" in df.columns else "",
                "clonotype_key": (
                    df["CDR3_beta"].astype(str)
                    if "CDR3_beta" in df.columns
                    else df["CDR3ab"].astype(str)
                    if "CDR3ab" in df.columns
                    else df.iloc[:, 0].astype(str)
                ),
                "n_cells": (
                    pd.to_numeric(df["cell_count"], errors="coerce")
                    if "cell_count" in df.columns
                    else pd.to_numeric(df.get("n_cells", pd.Series(dtype=float)), errors="coerce")
                ),
                "label": df["label"].astype(str) if "label" in df.columns else "",
                "tumor_reactive_pct": (
                    pd.to_numeric(df["signature_TumorReactive_percentile_max"], errors="coerce")
                    if "signature_TumorReactive_percentile_max" in df.columns
                    else float("nan")
                ),
                "size_percentile": (
                    pd.to_numeric(df["size_percentile"], errors="coerce")
                    if "size_percentile" in df.columns
                    else float("nan")
                ),
            }
        )
        frames.append(out)
    if not frames:
        return pd.DataFrame(
            columns=[
                "cohort_id",
                "suite",
                "species",
                "regime",
                "antigen_class",
                "ground_truth_tier",
                "donor",
                "clonotype_key",
                "n_cells",
                "label",
                "tumor_reactive_pct",
                "size_percentile",
            ]
        )
    return pd.concat(frames, ignore_index=True)


def _load_harmonized_aurocs() -> pd.DataFrame:
    """Combine AUROC tables across all benchmark suites into one uniform schema."""
    rows: list[pd.DataFrame] = []
    sources = [
        ("public_til", BENCH_ROOT / "public_til" / "results" / "signature_auroc.csv"),
        ("public_blood_cd4", BENCH_ROOT / "public_blood_cd4" / "results" / "auroc_blood_cd4.csv"),
        ("public_infectious", BENCH_ROOT / "public_infectious" / "results" / "blood_signature_auroc.csv"),
        ("public_mouse", BENCH_ROOT / "public_mouse" / "results" / "auroc_mouse.csv"),
        ("prism_evaluation", BENCH_ROOT / "prism_evaluation" / "results" / "all_cohorts_signature_prism_auroc.csv"),
        ("prism_evaluation_trm_blood", BENCH_ROOT / "prism_evaluation" / "results" / "trm_and_blood_cohorts_auroc.csv"),
    ]
    for suite_name, path in sources:
        if not path.exists():
            continue
        df = pd.read_csv(path)
        norm = pd.DataFrame(
            {
                "source_suite": suite_name,
                "cohort": (
                    df["cohort"].astype(str)
                    if "cohort" in df.columns
                    else df["dataset"].astype(str)
                    if "dataset" in df.columns
                    else suite_name
                ),
                "contrast": (
                    df["comparison"].astype(str)
                    if "comparison" in df.columns
                    else df["contrast"].astype(str)
                    if "contrast" in df.columns
                    else df["run"].astype(str)
                    if "run" in df.columns
                    else "default"
                ),
                "signature": (
                    df["signature"].astype(str)
                    if "signature" in df.columns
                    else df["method"].astype(str)
                    if "method" in df.columns
                    else ""
                ),
                "auroc": (
                    pd.to_numeric(df["auroc"], errors="coerce")
                    if "auroc" in df.columns
                    else pd.to_numeric(df.get("auroc_raw", pd.Series(dtype=float)), errors="coerce")
                ),
                "auroc_prism_weighted": (
                    pd.to_numeric(df["auroc_prism_weighted"], errors="coerce")
                    if "auroc_prism_weighted" in df.columns
                    else float("nan")
                ),
                "n_pos": pd.to_numeric(df["n_pos"], errors="coerce") if "n_pos" in df.columns else float("nan"),
                "n_neg": pd.to_numeric(df["n_neg"], errors="coerce") if "n_neg" in df.columns else float("nan"),
            }
        )
        rows.append(norm)
    if not rows:
        return pd.DataFrame(
            columns=[
                "source_suite",
                "cohort",
                "contrast",
                "signature",
                "auroc",
                "auroc_prism_weighted",
                "n_pos",
                "n_neg",
            ]
        )
    return pd.concat(rows, ignore_index=True)


def sync_harmonized_store(cache_dir: Path | str | None = None) -> Path:
    """Build harmonized CSV/JSON/SQLite benchmark catalog in ``datacache``."""
    from tcrsift import __version__

    root = benchmark_cache_root(cache_dir)
    ensure_raw_suite_links(root)
    harm_dir = root / "harmonized"
    harm_dir.mkdir(parents=True, exist_ok=True)

    cohorts_df = cohort_catalog_df(root)
    aurocs_df = _load_harmonized_aurocs()
    clones_df = _load_labelled_clones_harmonized()

    h2h_prio_path = BENCH_ROOT / "head_to_head" / "results" / "h2h_prioritize_baselines.csv"
    h2h_prio_df = pd.read_csv(h2h_prio_path) if h2h_prio_path.exists() else pd.DataFrame()

    cohorts_df.to_csv(harm_dir / "cohorts.csv", index=False)
    aurocs_df.to_csv(harm_dir / "signature_aurocs.csv", index=False)
    clones_df.to_csv(harm_dir / "labelled_clones.csv.gz", index=False, compression="gzip")

    suite_versions: dict[str, str] = {}
    for suite_dir in (
        "public_til",
        "public_blood_cd4",
        "public_infectious",
        "public_mouse",
        "head_to_head",
    ):
        sp = BENCH_ROOT / suite_dir / "results" / "summary.json"
        if sp.exists():
            obj = json.loads(sp.read_text())
            suite_versions[suite_dir] = str(obj.get("tcrsift_version", "unknown"))

    manifest = {
        "schema_version": 1,
        "synced_at_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "tcrsift_version": __version__,
        "datacache_root": str(root),
        "n_cohorts": int(len(cohorts_df)),
        "n_cohorts_cached": int(cohorts_df["raw_present"].sum()),
        "n_auroc_rows": int(len(aurocs_df)),
        "n_labelled_clones": int(len(clones_df)),
        "suite_versions": suite_versions,
        "cohorts": cohorts_df.to_dict(orient="records"),
    }
    (harm_dir / "cohorts_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    # Build a single queryable SQLite database via datacache.db_from_dataframes
    db_path = harm_dir / "tcrsift_benchmarks.db"
    if db_path.exists():
        db_path.unlink()
    tables: dict[str, pd.DataFrame] = {
        "cohorts": cohorts_df.assign(raw_present=cohorts_df["raw_present"].astype(int)),
        "signature_aurocs": aurocs_df,
        "labelled_clones": clones_df,
    }
    if not h2h_prio_df.empty:
        tables["head_to_head_prioritize"] = h2h_prio_df
    datacache.db_from_dataframes_with_absolute_path(
        db_path=str(db_path),
        table_names_to_dataframes=tables,
        table_names_to_indices={
            "cohorts": [("cohort_id",), ("suite",), ("regime",), ("antigen_class",)],
            "signature_aurocs": [("source_suite",), ("cohort",), ("signature",)],
            "labelled_clones": [("cohort_id",), ("donor",), ("label",)],
        },
        overwrite=True,
    )
    return harm_dir


def main() -> None:
    parser = argparse.ArgumentParser(description="Harmonized tcrsift benchmark registry via datacache.")
    parser.add_argument("command", choices=("status", "sync"), default="status", nargs="?")
    parser.add_argument("--cache-dir", type=Path, default=None)
    args = parser.parse_args()

    if args.command == "sync":
        harm_dir = sync_harmonized_store(args.cache_dir)
        manifest = json.loads((harm_dir / "cohorts_manifest.json").read_text())
        print(
            f"Synced {manifest['n_cohorts_cached']}/{manifest['n_cohorts']} cohorts, "
            f"{manifest['n_auroc_rows']} AUROC rows, "
            f"{manifest['n_labelled_clones']} labelled clones -> {harm_dir}"
        )
        print("Suite versions:", json.dumps(manifest["suite_versions"], indent=2))
    else:
        root = benchmark_cache_root(args.cache_dir)
        df = cohort_catalog_df(root)
        print(f"datacache benchmark root: {root}")
        print(df[["cohort_id", "suite", "species", "regime", "antigen_class", "ground_truth_tier", "raw_present"]].to_string(index=False))


if __name__ == "__main__":
    main()
