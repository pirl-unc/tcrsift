# Harmonized Public Benchmark Reanalysis Methods

This document records the exact software versions, harmonized `datacache` layout, external comparator environment, commands, and validation audit used to re-run all public TCRsift validation suites on one unified codebase.

## 1. Software and Reference Snapshot

- **TCRsift**: `v3.45.0` (abundance-weighted zero-parameter PRISM chain exclusivity `chain_exclusivity = min(w_ab/w_a, w_ab/w_b)` and ten primary-source-verified published tumor-reactive signatures; benchmark runs executed identically on `HEAD` prior to the version string bump from `3.44.14` to `3.45.0`).
- **VDJdb**: `vdjdb-2026-11-06` (`280,894` total TRB rows, `200,180` paired αβ entries; `14,008` *Mus musculus* TRB rows, `9,647` paired αβ entries), downloaded via `tcrsift data download --db vdjdb --force`.
- **IMGT Germline References**: human (`imgt_trav_vregion`, `imgt_trbv_vregion`, `imgt_traj_jregion`, `imgt_trbj_jregion`) and mouse (`imgt_*_mouse` V, J, and L-PART1+L-PART2 leaders), cached via `tcrsift data download --group germline --group germline_mouse`.
- **IEDB / CEDAR**: cached in `~/.cache/tcrsift/{iedb,iedb_epitope,cedar}`.

## 2. Harmonized Cohort Tracking via `datacache`

All 15 distinct public single-cell TCR + GEX validation cohorts (spanning 16 biological contrasts across 5 benchmark suites) are registered and tracked in a single `datacache`-managed directory (`benchmarks/cohorts.py`):

- **Default root**: `datacache.get_data_dir("tcrsift_benchmarks")` (macOS: `~/Library/Caches/tcrsift_benchmarks`; Linux: `$XDG_CACHE_HOME/tcrsift_benchmarks`; override via `TCRSIFT_BENCHMARK_CACHE_DIR`).
- **Directory layout**:
  - `raw/<suite>/`: links to cached raw GEO / Zenodo / 10x deposits (`public_til`, `public_blood_cd4`, `public_infectious`, `public_mouse`, `public_trm_blood`) with zero file duplication.
  - `runs/<suite>/`: `tcrsift prioritize` working outputs keyed by installed version (`prioritization.json`).
  - `harmonized/`:
    - `cohorts.csv` and `cohorts_manifest.json` — 15-cohort metadata catalog (species, tissue, lineage, biological regime, antigen class, ground-truth tier, accession, PMID, circularity notes, and live cache status).
    - `signature_aurocs.csv` — unified long-form AUROC table across all 6 evaluation suites.
    - `labelled_clones.csv.gz` — harmonized clone-level ground-truth table across labeled TIL cohorts.
    - `tcrsift_benchmarks.db` — indexed SQLite database built via `datacache.db_from_dataframes_with_absolute_path` (`cohorts`, `signature_aurocs`, `labelled_clones`, `head_to_head_prioritize`).

Inspect or rebuild the harmonized store at any time:

```bash
python benchmarks/cohorts.py status
python benchmarks/cohorts.py sync
```

## 3. Unified Temporary Comparator Environment

All nine external head-to-head comparators were installed alongside editable `tcrsift` in a single isolated Python 3.11 environment (`/tmp/tcrsift-bench-env`) using `benchmarks/setup_bench_env.sh`:

```bash
bash benchmarks/setup_bench_env.sh /tmp/tcrsift-bench-env
```

Exact comparator versions verified in `/tmp/tcrsift-bench-env`:

| Tool | Version | Role |
| --- | --- | --- |
| `tcrsift` | `3.44.14` (editable `HEAD`) | Evaluated software |
| `stitchr` / `thimble` | `1.3.1` (`HUMAN` + `MOUSE` IMGT via `stitchrdl`) | Full-length TCR construct assembly |
| `dnachisel` | `3.2.16` | Codon optimization & synthesis hazard clearance |
| `scirpy` | `0.22.5` | Held-out VDJdb exact & Levenshtein-1 matching |
| `tcrdist3` + `parasail-python` | `0.3` (`1.3.4`) | Paired αβ & TRB-only TCRdist matching |
| `muon` | `0.1.9` | DSB pMHC multimer denoising |
| `olga` | `1.3.0` | Exact V(D)J recombination `Pgen` |
| `sonnia` (`Sonia`) + `torch` | `0.4.0` (`2.15.0`) | Post-selection `Ppost` |
| `scanpy` | `1.11.5` | `sc.tl.score_genes` & composite top-K baseline |
| `pyucell` | `0.8.0` | Mann-Whitney UCell gene-set scoring |

**macOS OpenMP note:** When conda `llvm-openmp` (`parasail-python` / `openblas`) and PyTorch's bundled `libomp.dylib` coexist in the same macOS arm64 process, `Sonia` inference requires `KERAS_BACKEND=torch KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` (wired automatically in `benchmarks/run_all.py`).

## 4. End-to-End Execution Commands

Every suite was re-run from raw cached inputs against the current codebase (replacing all historical `v3.40.1` and `v3.43.1` archives) via the single orchestrator:

```bash
python benchmarks/run_all.py --bench-env /tmp/tcrsift-bench-env --figures
```

Specifically, this executes:
1. `benchmarks/public_til/run.py` (Meng, Chiffelle, Caushi, Eberhardt, Pulliam)
2. `benchmarks/public_blood_cd4/run.py` (Pulliam blood, Chiffelle T0/T30 ACT, Veatch CD4, Oh bladder CD4)
3. `benchmarks/public_infectious/run.py` (10x Donors 1–2, Minervina longitudinal SARS-CoV-2, Fischer 16 h Spike restimulation)
4. `benchmarks/public_mouse/run.py` (MC38 multi-organ, Kasmani NOD islet/spleen, Khatun LCMV GP66 CD4)
5. `benchmarks/prism_evaluation/run_all_cohorts.py --force` + `run_trm_and_blood_cohorts.py` (16-contrast × 21-signature & abundance-weighted PRISM evaluation including Boland colon TRM/UC and Ramaswamy MIS-C blood)
6. `benchmarks/head_to_head/run.py --stage all` (all 6 external comparator stages in `/tmp/tcrsift-bench-env`)
7. `benchmarks/cohorts.py sync` (updates `datacache` harmonized CSV/JSON/SQLite catalog)
8. All six benchmark figure generators in `scripts/figures/` followed by `scripts/technical_report/build_all.py` (Technical Report SVG, ~300 DPI PNG, PDF, and DOCX builds) and `preprint/build_preprint.py` (frozen XeLaTeX preprint PDFs).

## 5. Audit of Differences vs. Historical `v3.40.1` / `v3.43.1` Archives

- **Clone-level AUROC stability**: Every cohort AUROC across `public_til`, `public_blood_cd4`, `public_infectious`, `public_mouse`, and `prism_evaluation` reproduced identically to 2–4 decimal places (e.g., Meng `TumorReactive` `0.81` vs. clone size `0.34`; Chiffelle `0.78` vs. `0.49`; Caushi `0.69` vs. `0.45`; Eberhardt `0.47` vs. `0.74`; Pulliam TIL `0.58` vs. `0.73`).
- **Chiffelle 200-slot shortlist gain**: `tcrsift prioritize --context solid-tumor` improved tested tumor-reactive recovery from `24 / 17` (`58.5%` tested precision) in `v3.40.1` to **`26 / 17` (`60.5%` tested precision)** on the current codebase (+2 validated TR positives, 0 added negatives).
- **Fischer 5′-truncated human construct assembly**: Preserved donor-VDJ polymorphic clones rose from `32/160` (`v3.43.1`) to **`92/160`** (with `160/160 = 100%` complete constructs vs. `stitchr` `135/160 = 84.4%` with `0` polymorphic clones preserved), reflecting Waves 4–5 germline/contig junction fixes.
- **Held-out VDJdb hygiene fix**: Removed the `if not heldout_*.exists()` cache guard in `benchmarks/public_infectious/run.py` so held-out VDJdb TSVs are always regenerated from the active `vdjdb` release rather than silently reusing an older cached snapshot.
- **Candidate future cohort (Cohort #16)**: Kehl et al. (*Cancer Cell*, Aug 2026; PMID `42575099`; DOI `10.1016/j.ccell.2026.07.011`; bioRxiv `10.1101/2025.08.07.668919`) characterizes bone marrow "latent effector" tumor-reactive T cells in multiple myeloma and AML (`TFiT` classifier). Once its single-cell RNA/VDJ Zenodo deposit is integrated, it slots directly into `benchmarks/cohorts.py` as a hematopoietic `latent_effector` regime benchmark.
