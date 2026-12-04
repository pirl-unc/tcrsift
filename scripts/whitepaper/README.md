# TCRsift Whitepaper Figures & Build Manifest

All whitepaper deliverables are compiled from [`docs/whitepaper.md`](../../docs/whitepaper.md) into:
- [`docs/assets/whitepaper/tcrsift-whitepaper.pdf`](../../docs/assets/whitepaper/tcrsift-whitepaper.pdf)
- [`docs/assets/whitepaper/tcrsift-whitepaper.docx`](../../docs/assets/whitepaper/tcrsift-whitepaper.docx)
- High-resolution (~300 DPI) PNG copies of all 20 figures: [`docs/assets/whitepaper/figures/png/`](../../docs/assets/whitepaper/figures/png/) (exported via `python scripts/whitepaper/export_pngs.py`)

## One-command rebuild

```bash
python scripts/whitepaper/build_all.py
```

(Or rebuild only the PDF/DOCX from existing SVGs via `python scripts/build_whitepaper.py`.)

## Complete Figure Map

### Main Whitepaper Figures (shared with MkDocs pages — stored in `docs/assets/figures/`)

| Figure | Description | SVG Asset | Generator Script |
| --- | --- | --- | --- |
| **Figure 1** | Public benchmark data sources, biological conditions & antigen-labeling taxonomy (15 datasets) | `docs/assets/whitepaper/figures/public_datasets_ground_truth.svg` | `scripts/whitepaper/make_datasets_overview_figure.py` |
| **Figure 2** | 16-cohort × 21-signature published & PRISM AUROC heatmap (5 functional axes × 6 regimes) | `docs/assets/figures/signature_benchmark_16cohorts.svg` | `scripts/figures/make_signature_benchmark_16cohorts.py` |
| **Figure 3** | Fresh tumor-infiltrating CD8 AUROC across 5 cohorts | `docs/assets/figures/benchmark_auroc_by_dataset.svg` | `scripts/figures/make_benchmark_figures.py` |
| **Figure 4** | Chiffelle longitudinal pre- vs. post-ACT melanoma AUROC | `docs/assets/figures/blood_cd4_auroc_chiffelle_act.svg` | `scripts/figures/make_blood_cd4_benchmark_figures.py` |
| **Figure 5** | Kasmani mouse islet vs. spleen & within-islet Tet+/− | `docs/assets/figures/mouse_auroc_kasmani.svg` | `scripts/figures/make_mouse_benchmark_figures.py` |
| **Figure 6** | 10x healthy blood viral memory vs. naive MART-1 | `docs/assets/figures/benchmark_infectious_auroc_memory_vs_naive.svg` | `scripts/figures/make_infectious_benchmark_figures.py` |
| **Figures 7–11** | Simulated Methods teaching figures (mean null, size floor, subset cells, hypergeometric tail, round-robin) | `docs/assets/figures/{background_reference,background_floor,subset_cells,subset_probability,round_robin}.svg` | `scripts/figures/make_figures.py` |

### Whitepaper Appendix Figures (whitepaper-only — stored in `docs/assets/whitepaper/figures/`)

| Figure | Description | SVG Asset | Generator Script |
| --- | --- | --- | --- |
| **Figure A1** | H37004 / PFO004 91,493-droplet selection funnel | `docs/assets/whitepaper/figures/appendix_h37_funnel.svg` | `scripts/whitepaper/make_appendix_figures.py` |
| **Figure A2** | MART-1 public `TRAV12-2` precursor share across 3 donors | `docs/assets/whitepaper/figures/appendix_mart1_trav12_2.svg` | `scripts/whitepaper/make_appendix_figures.py` |
| **Figure E1** | 3-step lineage & QC filtering cascade + repertoire-wide counts | `docs/assets/whitepaper/figures/appendix_e1_filtering_flow.svg` | `scripts/whitepaper/make_h37_reviewer_figures.py` |
| **Figure E2** | Droplet-QC-passing scRNA-seq CD4 vs. CD8 support across all 26 Round 1 TCRs | `docs/assets/whitepaper/figures/appendix_e2_tcr26_cd4_cd8.svg` | `scripts/whitepaper/make_h37_reviewer_figures.py` |
| **Figure E3** | Per-culture H37004 QC metrics (`% MT`, detected genes, per-filter attrition) | `docs/assets/whitepaper/figures/appendix_e3_h37_qc_metrics.svg` | `scripts/whitepaper/make_h37_reviewer_figures.py` |
| **Figure E4** | Per-culture CD4 vs. CD8 clonal expansion & revised Supp Fig 2A | `docs/assets/whitepaper/figures/appendix_e4_per_culture_cd4_cd8.svg` | `scripts/whitepaper/make_h37_reviewer_figures.py` |
| **Figure E5** | Round 2 (`TCR-27`–`36`) pure CD8+ lineage/origin audit & Round 1 vs. Round 2 marker heatmap | `docs/assets/whitepaper/figures/appendix_e7_round2_comparison.svg` | `scripts/whitepaper/make_h37_reviewer_figures.py` |
| **Figure E6** | End-to-end Round 1 + Round 2 root-cause map & reviewer question matrix | `docs/assets/whitepaper/figures/appendix_e5_study_overview_and_causes.svg` | `scripts/whitepaper/make_h37_reviewer_figures.py` |
| **Figure E7** | Retrospective transcriptional signature & `FOXP3` Treg-filter benchmark (Round 1 & Round 2) | `docs/assets/whitepaper/figures/appendix_e6_signature_benchmark.svg` | `scripts/whitepaper/make_h37_reviewer_figures.py` |
