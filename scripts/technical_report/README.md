# TCRsift Technical Report Figures & Build Manifest

The living **Technical Report** lives in [`docs/technical-report.md`](../../docs/technical-report.md) with three strictly separated parts (`Main -> Supplement -> Appendices`, with Appendices never cited from Main or Supplement):

- **Living Technical Report (Main + Supplement + Appendices A–E):**
  - [`docs/assets/technical-report/tcrsift-technical-report.pdf`](../../docs/assets/technical-report/tcrsift-technical-report.pdf)
  - [`docs/assets/technical-report/tcrsift-technical-report.docx`](../../docs/assets/technical-report/tcrsift-technical-report.docx)
- **High-resolution (~300 DPI) PNG copies of all figures:** [`docs/assets/technical-report/figures/png/`](../../docs/assets/technical-report/figures/png/) (exported via `python scripts/technical_report/export_pngs.py`)

For the frozen, standalone, LaTeX-compiled **Preprint snapshot** (strictly public data; Appendices excluded; completely decoupled from future Technical Report edits), see [`preprint/README.md`](../../preprint/README.md).

## One-command Technical Report rebuild

```bash
python scripts/technical_report/build_all.py
```

(Or rebuild only the Technical Report PDF/DOCX from existing SVGs via `python scripts/build_technical_report.py`.)

## Complete Figure Map

### Main Figures (shared with MkDocs pages)

| Figure | Description | SVG Asset | Generator Script |
| --- | --- | --- | --- |
| **Figure 1** | Public benchmark data sources, biological conditions & antigen-labeling taxonomy (15 datasets) | `docs/assets/technical-report/figures/public_datasets_ground_truth.svg` | `scripts/technical_report/make_datasets_overview_figure.py` |
| **Figure 2** | 16-cohort × 21-signature published & PRISM AUROC heatmap (5 functional axes × 6 regimes) | `docs/assets/figures/signature_benchmark_16cohorts.svg` | `scripts/figures/make_signature_benchmark_16cohorts.py` |
| **Figure 3** | Fresh tumor-infiltrating CD8 AUROC across 5 cohorts | `docs/assets/figures/benchmark_auroc_by_dataset.svg` | `scripts/figures/make_benchmark_figures.py` |
| **Figure 4** | Chiffelle longitudinal pre- vs. post-ACT melanoma AUROC | `docs/assets/figures/blood_cd4_auroc_chiffelle_act.svg` | `scripts/figures/make_blood_cd4_benchmark_figures.py` |
| **Figure 5** | Kasmani mouse islet vs. spleen & within-islet Tet+/− | `docs/assets/figures/mouse_auroc_kasmani.svg` | `scripts/figures/make_mouse_benchmark_figures.py` |
| **Figure 6** | 10x healthy blood viral memory vs. naive MART-1 | `docs/assets/figures/benchmark_infectious_auroc_memory_vs_naive.svg` | `scripts/figures/make_infectious_benchmark_figures.py` |
| **Figures 7–11** | Simulated Methods teaching figures (mean null, size floor, subset cells, hypergeometric tail, round-robin) | `docs/assets/figures/{background_reference,background_floor,subset_cells,subset_probability,round_robin}.svg` | `scripts/figures/make_figures.py` |

### Supplementary Figures

| Figure | Description | SVG Asset |
| --- | --- | --- |
| **Figures S1–S8** | Head-to-head external tool comparisons (`Scanpy`, `pyucell`, `scirpy`, `tcrdist3`, `muon` DSB, `OLGA`, `soNNia`, `stitchr`, `DNAChisel`) | `docs/assets/figures/h2h_*.svg` |

### Technical Report Appendices Figures (excluded from Preprint; retained for H37/MART-1 co-authors)

| Figure | Description | SVG Asset | Generator Script |
| --- | --- | --- | --- |
| **Figure A1** | H37004 / PFO004 91,493-droplet selection funnel | `docs/assets/technical-report/figures/appendix_h37_funnel.svg` | `scripts/technical_report/make_appendix_figures.py` |
| **Figure A2** | MART-1 public `TRAV12-2` precursor share across 3 donors | `docs/assets/technical-report/figures/appendix_mart1_trav12_2.svg` | `scripts/technical_report/make_appendix_figures.py` |
| **Figure A3** | Monthly git commit cadence across four study-driven bursts (`v0.1`–`v3.45.0`) | `docs/assets/technical-report/figures/appendix_commit_cadence.svg` | `scripts/technical_report/make_appendix_figures.py` |
| **Figures E1–E7** | H37004 *J. Immunol.* peer-review informatics figures | `docs/assets/technical-report/figures/appendix_e*.svg` | `scripts/technical_report/make_h37_reviewer_figures.py` |
