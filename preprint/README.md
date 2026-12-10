# TCRsift Preprint Snapshot (`v3.45.0`)

This directory is a **frozen, self-contained, XeLaTeX-compiled preprint snapshot** of **TCRsift** (`v3.45.0`). It is strictly public-data-only (15 harmonized public cohorts + 9 head-to-head external tools; zero Appendices, zero H37/MART-1 data) and is **completely decoupled** from the living Technical Report in [`docs/technical-report.md`](../docs/technical-report.md).

## Output Files

| File | Purpose | Contents |
| --- | --- | --- |
| [`tcrsift-preprint-main.pdf`](tcrsift-preprint-main.pdf) | **Main Manuscript** | Title, Authors, Abstract, Introduction, Results (Figs 1–6, Tables 1–3), Discussion (Table 4), Methods (Table 5), Declarations, References (1–38) — 6 empirical main figures, compiled via XeLaTeX with vector PDF figures |
| [`tcrsift-preprint-supplement.pdf`](tcrsift-preprint-supplement.pdf) | **Supplementary Information** | Supplementary Methods (display equations), Supplementary Tables S1–S3, Supplementary Figures S1–S14 (8 head-to-head external tool benchmarks + 4 empirical-null/subset schematics + 2 Meng PDAC budget curves) |
| [`tcrsift-preprint-combined.pdf`](tcrsift-preprint-combined.pdf) | **Combined single-PDF** | Main Manuscript + Supplementary Information in one file (zero Appendices) |
| [`manuscript.md`](manuscript.md) | **Frozen Markdown source** | Edit this file to tweak the preprint without affecting the Technical Report |
| [`figures/`](figures/) | **Frozen vector PDF figures** | Crisp vector PDFs converted from SVGs (`rsvg-convert -f pdf`) |
| [`latex/`](latex/) | **Generated `.tex` sources** | `main.tex`, `supplement.tex`, `combined.tex` (ready if a journal requests LaTeX source) |

## Rebuilding the Preprint

```bash
python preprint/build_preprint.py                   # standard 1-column preprint
python preprint/build_preprint.py --line-numbers    # with margin line numbers for journal review
python preprint/build_preprint.py --twocolumn       # 2-column layout variant
python preprint/build_preprint.py --sync-figures    # re-export vector PDFs from source SVGs
```

Rebuilding the living Technical Report (`python scripts/build_technical_report.py`) **never modifies** `preprint/`.

## Submission Metadata (Draft for Preprint Server)

- **Title:** TCRsift: Prioritizing and assembling antigen-reactive T cell receptors from single-cell sequencing
- **Subject Area:** Bioinformatics *(secondary / alternative: Immunology)*
- **Article Type:** New Results *(or Tools and Resources)*
- **Authors:**
  1. **Alex Rubinsteyn**\* — Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA (`alex.rubinsteyn@unc.edu`)
  2. **Sarah Bennett** — Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA
  3. **Benjamin G. Vincent** — Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA
- **Funding:** Jaime Leandro Foundation
- **License (recommended):** CC-BY 4.0
- **Data Availability:** All 15 human and mouse datasets are publicly available via NCBI GEO, Zenodo, and 10x Genomics (Supplementary Table S1). Code is open-source under Apache-2.0 at `https://github.com/pirl-unc/tcrsift` (`v3.45.0`).
- **Human Subjects / Ethics:** Secondary analysis of publicly available, de-identified datasets only.

## Pre-Upload Checklist

- [ ] Confirm author spelling (**Sarah Bennett**, **Benjamin G. Vincent** vs. **Ben Vincent**) and affiliations; add ORCIDs in the bioRxiv portal.
- [ ] Finalize the **Competing Interests** wording in `preprint/manuscript.md` and re-run `python preprint/build_preprint.py`.
- [ ] Optionally mint a **Zenodo DOI** for the tagged `v3.45.0` GitHub release and insert it into `Data and code availability`.
- [ ] Verify all 38 reference DOIs resolve cleanly before submitting.
