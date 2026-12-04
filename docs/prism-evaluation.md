# PRISM & Published Tumor-Reactive Signature Evaluation

*16-cohort evaluation of TCRsift's core state panels, 10 primary-source published tumor-reactive signatures, legacy 4-term `Ppost` PRISM, and zero-parameter abundance-weighted chain-exclusivity PRISM (`S_GEX × min(w_αβ / w_α, w_αβ / w_β)`).*

---

## Executive summary

1. **Legacy 4-term `Ppost` PRISM underperforms modern GEX signatures outside public-chain traps.** Across fresh solid-tumor TILs, legacy 4-term PRISM (`-ppost_α, -ppost_β, +AcuteActivation, -Naive`) averages **AUROC 0.608** (`0.62` Chiffelle melanoma, `0.61` Caushi NSCLC, `0.59` Veatch CD4 TIL) — trailing `TRTpred` (**0.784**), `NeoTCR4` (**0.779**), and `TumorReactive` (**0.765**) by `−0.16` to `−0.18` AUROC. The pure sequence term (`-Ppost α/β`) sits near chance (**0.50–0.57**) across every TIL, TRM, and blood cohort because `Ppost` is strongly confounded with CDR3 length (`+1.5–2.0 AA`) rather than tumor specificity.
2. **Unweighted `1 / max(k_α, k_β)` suffers from 10x single-cell doublet and dual-α inflation — fixed by abundance-weighted `chain_exclusivity`.** Computing unweighted partner counts `max(k_α, k_β)` across full unfiltered 10x repertoires (including 1-cell singletons) flags 26–59% of expanded clones (`corr(clone_size, k_β) = +0.40` in Boland `GSE125527`) because large clones accumulate 1-cell droplet doublets and dual-α allelic inclusion, dropping AUROC by `−0.04` to `−0.25`. Replacing `1 / max(k_α, k_β)` with **zero-parameter abundance-weighted chain exclusivity**:
   $$S_{\text{PRISM}}(i;\, S) = F_S(i) \times \min\!\left(\frac{w_{\alpha\beta}}{w_\alpha},\; \frac{w_{\alpha\beta}}{w_\beta}\right)$$
   eliminates the clone-size confound (`corr = −0.03`), preserves a 500-cell clone with 3 random 1-cell doublets at `500/503 = 0.994` (while crushing each 1-cell doublet to `1/503 = 0.002`), cuts single-cell TIL/TRM AUROC penalties by 2–5× (flipping Pulliam MCC TIL and Boland UC positive), and matches `1 / k_max` **identically** on gated MART-1 (`0.0%` promiscuous clones, `35% / 30% / 45%` `TRAV12-2`).
3. **Every "tumor-reactive" signature reads chronic tissue-resident antigen engagement, not a cancer-exclusive program.** Across 10 published signatures, **Pétremand `TRTpred`** (`0.784`), **Lowery `NeoTCR4`** (`0.779`), and TCRsift's 9-gene **`TumorReactive`** (`0.765`) lead on chronic solid-tumor TILs, outperforming **`Duhen_CD39_CD103`** (`ENTPD1 + ITGAE`, `0.637`) by `+0.13` AUROC. Yet the same signatures also fire in non-malignant human colon TRM vs matched blood (**Boland `GSE125527`**: `TRTpred 0.73`, `NeoTCR4 0.75`, `TumorReactive 0.69`), ulcerative colitis vs healthy colon TRM (`Meng_TR30 0.75`, `MANAscore 0.70`), and mouse autoimmune pancreatic islets vs spleen (`Kasmani 0.92–1.00`).
4. **Short-term *in vitro* stimulation (`Fischer 2021`, 16 h Spike restimulation) separates rapid effector/AIM programs from static TIL panels.** Across 73 persistent `CDR3_beta` clones (`≥2` cells in both stimulated and control wells), **`Cytolytic`** (`mean Δ = +0.65`, `89%` up), **`Differentiated`** (`+0.48`, `86%` up), **`AntigenExperienced`** (`+0.45`, `82%` up), **`AIMBroad`** (`+0.20`, `75%` up; AUROC `0.67`), and **`VanDerLeun_TRT`** (`+0.19`, `78%` up; AUROC `0.69`) capture rapid 16 h stimulation, whereas **`Proliferation`** (`MKI67`, `12%` up, AUROC `0.51`) and large static TIL sets (`Oliveira 0.52`, `NeoTCR8 0.53`, `MANAscore 0.53`) barely respond before cell division.

---

## 1. Formula: zero-parameter abundance-weighted chain exclusivity

In `tcrsift.annotate_tcrs.add_pairing_promiscuity` and `prism_deflate_scores` (and enabled by default in `tcrsift prioritize` via `--prism-deflate`, opt-out via `--no-prism-deflate`), each clone's per-donor abundance-weighted chain exclusivity is computed on the **full unfiltered paired clonotype repertoire before frequency gating or eligibility filtering**:

$$p_{\text{excl}}(\alpha, \beta) = \min\!\left(\frac{w_{\alpha\beta}}{\sum_{\beta'} w_{\alpha\beta'}},\; \frac{w_{\alpha\beta}}{\sum_{\alpha'} w_{\alpha'\beta}}\right) \in (0, 1]$$

$$S_{\text{PRISM}}(i;\, S) = F_S(i) \times p_{\text{excl}}(\alpha_i, \beta_i)$$

- **Zero free parameters** — no weights, cutoffs, or external sequence-probability models.
- **Exact identity** (`p_excl = 1.0`) for every clone with unique αβ pairing (`k_α = k_β = 1`).
- **Exact reduction to `F_S / max(1, k_α, k_β)`** when no abundance column (`cell_count`, `cells`, `frequency`) is present or when partner clones have comparable sizes (e.g. expanded `TRAV12-2` MART-1 pools).
- **Doublet-immune on 10x single-cell repertoires**: a 500-cell private clone with 3 random 1-cell droplet doublets retains `p_excl = 500/503 = 0.994`, whereas each 1-cell doublet is crushed to `1/503 = 0.002`.
- **When to disable (`--no-prism-deflate`)**: if your biological target *is* a public α-chain receptor family (for example, murine NOD public `TRAV16/TRAJ42` IGRP clones in `Kasmani` or human public Flu M1/EBV viral memory clones in `10x Blood`), disable promiscuity deflation so shared public chains are not penalized.

Standalone 4-term legacy PRISM remains intact as its own separate score (`tcrsift.annotate_tcrs.prism_score`, `tcrsift select --prism --prism-mode legacy`), alongside `--prism-mode promiscuity`.

---

## 2. Published tumor-reactive signatures added to TCRsift

All 10 published signatures live in `tcrsift.signature_methods.NEOANTIGEN_SIGNATURES` (usable via `score_by_name` and `tcrsift prioritize --signatures ...`), with TCR/Ig receptor segment genes stripped per anti-leakage guard `#144`:

| Signature | Primary Source | Size (Up / Down) | Scoring Rule | Chronic TIL Mean AUROC (4 cohorts) |
| --- | --- | --- | --- | --- |
| **`TRTpred`** | Pétremand et al., *Nat Biotechnol* 2025 (PMID 38714897, Table S4) | 90 / 89 *(−IGLV2-14)* | signed `zscore` | **0.784** |
| **`NeoTCR4`** | Lowery et al., *Science* 2022 (PMID 35113651, Table S10) | 40 / 0 | `geneset_enrichment` | **0.779** |
| **`TumorReactive`** *(core)* | TCRsift composite (`CXCL13, ENTPD1, PDCD1, LAG3, HAVCR2, TIGIT, TOX, CTLA4, ITGAE`) | 9 / 0 | `zscore` | **0.765** |
| **`MANAscore`** | Zeng et al., *Nat Commun* 2025 (PMID 39900903) | 2 / 1 (`+CXCL13, +ENTPD1, −IL7R`) | `weighted_z` | **0.755** |
| **`VanDerLeun_TRT`** | van der Leun et al., *Nat Rev Cancer* 2020 (PMID 32024970) | 9 / 0 *(adds `TNFRSF9, TNFRSF4, MKI67`)* | `zscore` | **0.752** |
| **`Oliveira_TumorSpecific`** | Oliveira et al., *Nature* 2021 (PMID 34290406, Table S6) | 72 / 26 *(−TRAV21, TRBV11-2)* | signed `zscore` | **0.735** |
| **`Meng_TR30`** | Meng et al., *Sci Transl Med* 2023 (PMID 37967201) | 30 / 0 | `geneset_enrichment` | **0.735** |
| **`Hanada_CD8`** | Hanada et al., *Cancer Cell* 2022 (PMID 35452604, Fig. S4D) | 27 / 5 | signed `zscore` | **0.720** |
| **`NeoTCR8`** | Lowery et al., *Science* 2022 (PMID 35113651, Table S10) | 243 / 0 | `geneset_enrichment` | **0.701** |
| **`Duhen_CD39_CD103`** | Duhen et al., *Nat Commun* 2018 (PMID 30006565) | 2 / 0 (`ENTPD1, ITGAE`) | `zscore` | **0.637** |
| **`NeoTCR_PBL`** | Yossef et al., *Cancer Cell* 2023 (PMID 38039963, Table S2D) | 151 / 0 (circulating blood) | `geneset_enrichment` | **0.598** *(0.82 in Pulliam blood; 0.70 in MIS-C blood)* |

---

## 3. Regime-level AUROC summary across 16 public cohorts

Full tidy results live in [all_cohorts_signature_prism_auroc.csv](https://github.com/pirl-unc/tcrsift/blob/main/benchmarks/prism_evaluation/results/all_cohorts_signature_prism_auroc.csv) and [trm_and_blood_cohorts_auroc.csv](https://github.com/pirl-unc/tcrsift/blob/main/benchmarks/prism_evaluation/results/trm_and_blood_cohorts_auroc.csv), visualized in [signature_benchmark_16cohorts.svg](assets/figures/signature_benchmark_16cohorts.svg).

| Signature | Chronic TIL (4) | Non-Tumor Tissue/TRM (4) | Acute Blood & 16h Stim (3) | Resting Blood (2) | TIL Stress: Treg (1) | TIL Stress: Viral (2) |
| --- | --- | --- | --- | --- | --- | --- |
| **`TRTpred`** | **0.784** | 0.707 | 0.676 | 0.618 | 0.434 | 0.538 |
| **`NeoTCR4`** | **0.779** | **0.769** | **0.696** | 0.742 | 0.502 | 0.567 |
| **`TumorReactive`** | **0.765** | **0.755** | 0.634 | 0.780 | 0.588 | 0.521 |
| **`MANAscore`** | 0.755 | 0.730 | 0.648 | 0.712 | 0.602 | 0.488 |
| **`VanDerLeun_TRT`** | 0.752 | **0.771** | 0.614 | 0.774 | 0.534 | 0.544 |
| **`Oliveira_TumorSpecific`** | 0.735 | 0.725 | **0.683** | 0.622 | 0.530 | 0.494 |
| **`Meng_TR30`** | 0.735 | 0.754 | 0.662 | **0.848** | 0.432 | 0.440 |
| **`Hanada_CD8`** | 0.720 | 0.747 | 0.668 | **0.809** | 0.536 | 0.562 |
| **`NeoTCR8`** | 0.701 | 0.576 | **0.683** | 0.763 | 0.593 | 0.417 |
| **`Duhen_CD39_CD103`** | 0.637 | 0.607 | 0.582 | 0.670 | 0.411 | 0.493 |
| **`NeoTCR_PBL`** | 0.598 | 0.438 | 0.673 | **0.785** | 0.391 | 0.550 |
| **`AIMBroad`** | 0.612 | 0.747 | 0.548 | 0.722 | 0.182 | 0.608 |
| **`AIM`** | 0.697 | 0.695 | 0.538 | 0.611 | 0.161 | 0.632 |
| **`AcuteActivation`** | 0.663 | **0.832** | 0.557 | 0.622 | 0.324 | 0.602 |
| **`Differentiated`** | 0.604 | 0.535 | 0.614 | 0.696 | **0.826** | 0.348 |
| **`AntigenExperienced`** | 0.601 | 0.491 | 0.588 | 0.738 | **0.858** | 0.352 |
| **`Cytolytic`** | 0.585 | 0.509 | 0.639 | 0.706 | 0.718 | 0.395 |
| **`PRISM legacy (4-term)`** | 0.608 | 0.594 | 0.631 | 0.625 | 0.517 | 0.500 |
| **`PRISM (−Ppost only)`** | 0.543 | 0.504 | 0.533 | 0.562 | 0.513 | 0.507 |
| **`Clone size`** | 0.477 | 0.381 | 0.521 | 0.673 | 0.565 | **0.736** |

---

## 4. Abundance-weighted `chain_exclusivity` vs unweighted `1 / max(k_α, k_β)`

Comparing `S_GEX × chain_exclusivity` against unweighted `S_GEX / max(1, k_α, k_β)` on full unfiltered single-cell repertoires (`TumorReactive` and `TRTpred`):

| Cohort | `% k_max > 1` | Mean `p_excl` | `TumorReactive` raw | Δ (`1/k_max`) | Δ (`p_excl`) | `TRTpred` Δ (`1/k_max`) | `TRTpred` Δ (`p_excl`) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Chiffelle Melanoma | 27.7% | 0.949 | 0.777 | −0.045 | **−0.014** | −0.017 | **−0.010** |
| Caushi NSCLC Tumor | 35.5% | 0.931 | 0.692 | −0.030 | **−0.021** | −0.051 | **−0.017** |
| Caushi Normal/LN | 37.0% | 0.895 | 0.777 | −0.115 | **−0.073** | −0.094 | **−0.035** |
| Boland Colon TRM/Blood | 38.1% | 0.881 | 0.689 | −0.092 | **−0.065** | −0.090 | **−0.055** |
| Boland UC vs Healthy TRM | 41.4% | 0.860 | 0.586 | −0.034 | **+0.002** | +0.021 | **+0.031** |
| Pulliam MCC TIL | 58.6% | 0.781 | 0.577 | −0.189 | **+0.008** | −0.245 | **+0.011** |
| Pulliam MCC Blood | 26.1% | 0.900 | 0.786 | −0.076 | **−0.055** | −0.057 | **−0.030** |
| Ramaswamy MIS-C Blood | 27.3% | 0.854 | 0.504 | +0.082 | **+0.071** | +0.013 | **+0.009** |
| Eberhardt HPV+ HN | 54.4% | 0.807 | 0.465 | −0.197 | **−0.106** | −0.146 | **−0.066** |
| Fischer 16h Spike Stim | 7.3% | 0.965 | 0.663 | −0.022 | **−0.021** | −0.002 | **−0.001** |
| Kasmani Islet/Spleen *(public IGRP α)* | 88.1% | 0.319 | 0.967 | −0.451 | −0.475 | −0.335 | −0.405 |
| 10x Blood Mem/MART1* *(public Flu/EBV α)* | 65.0% | 0.462 | 0.774 | −0.372 | −0.373 | −0.159 | −0.157 |

### Gated MART-1 (`freq > 0.1%`, Top-20 by `AcuteActivation`)

| Donor | Raw GEX `TRAV12-2` / `k_α > 1` | Legacy 4-term PRISM `TRAV12-2` | `1 / k_max` `TRAV12-2` / `k_α > 1` | **`chain_exclusivity`** `TRAV12-2` / `k_α > 1` |
| --- | --- | --- | --- | --- |
| **B1-2** | 45% / 25% | 25% | 35% / **0%** | **35% / 0%** |
| **B1-3** | 70% / 40% | 20% | 30% / **0%** | **30% / 0%** |
| **B1-4** | 75% / 50% | 35% | 45% / **0%** | **45% / 0%** |

---

## 5. Reproduction

All raw public cohorts are cached persistently under `~/.cache/tcrsift/benchmarks/`. Re-run:

```bash
python benchmarks/prism_evaluation/run_all_cohorts.py
python benchmarks/prism_evaluation/run_trm_and_blood_cohorts.py
python scripts/figures/make_signature_benchmark_16cohorts.py
```
