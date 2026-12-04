# TCRsift: Prioritizing and assembling antigen-reactive T cell receptors from single-cell sequencing

Statistical clonotype selection and empirical evaluation across 15 harmonized public single-cell cohorts

**December 2026** · [Download PDF](assets/whitepaper/tcrsift-whitepaper.pdf) · [Download Word](assets/whitepaper/tcrsift-whitepaper.docx) · [Reanalysis methods](https://github.com/pirl-unc/tcrsift/blob/main/benchmarks/REANALYSIS_METHODS.md)

### Abstract

Single-cell RNA and paired V(D)J sequencing routinely recover thousands of T cell receptor (TCR) clonotypes per sample, yet downstream cloning can test only tens to hundreds. Candidate selection is confounded by clone-size variance, coreceptor transcript dropout, regulatory T cell (Treg) infiltration, chain-pairing promiscuity, and tissue-specific shifts in T cell state.

Here we present **TCRsift**, an open-source framework for single-cell TCR prioritization and construct assembly. TCRsift integrates droplet quality control, coreceptor lineage voting, within-stratum expression scoring, and size-matched empirical nulls across clone-mean and minority-subset evidence routes. It adds abundance-weighted chain-exclusivity deflation, priority-tiered round-robin budgeting, database and multimer auditing, and full-length β–T2A–α coding sequence assembly.

Evaluating 21 scoring rules across 15 harmonized human and mouse cohorts (16 contrasts) and nine external tools reveals five functional axes. Published “tumor-reactive” signatures do not detect cancer per se; they report chronic tissue-localized or actively recalled TCR engagement. The same panels fire in non-malignant colon tissue-resident memory (TRM), autoimmune mouse islets (50/51 sister clones higher in islet than spleen; AUROC 0.97), cancer blood, and Day-7 vaccine recall (r = 0.71–0.80 with solid TILs). Within those TIL panels, exhaustion/TRM-selective signatures (`TRTpred`, `NeoTCR4`, `MANAscore`) reject resting viral memory (`TRTpred` 0.41), whereas memory-leaking panels (`Meng_TR30` 0.88, `NeoTCR8` 0.87) fire strongly in resting blood. Activation-induced marker (`AIM`) panels are the strongest intratumoral Treg magnets (0.82–0.84) yet the only transcriptional panels surviving PD-1⁺ pre-sorting. Clone size acts orthogonally—trailing in labeled solid TILs (0.34–0.49 vs. 0.78–0.81) while leading when pre-sorting or unlabeled backgrounds compress transcriptional contrast (0.73–0.74).

### Introduction

Translating single-cell immune profiling into engineered TCR therapies or epitope discovery requires compressing 10³–10⁵ paired receptors into a shortlist of 10–200 candidates. Simple heuristics fail in predictable ways. Ranking by clonal expansion favors abundant viral or germline-biased bystanders over smaller, freshly engaged clones. Ranking by raw clone-mean expression inflates noisy two-cell spikes while missing large clones with an active subpopulation. Applying one solid-tumor exhaustion panel across blood, post-therapy biopsies, short-term cultures, or non-solid organs misreads how T cell transcription shifts across tissues and time.

TCRsift addresses these failure modes inside one auditable pipeline, from Cell Ranger outputs through synthesis-ready DNA constructs (Table 1). Running one calibrated scoring engine across 15 public human and mouse datasets also turns the software into an empirical probe of what transcriptional and sequence features actually separate reactive clones from controls.

**Table 1.** TCRsift selection workflows mapped by experimental starting material and primary evidence.

| Starting material | Core biological question | Primary selection evidence |
| --- | --- | --- |
| Fresh tumor or blood | Which clones occupy a target transcriptional state? | Calibrated expression, chain exclusivity, and clone size |
| Expansion cultures | Which clones accumulated in one peptide well? | Within-culture counts, frequency, and multi-well exclusivity |
| Paired restimulation | Which persistent clones responded to short-term peptide? | Paired activation-score delta and Fisher count enrichment |
| Single-cell atlas* | Which cell types and lineages populate the tissue? | Normalized expression, clustering, and lineage annotations |

*\*This preprint covers the three clonotype-selection workflows; the companion atlas module is documented in the [atlas guide](user-guide/atlas.md).*

## Five functional scoring axes across 15 public cohorts and six regimes

*Results*

To test what single-cell TCR scoring rules actually measure across tissues, antigen classes, and assay designs, we harmonized 15 public human and mouse RNA + V(D)J cohorts (Figure 1). The cohorts span four ground-truth tiers: cloned TCR functional assays (Tier 1), pMHC multimer binding (Tier 2), paired ex vivo peptide restimulation (Tier 3), and tissue or lineage controls (Tier 4). Together they cover five antigen classes—tumor/neoantigen, oncovirus, autoimmune/self, vaccine/pathogen, and tissue/lineage state.

![Taxonomy of all 15 public benchmark datasets ordered across four ground-truth evidence tiers showing species, biological condition, antigen-positivity labeling assay, negative comparator group, and circularity or holdout controls.](assets/whitepaper/figures/public_datasets_ground_truth.svg)

*Figure 1.  Harmonized taxonomy of all 15 public human and mouse single-cell validation datasets, ordered across four experimental ground-truth tiers with antigen-class badges matching Figure 2.*

We scored 21 rules under identical donor, sample, and lineage stratification across 16 contrasts from these cohorts (Figure 2). The rules span ten published tumor-reactive signatures, eight core state panels, legacy 4-term PRISM, sequence-only `−Ppost`, and clone size. Grouping rows by empirical functional axis and columns by immune regime exposes a crisp block structure with five core lessons.

![Clone-level AUROC for 21 scoring rules grouped into five functional axes across 16 public contrasts organized into six biological regimes.](assets/figures/signature_benchmark_16cohorts.svg)

*Figure 2.  Clone-level AUROC across 16 public contrasts organized into five functional signature axes (right brackets) and six biological regimes (top brackets) with antigen-class ribbon. Oh Bladder CD4⁺ TIL is oriented as Treg versus CD4⁺ effector (`1 − AUROC`) so red denotes enrichment on Tregs, matching every other non-tumor column. 10x Blood shows the two-donor mean; dashes mark unavailable chains or orthologs.*

### Published TIL signatures split into exhaustion/TRM-selective versus memory-leaking axes

Across the four antigen-validated solid-tumor TIL cohorts (Meng, Chiffelle, Caushi, Veatch), nine published and core TIL panels cluster tightly at 0.70–0.78 mean AUROC. `TRTpred` (0.784), `NeoTCR4` (0.779), and TCRsift’s nine-gene `TumorReactive` (0.765) lead closely, with two-gene `Duhen` at 0.637. Every transcriptional TIL panel beats legacy PRISM (0.608), `−Ppost` (0.543), and clone size (0.477).

Steady-state healthy resting blood (`10x Blood`: Flu/EBV/CMV memory vs. naive MART-1), however, divides those ten TIL panels into two distinct sub-families. **Exhaustion/TRM-selective panels** (`TRTpred`, `NeoTCR4`, `MANAscore`, `Oliveira`, `VanDerLeun_TRT`, `Duhen`) stay low or moderate in resting viral memory (`TRTpred` 0.41, `MANAscore` 0.56, `Oliveira` 0.57). `TRTpred` achieves the sharpest rejection of both resting viral memory (0.41) and ulcerative colitis (0.42) because its 89 downregulated genes explicitly subtract generic effector-memory transcripts. By contrast, **mixed exhaustion-plus-memory panels** (`Meng_TR30` 0.88, `NeoTCR8` 0.87, `TumorReactive` 0.77, `Hanada_CD8` 0.76) fire as strongly on resting viral memory as circulating effector markers (`Differentiated` 0.89, `AntigenExperienced` 0.88).

### Active blood phenocopies solid-tumor TILs, not resting blood

Circulating T cells undergoing active antigen engagement closely mirror intratumoral TILs rather than steady-state resting blood. Across the 18 transcriptional panels, Pulliam’s circulating Merkel cell carcinoma (MCC) blood and Minervina’s Day-7 vaccine recall correlate strongly with Meng PDAC TILs (Spearman r = 0.71 and r = 0.80) and with Chiffelle and Veatch TILs (r = 0.71). Non-malignant colon TRM (Boland) and autoimmune mouse islets (Kasmani) likewise activate the same TIL modules (Caushi lung vs. Kasmani islet r = 0.79).

Outside chronic tissue or recent recall, other axes dominate. In acute pediatric MIS-C blood (Ramaswamy `GSE166489`), circulating effector panels lead (`NeoTCR_PBL` 0.70, `NeoTCR8` 0.68, `Cytolytic` 0.67) while `TumorReactive` sits at chance (0.50). In 16-hour peptide restimulation, rapid activation and cytokine panels rise ahead of static exhaustion and proliferation markers.

### TCR activation and circulating effector panels invert across Tregs and oncovirus TILs

Orienting Oh’s bladder CD4⁺ TIL cohort as Treg versus CD4⁺ effector reveals an exact mirror-image polarity across the lower half of Figure 2. TCR-activation panels (`AIM` 0.84, `AIMBroad` 0.82, `AcuteActivation` 0.68) are the strongest Treg magnets in the benchmark. Yet they are also the **only** transcriptional panels staying consistently above 0.57–0.70 across both PD-1⁺-sorted or unlabeled oncovirus TIL cohorts (`Eberhardt` 0.57–0.59, `Pulliam MCC TIL` 0.62–0.70; Spearman r = 0.76 between Eberhardt and Treg).

Circulating effector panels show the exact opposite sign. They actively avoid Tregs (`AntigenExperienced` 0.14, `Differentiated` 0.17, `Cytolytic` 0.28) and invert inside PD-1⁺-saturated oncovirus TILs (0.34–0.39). Meanwhile, clone size acts orthogonally to every transcriptional axis. It scores at or below chance in labeled solid TILs (0.48), colon TRM (0.41), and autoimmune islets (0.13), yet leads (0.73–0.74) whenever pre-sorting or unlabeled backgrounds compress transcriptional contrast.

## Why TIL signatures succeed or invert: denominators, PD-1⁺ sorting, and therapy timing

*Results*

Zooming into the five human solid-tumor CD8⁺ TIL cohorts (33 patients) clarifies why transcriptional scores dominate some tumor biopsies and invert in others (Figure 3; Table 2). **Meng** (PDAC, `GSE254250`) and **Chiffelle** (melanoma baseline, `GSE222448`) tested cloned TCRs against autologous tumor cells, establishing verified tumor-reactive (TR) and non-reactive (NTR) controls. **Caushi** (NSCLC post-anti-PD-1, `GSE176021`) separated MANAFEST neoantigen (MANA) from Flu/EBV/CMV viral clones. By contrast, **Eberhardt** (HPV⁺ HNSCC, `GSE180268`) and **Pulliam** (MCC, `GSE227708`) labeled oncovirus-specific clones via pMHC multimers against *unlabeled* TILs.

![The TumorReactive expression score across five human tumor cohorts. An AUROC of 0.50 represents chance ordering for the stated comparison.](assets/figures/benchmark_auroc_by_dataset.svg)

*Figure 3.  Clone-level AUROC of TCRsift’s nine-gene TumorReactive score (95% bootstrap intervals) across five human solid-tumor CD8⁺ TIL cohorts. Dashed line marks chance (0.50).*

**Table 2.** Clone-level AUROC of `TumorReactive` versus clone size across five human solid-tumor CD8⁺ TIL cohorts.

| Cohort | Ground-truth comparison | TumorReactive AUROC | Clone size AUROC |
| --- | --- | --- | --- |
| Meng, pancreas | 94 autologous TR vs. 55 tested NTR | 0.81 | 0.34 |
| Chiffelle, melanoma | 72 autologous TR vs. 94 tested NTR | 0.78 | 0.49 |
| Caushi, lung | 18 MANA neoantigen vs. 13 viral clones | 0.69 | 0.45 |
| Eberhardt, head & neck | 56 HPV16 E2 Tet⁺ vs. 710 unlabeled PD-1⁺ sorted | 0.47 | 0.74 |
| Pulliam, Merkel cell | 5 MCPyV multimer⁺ vs. 53 unlabeled TILs | 0.58 | 0.73 |

### Labeled negative controls favor transcriptional reactivity over clone size

Where tested non-reactive or viral controls were available, exhaustion/reactivity panels decisively beat clone size. In Meng PDAC, `TumorReactive` reached AUROC 0.81 while clone size dropped to 0.34 because many of the largest intratumoral expansions were verified non-reactive bystanders.

Default size-matched cutoffs admitted 73% of reactive clones versus 31% of tested non-reactive clones. At a 50-slot budget, priority-tiered scheduling picked 27 reactive and 2 non-reactive clones, compared with 11 and 3 under flat scheduling. In Chiffelle melanoma, `TumorReactive` scored 0.78 versus 0.49 for clone size, and TCRsift’s 200-slot shortlist recovered 26 reactive versus 17 non-reactive clones (60.5% tested precision). In Caushi NSCLC, `TumorReactive` reached 0.69 versus 0.45; `MANAscore` scored 0.78 there, but its three genes were derived on Caushi itself and cannot serve as an independent benchmark.

### PD-1⁺ pre-sorting and unlabeled backgrounds invert the ranking

In Eberhardt HPV⁺ HNSCC and Pulliam MCC TIL biopsies, clone size outperformed `TumorReactive` (0.74 vs. 0.47 and 0.73 vs. 0.58). This inversion reflects assay design rather than an absence of transcriptional signal in oncovirus-specific T cells.

First, Eberhardt FACS-sorted exclusively PD-1⁺ CD8⁺ TILs before sequencing, stripping out the PD-1⁻ bystander tail and compressing exhaustion variance on both sides of the contrast. Second, unlabeled TIL backgrounds still harbor other tumor-reactive clones targeting unmeasured viral or somatic epitopes. Pulliam’s paired peripheral blood cohort proves this directly. When the exact same MCPyV-specific clones are contrasted against defined CMV/EBV/Flu blood controls, transcriptional panels jump to 0.79–0.87 AUROC (`MANAscore` 0.87, `NeoTCR4` 0.86, `TRTpred` 0.82, `NeoTCR_PBL` 0.82, `TumorReactive` 0.79) and beat clone size (0.72). Replacing those viral controls with unlabeled expanded blood clones drops `NeoTCR_PBL` from 0.82 to 0.62, while single-gene `CXCL13` sits at chance (0.50).

### Post-ACT inflammation narrows bystander separation over time

Sampling time relative to therapy compresses transcriptional contrast much like PD-1⁺ pre-sorting. In Chiffelle’s paired pre-ACT (`T0`, 8 biopsies) versus Day-30 post-ACT (`T30`, 6 biopsies) melanoma subset (Figure 4), `TumorReactive` AUROC fell from 0.74 to 0.61. Tested shortlist precision dropped from 10/16 (62.5%) to 2/7 (28.6%) as post-infusion inflammation activated bystander TILs.

![Chiffelle’s longitudinal melanoma subset, before therapy and at day 30. TR, tumor-reactive; NTR, non-tumor-reactive. This paired-timepoint analysis uses a different subset from the five-cohort baseline comparison.](assets/figures/blood_cd4_auroc_chiffelle_act.svg)

*Figure 4.  Longitudinal signature AUROC in Chiffelle’s paired pre-ACT (T0) versus Day-30 post-ACT (T30) melanoma biopsies (TR, tumor-reactive; NTR, non-tumor-reactive).*

## Microenvironment and timing, not malignancy, drive the transcriptional state

*Results*

### Identical TCRs adopt a “tumor-reactive” program inside autoimmune islets

Holding receptor specificity constant across two organs directly tests whether TIL signatures measure cancer specificity or chronic tissue engagement. Kasmani’s NOD autoimmune diabetes cohort (`GSE200608`) sorted `H-2Kd` IGRP₂₀₆–₂₁₄ (`KYNKANVFL`) self-antigen tetramer-positive CD8⁺ T cells from both inflamed pancreatic islets and spleens (Figure 5).

Among 51 sister clonotypes carrying identical paired CDR3αβ sequences in both organs, **50 of 51** scored higher on mouse `TumorReactive` inside the islet than in the spleen. Across all expanded IGRP⁺ clones (59 islet vs. 75 splenic), mouse `TumorReactive` reached AUROC 0.97 in a non-malignant autoimmune setting. Within the islet itself, comparing IGRP tetramer-positive against tetramer-negative islet clones dropped AUROC to 0.71, reflecting other autoreactive specificities in the tetramer-negative pool.

![Mouse islet versus spleen (circles) and within-islet tetramer-positive versus tetramer-negative (squares) comparisons in the Kasmani cohort.](assets/figures/mouse_auroc_kasmani.svg)

*Figure 5.  Murine signature AUROC in Kasmani’s NOD diabetes cohort comparing IGRP tetramer-positive clones in pancreatic islets versus spleen (circles) and within-islet tetramer-positive versus tetramer-negative clones (squares).*

### Non-malignant human colon TRM and colitis activate the same TIL panels

Human mucosal tissue confirms the same principle without cancer. In Boland’s human rectal colon cohort (`GSE125527`), solid-tumor TIL panels separated healthy colon TRM from matched blood at 0.69–0.78 AUROC (`AIMBroad` 0.78, `NeoTCR4` 0.75, `TRTpred` 0.73, `TumorReactive` 0.69), while blood-trained `NeoTCR_PBL` inverted to 0.24. Comparing inflamed ulcerative colitis TRM against healthy colon TRM further elevated `Meng_TR30` (0.75) and `MANAscore` (0.70).

### Resting blood resolves state rather than epitope, while recall and 16-hour stimulation shift axes

Resting blood from healthy donors sets a baseline for what gene expression alone can separate. Across 10x Genomics’ 50-dextramer Healthy Donors 1 and 2 (Figure 6), the effector-minus-naive `Differentiated` panel separated viral memory clones (Flu, EBV, CMV) from naive germline-biased MART-1 precursors at AUROCs of 0.84 and 0.94. Clones recognizing different viruses, however, share nearly identical memory states; epitope identity in resting blood requires multimer binding or sequence matching.

![Memory and naive reference populations from two 10x donors. The result measures a cell-state contrast with known labels.](assets/figures/benchmark_infectious_auroc_memory_vs_naive.svg)

*Figure 6.  Per-donor clone-level AUROC (95% bootstrap intervals) separating viral memory from naive MART-1 precursors across TCRsift’s core blood panels in 10x Healthy Donors 1 and 2.*

Perturbing peripheral blood immediately shifts which scoring axes work. In Minervina’s longitudinal SARS-CoV-2 cohort (`Zenodo:6232103`), a second vaccine dose raised `TumorReactive` by +0.51 and separated Day-7 recall from convalescence at AUROC 0.74 (`Oliveira` 0.89, `Meng_TR30` 0.88, `TRTpred` 0.84). Recent vaccination or infection can therefore cause circulating pathogen clones to mimic intratumoral exhaustion.

Conversely, in Fischer’s paired 16-hour SARS-CoV-2 Spike restimulation assay (`GSE171037`), responding T cells have not yet divided. A Fisher count test detected 0 of 73 persistent clones at FDR < 0.05, and `Proliferation` (`MKI67`, AUROC 0.51) stayed flat. Paired expression scoring instead captured 11 of 73 clones rising by >0.5 on effector cytokines (`Cytolytic` mean shift +0.65, 89% increasing; `Differentiated` +0.48). Across wells, rapid activation panels (`VanDerLeun_TRT` 0.69, `AIMBroad` 0.67, `TumorReactive` 0.66) led ranking.

### Cross-species ortholog adaptation

Cross-species translation requires verifying marker expression rather than blindly mapping human gene symbols. In syngeneic MC38 murine tumors (`GSE168944`), only 0.11% of CD8⁺ TILs expressed `Cxcl13`. Replacing `CXCL13` with murine `Ccl3` and `Ccl4` lifted tumor-versus-lymphoid ranking to AUROC 0.99, compared with 0.78 for clone size.

## Three practical repertoire confounders: Tregs, CD4⁺ dropout, and droplet doublets

*Results*

Beyond biological context shifts, three recurrent cellular and technical confounders silently degrade real-world TCR shortlists unless handled explicitly.

### Intratumoral FOXP3⁺ Treg confounding

Intratumoral FOXP3⁺ Tregs constitutively express `TNFRSF9`, `TNFRSF4`, `TIGIT`, and `CTLA4`, causing them to dominate activation-based panels in CD4⁺ TILs (Figure 2). In Veatch melanoma CD4⁺ TILs (`GSE198265`), enabling `--exclude-treg` removed 61 Treg picks—cutting shortlist Treg contamination to 0% (vs. 23% for Scanpy and 41% for UCell)—while keeping all 9/9 neoantigen-labeled CD4⁺ clones.

### Coreceptor transcript dropout in sorted CD4⁺ libraries

Single-cell RNA libraries routinely suffer severe `CD4` transcript dropout even after physical FACS purification. In Oh’s FACS-sorted bladder CD4⁺ TIL cohort (`GSE149652`), 88.5% of physically sorted CD4⁺ cells carried zero measured `CD4` UMIs. Honoring `pre_sorted=CD4` rescued CD3⁺ double-zero droplets and lifted cell retention nearly ninefold (708 to 6,144 cells) without overriding observed `CD8A`/`CD8B` transcripts. In Khatun’s acute LCMV `GP66` murine CD4⁺ cohort (`GSE158896`), the same rule raised retention from 9,046 to 11,413 cells.

### Abundance-weighted PRISM chain exclusivity removes doublet bias

Legacy 4-term PRISM performed strongly in germline-biased MART-1 blood sorts (Appendix B) but trailed TIL panels in solid tumors (0.608, Figure 2) because averaging sequence rarity with expression diluted transcriptional signal. Decoupling chain promiscuity via a multiplicative modifier avoids that dilution only when weighted by cell abundance.

On raw 10x single-cell data, unweighted `1 / max(k_α, k_β)` flagged 26–59% of expanded clones (correlating +0.40 with clone size in Boland) because sporadic one-cell droplet doublets inflate partner counts on large clones. Abundance-weighted `chain_exclusivity = min(w_αβ / w_α, w_αβ / w_β)` removes the clone-size confound (r = −0.03), cuts single-cell TIL and TRM AUROC drops two- to fivefold, and remains identical to `1 / k_max` on clean gated MART-1 sorts.

## Head-to-head benchmarking against nine external tools

*Results*

We benchmarked all six pipeline stages in one unified Python 3.11 environment against nine open-source tools: `Scanpy 1.11.5`, `pyucell 0.8.0`, `scirpy 0.22.5`, `tcrdist3 0.3`, `muon 0.1.9`, `OLGA 1.3.0`, `soNNia 0.4.0`, `stitchr`/`thimble 1.3.1`, and `DNAChisel 3.2.16`.

### Shortlist budgeting versus single-panel ranking

Single-panel tools (`Scanpy` and `pyucell` ranking one `NeoTCR` panel) focus solely on that panel’s top clones, whereas TCRsift balances slots across donors, strata, and tiered panels (Table 3). In Meng PDAC at 200 slots, Tier-2 backfill admitted ten extra tested negatives for one extra positive (58 / 12 vs. 56 / 2 and 57 / 2), whereas a 50-slot budget yielded 27 / 2. In Chiffelle melanoma at 200 slots, TCRsift recovered markedly more validated positives (26 / 17, 60.5%) than Scanpy (12 / 7) or UCell (15 / 9). In the 18-slot Pulliam blood cohort, single-panel `NeoTCR_PBL` recovered more labeled positives (8 / 0 and 9 / 0 vs. 3 / 1) because TCRsift’s default preset spread slots across multiple blood panels.

**Table 3.** Head-to-head shortlist recovery comparing TCRsift’s context presets against single-panel `NeoTCR` ranking in `Scanpy` and `pyucell`.

| Study and shortlist budget | TCRsift (context preset) | Scanpy (`NeoTCR`) | pyucell (`NeoTCR`) |
| --- | --- | --- | --- |
| Meng pancreas, 200 slots | 58 / 12 (82.9%) | 56 / 2 (96.6%) | 57 / 2 (96.6%) |
| Chiffelle melanoma, 200 slots | 26 / 17 (60.5%) | 12 / 7 (63.2%) | 15 / 9 (62.5%) |
| Pulliam MCC blood, 18 slots | 3 / 1 (75.0%) | 8 / 0 (100%) | 9 / 0 (100%) |

*Entries report labeled positives / labeled negatives (tested shortlist precision). Untested clones filling remaining slots lie outside both counts.*

### Database holdout, exact matching, and native TCRdist

Benchmarking database annotation requires holding out each query study’s own records. In Kasmani, because `PMID:35667687` contributes 780 murine rows to VDJdb, querying unmodified VDJdb gave 91.4% β-only recall that fell to 0% once the study’s own entries were removed.

Under strict study holdout, exact paired matching agreed identically with `scirpy` (35/38 cognate matches among 4,212 Minervina clones; 56/56 on 246 10x Donor 1 clones). At paired TCRdist radius r ≤ 48, TCRsift’s zero-dependency `tcrsift.tcrdist` recovered 567 cognate Minervina clones (93.3% precision) in 14.4 s, versus 557 clones (93.5%) in 182.7 s for `tcrdist3`—12.7× faster without C++ or `parasail` dependencies.

### Clonal multimer calling and sequence publicness

Requiring within-clone concordance (≥ 2 specific cells, ≥ 50% agreement) cut false calls to sticky CMV `KLGGALQAK` dextramers from 837 (10x per-cell threshold) and 369 (`muon` DSB) down to 31, with 0 HIV Gag false positives (vs. 16 for `muon` DSB). Among called clones with independent paired VDJdb hits, TCRsift reached 109/109 (100%) cognate agreement versus 101/103 (98.1%) for `muon` DSB.

For cross-donor β-chain sharing, TCRsift’s bundled k-mer `Ppost` achieved AUROC 0.739 in human (n = 1,500; 0.04 s) versus 0.744 for `OLGA` (16.6 s) and 0.740 for `soNNia` (53.8 s). In mouse (n = 1,781), it scored 0.613 (0.04 s) versus 0.617 (11.5 s) and 0.583 (39.9 s)—roughly 400–1,300× faster at parity accuracy.

### Construct assembly and focal codon optimization

Across 46 intact human clones (Minervina), 160 5′-truncated human clones (Fischer), and 101 murine clones (MC38 + Khatun), `tcrsift assemble` returned complete in-frame constructs for 46/46, 160/160 (preserving donor V(D)J polymorphisms in 92/160), and 101/101 clones. `stitchr`/`thimble` completed 46/46, 135/160 (0 polymorphisms preserved), and 78/101. Focal codon optimization cleared 46/46 restriction, homopolymer, repeat (max 13 bp vs. 19 bp), and GC hazards identically to `DNAChisel` while preserving 97.8% of native donor codons (vs. 46.2%).

## Practical guide: matching scoring axes to biological context

*Discussion*

Running one calibrated framework across 15 public datasets shows that **no single TCR scoring rule works across all tissues, sorting gates, and timepoints**. Because “tumor-reactive” signatures report chronic tissue-localized or actively recalled TCR engagement rather than malignancy per se, reliable candidate selection requires matching the scoring axis and guardrails to the biological regime (Table 4).

**Table 4.** Context-to-axis decision guide for single-cell TCR prioritization across seven biological and experimental regimes.

| Experimental regime | Best-performing axis | Primary failure mode to guard against |
| --- | --- | --- |
| Unsorted solid-tumor TILs (CD8⁺) | Exhaustion/TRM-selective (`TRTpred`, `NeoTCR4`, `TumorReactive`, `MANAscore`) | Clone size ranks viral/bystander expansions higher (AUROC 0.34–0.49); memory-heavy panels (`Meng_TR30`, `NeoTCR8`) leak into blood memory. |
| PD-1⁺ pre-sorted or unlabeled oncovirus TILs | Clone size + TCR activation (`AIM`, `AIMBroad`, `AcuteActivation`) | Exhaustion variance is pre-compressed by gating or unlabeled reactive neighbors; circulating effector panels invert (0.34–0.39). |
| Intratumoral CD4⁺ TILs | TIL / AIM panels + `--exclude-treg` + `pre_sorted=CD4` | FOXP3⁺ Tregs dominate `AIM`/`AIMBroad` (0.82–0.84) without exclusion; up to 88.5% `CD4` transcript dropout discards true cells without presorted rescue. |
| Active cancer blood & acute vaccine recall | `NeoTCR_PBL`, `MANAscore`, `NeoTCR4`, `TRTpred` | Recent vaccination or infection phenocopies cancer blood (r = 0.71–0.80 with solid TILs); audit against held-out VDJdb/TCRdist pathogen matches. |
| Steady-state resting healthy blood | `Differentiated` / `AntigenExperienced` + multimer or `tcrsift.tcrdist` | Gene expression resolves differentiation state (0.84–0.94), not epitope identity across shared viral memory pools. |
| Short-term (16 h) paired restimulation | Paired effector / `AIM` score delta (`Cytolytic`, `AIMBroad`, `VanDerLeun_TRT`) | Clones have not yet divided; count-based Fisher tests miss responding clones (0/73) and `MKI67` stays at chance (0.51). |
| Hematologic bone marrow (MM / AML) | Latent-effector classifiers (e.g., Kehl et al. `TFiT`) | Bone marrow tumor-reactive T cells do not adopt canonical `CXCL13`/`ENTPD1`/PD-1 solid-tumor exhaustion. |

### Bone marrow “latent effectors” confirm tissue-specific programs

External evidence from hematologic malignancies reinforces this tissue-specific model. In multiple myeloma and acute myeloid leukemia bone marrow, Kehl et al. (2026) integrated single-cell TCR profiling, HLA immunopeptidomics, and functional screening. Unlike solid-tumor TILs, bone marrow tumor-reactive T cells did not adopt canonical `CXCL13`/`ENTPD1`/PD-1 exhaustion. Instead, they maintained an activatable **“latent effector”** program—captured by their **TFiT** classifier—that outperformed solid-tumor exhaustion panels in bone marrow and predicted response to immunotherapy (such as bispecific antibodies) rather than chemotherapy. Together with our solid-tumor, TRM, islet, and blood benchmarks, this confirms why TCRsift relies on modular, tissue-matched scoring panels rather than one universal exhaustion score.

### Denominators, circularity, and validation limits

Tested non-reactive clones, heterologous viral controls, and unlabeled backgrounds are distinct denominators that cannot be pooled naively (Figure 1). Circularity must be audited explicitly—both in gene selection (`MANAscore` derived on Caushi) and in database lookups (Kasmani’s 91.4% → 0% VDJdb drop on holdout). Computational prioritization narrows a screening funnel; epitope specificity, HLA restriction, and receptor expression always require wet-lab testing.

### Data availability and translational lineage

Every benchmark suite and measurement figure in this preprint was generated on one unified codebase (`TCRsift v3.45.0` with abundance-weighted PRISM chain exclusivity; `vdjdb-2026-11-06`). All 15 datasets are tracked in a harmonized `datacache` directory (`benchmarks/cohorts.py` producing `cohorts.csv`, `cohorts_manifest.json`, `signature_aurocs.csv`, `labelled_clones.csv.gz`, and SQLite `tcrsift_benchmarks.db`), with full setup and execution steps in [Reanalysis methods](https://github.com/pirl-unc/tcrsift/blob/main/benchmarks/REANALYSIS_METHODS.md).

TCRsift evolved out of two translational projects detailed in Appendices A–E (Table 5). The **RCRF H37 (PFO004) osteosarcoma vaccine study** (Appendices A and E) established paired CDR3αβ identity, `CD3` and `CD4`/`CD8` gating, partial-chain rescue, logistic FDR calibration, clone-level lineage voting, and raw `FOXP3` Treg auditing. The **MART-1 multi-sort study** (Appendix B) added weighted partial-chain attribution, the `Differentiated` panel, neutral k-mer `Ppost`, abundance-weighted chain exclusivity, and native-leader construct assembly.

**Table 5.** Release milestones and translational drivers behind TCRsift’s architecture.

| Period | Releases | Primary driver and architectural milestone |
| --- | --- | --- |
| Jun–Aug 2024 | Pre-release | Helper extraction from RCRF H37004 / PFO004 notebooks (`tcrsift.model` logistic FDR and Cell Ranger loader). |
| Jan 2026 | v0.2.0 – v0.2.2 | Packaged CLI with YAML config, Ensembl IDs, and modular expression scoring; notebook directory retired. |
| May–Jul 2026 | v0.3 – v3.20 | Multi-donor MART-1 TCR-seq workflow (PRISM, `Ppost`, partial attribution, native assembly) plus H37 TIL panels and `tcrsift cells`. |
| Oct–Dec 2026 | v3.22 – v3.45.0 | Ex vivo `tcrsift prioritize`, native `tcrsift.tcrdist`, ten published tumor-reactive signatures, abundance-weighted chain exclusivity, and harmonized 15-cohort `datacache` benchmarks. |

## Barcode joining, droplet QC, and within-stratum scoring

*Methods*

### Barcode joining and clonotype identity

TCRsift joins gene-expression and V(D)J libraries by exact cell barcode within each sample. If suffix mismatches yield zero exact hits, it falls back to barcode prefixes while discarding ambiguous matches.

Within each cell, productive alpha (`TRA`) and beta (`TRB`) contigs are ranked by UMI support to pick primary chains. Secondary chains are retained for multi-chain flagging and partial-chain attribution (`tcrsift.attribution`). Identical paired CDR3αβ amino-acid sequences within a donor define a clonotype; identical receptors in two donors stay separate. Within each `(donor, sample, lineage)` stratum, a clone’s frequency is its retained cell count divided by all retained cells in that stratum.

### Droplet quality control and lineage inference

Cells are filtered to remove ambient droplets, dying cells, and non-T cells using context-specific bounds (Table 6). Ex vivo tissue and blood use a 0–8% mitochondrial transcript window, while expansion cultures add a 2% floor to exclude stripped nuclei.

Lineage assignment compares raw `CD4` counts to summed `CD8A + CD8B` counts after adding a pseudocount of one. A ratio above 3 yields a *Confident* call, and a single detected coreceptor yields a *Likely* call. When libraries were physically FACS-sorted (`pre_sorted` metadata), TCRsift rescues CD3⁺ double-zero droplets into the sorted lineage while still honoring any observed opposing coreceptor transcript.

**Table 6.** Documented ex vivo droplet quality-control and lineage-calling defaults.

| Measurement | Documented ex vivo defaults |
| --- | --- |
| Library complexity | 250–15,000 detected genes and 500–100,000 total UMIs per cell. |
| Mitochondrial transcripts | At most 8% of counts (expansion cultures add a 2% lower bound). |
| T cell and receptor evidence | At least 3 summed `CD3D + CD3E + CD3G` UMIs, canonical paired α/β CDR3s, and ≥2 UMIs per primary chain. |
| CD4 or CD8 lineage | (+1) pseudocount coreceptor ratio > 3 for *Confident*; single coreceptor for *Likely*; optional presorted rescue. |

### Within-stratum normalization and signature scoring

Counts are normalized to 10,000 per cell (`CP10K`) and `log1p`-transformed, with automatic HGNC/MGI synonym, Ensembl ID, and duplicate-symbol resolution (`tcrsift.genes`). All scoring runs strictly within each `(donor, sample, lineage)` stratum so batch or donor shifts cannot distort ranks.

TCRsift implements three scoring families under one interface (`tcrsift.signature_methods`). First, nine compact signed z-score panels subtract mean standardized downregulated genes from upregulated genes (`TumorReactive`, `AcuteActivation`, `AIM`, `AIMBroad`, `Differentiated`, `AntigenExperienced`, `Cytolytic`, `CirculatingMemory`, and `Proliferation`). Second, the three-gene `MANAscore` proxy computes `(z(CXCL13) + z(ENTPD1) − z(IL7R)) / √3`. Third, ten primary-source-verified published tumor-reactive signatures (`TRTpred`, `NeoTCR8`, `NeoTCR4`, `NeoTCR_PBL`, `VanDerLeun_TRT`, `Oliveira_TumorSpecific`, `Meng_TR30`, `Hanada_CD8`, `Duhen_CD39_CD103`, and `MANAscore`) use expression-binned control subtraction. Raw UMI counts remain available for marker and `FOXP3` Treg audits.

## Controlling clone-size variance via empirical nulls

*Illustrated methods*

The sampling variance of a clone’s mean score scales as 1 / n. A two-cell clone can easily hit a high mean by chance, whereas sustaining that mean across twenty cells is much less likely. Raw clone-mean cutoffs therefore favor tiny clones.

TCRsift removes this bias by constructing a size-specific empirical null for every clone size n within each `(donor, sample, lineage)` stratum (Figure 7). When at most 2,000 distinct n-cell subsets exist, it enumerates all of them exactly; otherwise it draws 2,000 random n-cell groups without replacement.

A clone qualifies via the **mean evidence route** when three conditions hold: its mean strictly exceeds the 99th percentile of its size-matched null, its within-stratum clone-mean percentile rank is at least 0.90, and the stratum has nonzero variance (Figure 8).

![Simulated cells supply a separate distribution of random-group means for each clone size.](assets/figures/background_reference.svg)

*Figure 7.  Simulated cells illustrate how TCRsift builds a separate empirical distribution of random-group means for each clone size within a donor, sample, and lineage stratum.*

![Clones B and C both average 0.42. B has five cells and falls below its size-specific threshold. C has twenty cells and clears its threshold.](assets/figures/background_floor.svg)

*Figure 8.  Clones B and C share a mean score of 0.42. Five-cell Clone B falls below its wide size-specific 99th-percentile threshold, whereas twenty-cell Clone C clears its tighter threshold.*

## Detecting heterogeneous clones via hypergeometric subset evidence

*Illustrated methods*

Cells sharing one TCR often span multiple activation states inside a biopsy or stimulated sample. An actively responding subpopulation embedded in a larger resting pool can leave the whole-clone average below the mean-route floor (Figure 9).

TCRsift therefore pairs the mean route with a **subset evidence route**. Cells scoring strictly above the stratum’s 90th percentile are called *high cells*. A one-sided hypergeometric tail then asks how often a random n-cell draw from the same stratum would contain at least k high cells (Figure 10).

By default, a clone qualifies via the subset route with at least 5 high cells, hypergeometric tail P ≤ 0.01, and subset-evidence percentile ≥ 0.90. Passing either route qualifies the clone for that signature.

![In this simulated 25-cell clone, ten cells exceed the high-cell cutoff. The clone mean is 0.22, below its mean-route threshold of 0.30.](assets/figures/subset_cells.svg)

*Figure 9.  In a simulated 25-cell clone, ten cells exceed the stratum’s 90th-percentile cutoff while the whole-clone mean (0.22) sits below the mean-route floor (0.30).*

![The hypergeometric tail sums the probabilities of observing ten or more high cells under random sampling from the same stratum.](assets/figures/subset_probability.svg)

*Figure 10.  The one-sided hypergeometric tail sums the probability of drawing ten or more high cells by chance, qualifying heterogeneous clones missed by averaging.*

## Chain exclusivity, priority-tiered budgeting, and construct assembly

*Illustrated methods*

### Eligibility and abundance-weighted chain exclusivity

Ex vivo selection ordinarily requires at least 2 retained cells per clone, a peak frequency ≥ 0.1%, and qualification on at least one enabled signature. Before ranking each qualifying queue, TCRsift applies a zero-parameter **abundance-weighted chain-exclusivity modifier**: `chain_exclusivity = min(w_αβ / w_α, w_αβ / w_β)`.

Here `w_αβ` is the clone’s cell count and `w_α`, `w_β` are total donor cells carrying its CDR3α or CDR3β across all partners before gating. Clones with unique αβ pairing keep `chain_exclusivity = 1.0`, leaving their order unchanged. Promiscuous germline-biased chains sharing partners across many clones are smoothly deflated without penalizing expanded 10x clones for sporadic one-cell doublets. Studies targeting known public-α families can disable deflation via `--no-prism-deflate`.

### Priority-tiered round-robin budgeting and provenance

To allocate a finite budget (default 200 slots) without letting one donor or general state panel dominate, TCRsift cycles across active `(signature, route, sample, lineage)` queues via **priority-tiered round-robin scheduling** (Figure 11). Disease-focused priority panels (`TumorReactive`, `MANAscore`, `NeoTCR8`/`NeoTCR4` in solid tumors; `NeoTCR_PBL` in cancer blood) fill Tier 1 before general state panels backfill Tier 2.

Every shortlisted clone retains audit columns for its selecting signature, route, sample, lineage, raw FOXP3⁺ cell fraction, neutral-PBMC k-mer publicness (`Ppost`), paired VDJdb/IEDB/CEDAR and native `tcrsift.tcrdist` matches, and clonal multimer concordance.

![Simulated ranked lists show how a clone can appear in several queues but occupy one place on the shortlist.](assets/figures/round_robin.svg)

*Figure 11.  Priority-tiered round-robin scheduling cycles across active queues, giving each clonotype at most one synthesis slot while balancing donors and panels.*

### Culture contrasts and construct assembly

When an assay includes an experimental contrast, TCRsift uses it directly. Multi-peptide expansion cultures (`tcrsift filter`) combine nested abundance tiers or 1D logistic FDR thresholds with single-culture exclusivity. Short paired restimulation (`score_stimulation_response`) joins Benjamini–Hochberg Fisher count enrichment with within-clone activation-score deltas.

Finally, `tcrsift assemble` builds synthesis-ready full-length β–T2A–α coding sequences directly from V(D)J contigs. It preserves native signal peptides and donor V(D)J polymorphisms, reconstructs 5′-truncated contigs against cached IMGT human or mouse references, checks constant-region alleles, and removes synthesis hazards via focal codon optimization.

## References

1. Meng, Z. et al. Transcriptome-based identification of tumor-reactive and bystander CD8⁺ T cell receptor clonotypes in human pancreatic cancer. *Sci. Transl. Med.* (2023). `GSE254250` · [10.1126/scitranslmed.adh9562](https://doi.org/10.1126/scitranslmed.adh9562)
2. Chiffelle, J. et al. Tumor-reactive T cell clonotype dynamics underlying clinical response to TIL therapy in melanoma. *Immunity* (2024). `GSE222448` · [10.1016/j.immuni.2024.08.014](https://doi.org/10.1016/j.immuni.2024.08.014)
3. Caushi, J. X. et al. Transcriptional programs of neoantigen-specific TIL in anti-PD-1-treated lung cancers. *Nature* (2021). `GSE176021` · [10.1038/s41586-021-03752-4](https://doi.org/10.1038/s41586-021-03752-4)
4. Veatch, J. R. et al. Neoantigen-specific CD4⁺ T cells in human melanoma have diverse differentiation states and correlate with CD8⁺ T cell, macrophage, and B cell function. *Cancer Cell* (2022). `GSE198265` · [10.1016/j.ccell.2022.03.006](https://doi.org/10.1016/j.ccell.2022.03.006)
5. Eberhardt, C. S. et al. Functional HPV-specific PD-1⁺ stem-like CD8 T cells in head and neck cancer. *Nature* (2021). `GSE180268` · [10.1038/s41586-021-03862-z](https://doi.org/10.1038/s41586-021-03862-z)
6. Pulliam, T. et al. Circulating cancer-specific CD8 T cell frequency is associated with response to PD-1 blockade in Merkel cell carcinoma. *Cell Rep. Med.* (2024). `GSE227708` · [10.1016/j.xcrm.2024.101412](https://doi.org/10.1016/j.xcrm.2024.101412)
7. Oh, D. Y. et al. Intratumoral CD4⁺ T cells mediate anti-tumor cytotoxicity in human bladder cancer. *Cell* (2020). `GSE149652` · [10.1016/j.cell.2020.05.017](https://doi.org/10.1016/j.cell.2020.05.017)
8. Boland, B. S. et al. Heterogeneity and clonal relationships of adaptive immune cells in ulcerative colitis revealed by single-cell analyses. *Sci. Immunol.* (2020). `GSE125527` · [10.1126/sciimmunol.abb4432](https://doi.org/10.1126/sciimmunol.abb4432)
9. 10x Genomics. CD8⁺ T cells of Healthy Donors 1 and 2 with 50 dCODE MHC-I dextramers (2019). [10x Genomics Datasets](https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-1-1-standard-3-0-2)
10. Minervina, A. A. et al. SARS-CoV-2 antigen exposure history shapes phenotypes and specificity of memory CD8⁺ T cells. *Nat. Immunol.* (2022). `Zenodo:6232103` · [10.1038/s41590-022-01184-4](https://doi.org/10.1038/s41590-022-01184-4)
11. Fischer, D. S. et al. Single-cell RNA sequencing reveals ex vivo signatures of SARS-CoV-2-reactive T cells through “reverse phenotyping”. *Nat. Commun.* (2021). `GSE171037` · [10.1038/s41467-021-25548-w](https://doi.org/10.1038/s41467-021-25548-w)
12. Ramaswamy, A. et al. Immune dysregulation and autoreactivity correlate with disease severity in SARS-CoV-2-associated multisystem inflammatory syndrome in children. *Immunity* (2021). `GSE166489` · [10.1016/j.immuni.2021.04.003](https://doi.org/10.1016/j.immuni.2021.04.003)
13. MC38 syngeneic multi-organ CD8⁺ T cell scRNA-seq and V(D)J atlas (2021). [GSE168944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168944)
14. Kasmani, M. Y. et al. Autoreactive CD8 T cells in NOD mice exhibit phenotypic heterogeneity but restricted TCR diversity. *Life Sci. Alliance* (2022). `GSE200608` · [10.26508/lsa.202201503](https://doi.org/10.26508/lsa.202201503)
15. Khatun, A. et al. Single-cell lineage mapping of a diverse virus-specific naive CD4 T cell repertoire. *J. Exp. Med.* (2021). `GSE158896` · [10.1084/jem.20200650](https://doi.org/10.1084/jem.20200650)
16. Kehl, N. et al. Latent effector T cells in multiple myeloma and acute myeloid leukemia bone marrow (TFiT). *Cancer Cell* (2026). `PMID:42575099` · [10.1016/j.ccell.2026.07.011](https://doi.org/10.1016/j.ccell.2026.07.011)
17. Bennett, H. et al. Personalized neoantigen vaccination and TCR discovery in recurrent osteosarcoma (H37004). *bioRxiv* (2026). [10.64898/2026.10.09.757920](https://doi.org/10.64898/2026.10.09.757920)

[Figure sources](https://github.com/pirl-unc/tcrsift/tree/v3.45.0/docs/assets/figures)   ·   [Harmonized benchmark methods](https://github.com/pirl-unc/tcrsift/blob/main/benchmarks/REANALYSIS_METHODS.md)   ·   [Release notes](release-notes.md)

## H37 (PFO004) osteosarcoma study and counterfactual audit

*Appendix A*

The first TCRsift workflow was built in 2024 to analyze 15 single-peptide long-peptide (>16 AA) expansion cultures (91,493 sequenced 10x 5′ droplets) from a patient with locally recurrent osteosarcoma (coded PFO004 in early archives and H37004 in the manuscript) studied within the **Rare Cancer Research Foundation (RCRF)** project. Because each well stimulated whole PBMCs against a different patient mutation, genuinely antigen-specific clones were required to have at least 3 cells, at least 99% single-culture exclusivity (peak frequency divided by the sum of frequencies across all 15 cultures), and no pathogen CDR3β match in VDJdb or IEDB, with peak-frequency cutoffs calibrated by 1D logistic regression across five FDR tiers (0.0001 to 0.15).

![Step-by-step attrition from 91,493 sequenced droplets to the final 26 CD8 and 56 CD4 candidate receptors in H37004.](assets/whitepaper/figures/appendix_h37_funnel.svg)

*Figure A1.  Step-by-step attrition from 91,493 sequenced droplets to the final 26 CD8+ and 56 CD4+ candidate receptors in H37004 across 15 patient neoantigen peptide cultures (EPG5, KIF1C, KDM3B, BTD, MYO15B, SLC25A12, TECPR1 MHC-I/II, MAP2, DYNC1H1, MYO9A, NR2F2, CUL9, ADGRF5, EXOC4).*

In Round 1 TCR-T testing, 25 of 26 synthesized receptors expressed functionally and four recognized vaccine peptides (`TCR-9` to `DYNC1H1`; `TCR-24`, `TCR-25`, and `TCR-26` to `EXOC4`, all three rescued by partial CDR3β counting). All four proved MHC class II-restricted; follow-up Round 2 cultures using isolated CD8 T cells and autologous dendritic cells with MHC-II blockade recovered two `MAP2` frameshift-reactive CD8 receptors (`TCR-32` and `TCR-34`), where retrospective `TumorReactive`, `NeoTCR8`, and `MANAscore` scoring each ranked both hits #1–#2 (AUROC 1.00; PRISM 0.97; clone size 0.44).

### Round 1 counterfactual replay and lineage-bug audit

Replaying the 2024 Round 1 selection after fixing two early notebook bugs — calling lineage before expanding multi-chain records (Bug 1, allowing a single dual-chain CD8 doublet to outweigh 15–31 CD4 cells) and crediting QC-failing α-dropout cells in partial-β counts (Bug 2) — plus modern clone-level lineage voting removed 10 of 26 original CD8 picks (including all four MHC-II hits, moving `TCR-9` and `TCR-26` to CD4 testing) while adding only one untested candidate (`CAESPFSGTYKYIF / CASSQEGGTYEQYF`). None of the independently identified Round 2 `MAP2` or AmplifyBio single-chain-trimer CD8 hits expanded above one cell in Round 1 whole-PBMC cultures, showing that culture format — not threshold calibration — limited Round 1 CD8 recovery.

| Selection rules | CD8 list | Originals kept | Originals dropped | New | Original TCR IDs dropped |
| --- | --- | --- | --- | --- | --- |
| 2024 notebook | 26 | 26/26 | 0 | 0 | — |
| Bug 1 fix only | 20 | 20/26 | 6 (23.1%) | 0 | 1, 7, 8, 9, 13, 14 |
| Bug 2 fix only | 26 | 25/26 | 1 (3.8%) | 1 | 24 |
| Both fixes | 20 | 19/26 | 7 (26.9%) | 1 | 1, 7, 8, 9, 13, 14, 24 |
| Both fixes + modern lineage voting | 17 | 16/26 | 10 (38.5%) | 1 | 1, 7, 8, 9, 13, 14, 17, 24, 25, 26 |

### Round 1 signature audit and longitudinal TIL overlap

Scoring the 26 tested Round 1 culture TCRs retrospectively confirmed that replacing the 15-well exclusivity contrast with `AcuteActivation` or legacy PRISM would have hurt selection (AUROC 0.45 each), whereas pairing `AIM` (`TNFRSF9`/`TNFRSF4`) with TCRsift’s raw `FOXP3 ≥ 50%` Treg audit lifted AUROC from 0.750 to 0.844 by trimming 6 of 22 non-hits with zero hit loss (`log(CD4) − log(CD8)` reached 0.859, reflecting the MHC-II hits). Across matched longitudinal tumor biopsies (`h37-paper`), only 9 of 82 culture-selected clones appeared in TILs (none exhausted in situ), whereas 150 of 178 ex vivo TIL tumor-reactive candidates were absent from culture and 28 sat below the culture cutoff — showing that fresh-TIL `prioritize` and culture expansion sample complementary compartments.

## MART-1 multi-sort TCR-seq study

*Appendix B*

In May–June 2026, a second project adopted an early packaged version of TCRsift (`v0.3–v2.94.0`) to analyze single-cell TCR-seq across seven parallel HLA-A\*02:01 MART-1 (`ELAGIGILTV`) enrichment arms (activation-marker sorting, dye-dilution proliferation, IFN-γ capture, and peptide–MHC tetramers in single and paired gates) across three healthy donors (`B1-2`, `B1-3`, and `B1-4`).

![Share of distinct CD8 clonotypes using the germline-biased TRAV12-2 alpha variable gene across the three MART-1 donors.](assets/whitepaper/figures/appendix_mart1_trav12_2.svg)

*Figure A2.  Share of distinct CD8+ clonotypes using the germline-biased TRAV12-2 alpha variable gene across the three MART-1 donors (1,112 of 6,574 in B1-2; 2,185 of 4,696 in B1-3; 3,633 of 8,017 in B1-4). Healthy blood carries a large naive TRAV12-2 precursor pool for MART-1, causing raw abundance to favor public, less-differentiated binders.*

### Why MART-1 reshaped selection, expression panels, and PRISM

Because all seven sort arms targeted the same peptide, true antigen-specific clones appeared across multiple arms, making H37’s 99% single-culture exclusivity unusable. At the same time, the large germline-encoded `TRAV12-2` precursor pool caused pure frequency ranking to overlook rarer, private, more differentiated receptors. MART-1 therefore selected within each sort arm (above a 0.1% frequency floor) the union of the **top 12 clones by frequency** and the **top 3 clones by legacy PRISM**, defined as the mean percentile rank of `[−Ppost(α), −Ppost(β), +AcuteActivation (TNFRSF9, MKI67), −Naive (7-gene)]`, where `Ppost` is an order-2 amino-acid k-mer model trained on five neutral 10x PBMC repertoires (15,948 α and 18,110 β sequences) and the seven-gene naive set (`TCF7`, `LEF1`, `CCR7`, `SELL`, `IL7R`, `CD27`, `CD28`) is z-scored within each sort condition.

Analyzing MART-1 across donors and gates directly introduced five permanent capabilities into TCRsift: explicit multi-axis metadata (`donor`, `method`, `timepoint`, `apc`), weighted partial-chain attribution with dominance-gated dual-α merging (`tcrsift.attribution`), the effector-minus-naive `Differentiated` panel (which outperformed effector-only panels in every sort gate), contig-verified native signal-peptide construct assembly (62 constructs in `B1-2` and 70 in `B1-3` with zero errors), and later the zero-parameter abundance-weighted chain-exclusivity modifier (`chain_exclusivity = min(w_αβ/w_α, w_αβ/w_β)`), which decouples chain-pairing promiscuity from gene expression without penalizing 10x single-cell doublets.

## Enduring core conventions and v3.44 architecture crosswalk

*Appendix C*

Six core definitions written in the first 2024 H37004 notebook still hold in v3.44: within-donor paired CDR3αβ clonotype identity, summed `CD3D + CD3E + CD3G ≥ 3` T-cell gating, the threefold `CD4` versus `CD8A + CD8B` (`+1` pseudocount) lineage ratio (now with optional presorted rescue), droplet complexity bounds (`250–15,000` genes, `500–100,000` UMIs, `≤ 8%` MT; `2%` floor in cultures, `0%` in fresh tissue), explicit handling of partial and multi-chain droplets, and full-length β–2A–α construct orientation. Rather than replacing earlier study workflows when ex vivo prioritization arrived in `v3.22`, TCRsift preserved every workflow as a named mode.

| Pipeline stage | H37 & MART-1 heritage | TCRsift v3.44 equivalent and refinement |
| --- | --- | --- |
| Expansion-culture selection | H37 1D logistic FDR (`0.0001–0.15`) + 99% culture exclusivity. | `tcrsift filter --method logistic` (or nested `threshold` tiers); keeps `2–8%` MT default in `LoadConfig`. |
| Multi-arm sort selection | MART-1 `top-12 freq ∪ top-3 PRISM` (`freq > 0.1%`). | `tcrsift select --prism` with bundled neutral k-mer `Ppost` (`tcrsift pgen`) and abundance-weighted `chain_exclusivity` (`--prism-deflate`; `--no-prism-deflate` for public-α families). |
| Ex vivo tumor & blood selection | Added after H37 and MART-1 (`v3.22+`). | `tcrsift prioritize`: `0–8%` MT, size-matched 99th-pct. mean null + hypergeometric subset route (`P ≤ 0.01`), priority-tiered round-robin. |
| Expression signatures | H37 Activation, Cytolytic, Exhaustion; MART-1 `eff − naive`. | `signature_methods.py`: 9 core panels (`TumorReactive`, `AcuteActivation`, `AIM`, `AIMBroad`, `Differentiated`, `AntigenExperienced`, `Cytolytic`, `CirculatingMemory`, `Proliferation`) + 10 published sets (`TRTpred`, `NeoTCR4/8/PBL`, `MANAscore`, `VanDerLeun_TRT`, `Oliveira`, `Meng_TR30`, `Hanada_CD8`, `Duhen`). |
| Treg confounding | H37 dropped `IL2RA` and `TNFRSF4` from Activation. | Clone-level raw `FOXP3` fraction audit (`≥ 50%` default; `25%` shallow CD4 option) + `AIM` separated from `AcuteActivation`. |
| Partial chains & dual-α | H37 `v4` three counting schemes → MART-1 attribution. | `tcrsift/attribution.py`: proportional β-sharing, dual-β splitting, and dominance-gated dual-α merging (`≥ 2` cells, `≥ 50%`). |
| Public database matching | H37 CDR3β exact → MART-1 audit flags & Lev-1. | Species-aware paired exact default (`tcrsift annotate`) + Lev-1 + native zero-dependency `tcrsift.tcrdist` (`r ≤ 48` paired). |
| Construct assembly | H37 exogenous leaders → MART-1 native leaders. | `tcrsift assemble`: native contig signal peptides, automatic germline V/J completion for 5′-truncated contigs, and repeat-free focal codon optimization. |

## Copy-ready manuscript Methods templates

*Appendix D*

These three paragraphs document the two founding studies as executed and the unified `v3.44` workflow so collaborators can cite each analysis accurately without conflating earlier pipelines with current defaults.

### 1. H37 study (PFO004 / `h37-paper`, RCRF osteosarcoma project)

> Paired 10x Genomics single-cell RNA and V(D)J libraries from 15 single-peptide neoantigen expansion cultures were processed with Cell Ranger and filtered to cells with 500–100,000 UMIs, 250–15,000 detected genes, 2–8% mitochondrial reads, detectable CD3 transcripts, and productive α and β CDR3 chains. Lineage required a threefold ratio between `CD4` and summed `CD8A`/`CD8B` counts after adding a pseudocount of one. Clonotypes were defined by paired CDR3αβ amino-acid sequence and quantified under three counting schemes (single unambiguous pairs, fractionally split multi-chain cells, and complete plus unambiguously rescued β-only cells), retaining clones with at least three cells, at least 99% single-culture exclusivity, and no pathogen CDR3β match in VDJdb or IEDB. Peak within-culture frequency cutoffs were calibrated by 1D logistic regression against viral database matches across five nested false-discovery-rate tiers (0.0001 to 0.15), taking the union across counting schemes (26 CD8+ and 56 CD4+ receptors), and assembled as β–T2A–α constructs with canonical constants and CD8A/CD28 leaders. In `h37-paper`, culture and longitudinal TIL transcriptomes were normalized and z-scored separately within each culture or timepoint across Activation (`TNFRSF9`, `MKI67`), Cytolytic (`PRF1`, `GZMB`), and Exhaustion (`PDCD1`, `TOX`, `LAG3`, `HAVCR2`, `TIGIT`), alongside a Scanpy/Harmony single-cell tumor atlas.

### 2. MART-1 multi-sort TCR-seq study (`tcrsift v2.94.0`)

> Paired 10x Genomics 5′ gene-expression and V(D)J libraries across seven parallel HLA-A\*02:01 MART-1 (`ELAGIGILTV`) sorting arms (activation-marker sorting, dye-dilution proliferation, IFN-γ capture, and peptide–MHC tetramers) in three healthy donors were processed with `tcrsift v2.94.0` using culture bounds (250–15,000 genes, 500–100,000 UMIs, 2–8% mitochondrial reads, at least three CD3 UMIs, at least two UMIs per primary chain, and a threefold CD8/CD4 lineage ratio). Weighted partial-information attribution recovered α-dropout cells via shared CDR3β, split dual-β cells proportionally, and merged recurrent biological dual-α clones present in at least two cells and half of the β chain’s paired cells. Within each sort arm, CD8+ clones above 0.1% frequency were chosen by taking the union of the top 12 by frequency and the top 3 by PRISM, an equal-weight mean percentile rank of low neutral-PBMC k-mer publicness (`Ppost`) on both chains, high `TNFRSF9`/`MKI67` activation, and low seven-gene naive expression z-scored within each condition. Public IEDB, CEDAR, and VDJdb matches were retained as audit flags, and selected clones (62 constructs in donor B1-2 and 70 in B1-3) were assembled as contig-verified β–T2A–α coding sequences using native signal peptides with germline fallback and codon optimization.

### 3. Re-analyzing culture, sort, or fresh-TIL datasets on `tcrsift v3.44`

> Single-cell RNA and V(D)J libraries were analyzed with `tcrsift v3.44`. Expansion cultures retained the 2–8% mitochondrial window and weighted partial-chain attribution, selecting multi-peptide clones by logistic FDR (`tcrsift filter --method logistic`) and single-epitope multi-arm sorts by `tcrsift select --prism` with bundled neutral k-mer `Ppost` models, abundance-weighted chain exclusivity (`chain_exclusivity = min(w_αβ/w_α, w_αβ/w_β)`), and the `Differentiated` contrast. Fresh ex vivo tissue or blood disabled the 2% mitochondrial floor (0–8% MT) and ran `tcrsift prioritize`, qualifying clones within each donor, sample, and lineage via either a size-matched 99th-percentile mean null (2,000 draws) or hypergeometric high-cell enrichment (at least five cells above the 90th percentile, `P ≤ 0.01`), allocating slots by priority-tiered round-robin across `TumorReactive`, published tumor-reactive panels (`TRTpred`, `NeoTCR4/8/PBL`, `MANAscore`, `VanDerLeun_TRT`, `Oliveira_TumorSpecific`, `Meng_TR30`, `Hanada_CD8`, `Duhen_CD39_CD103`), and core state panels with raw `FOXP3` Treg auditing. Public specificity annotation used species-aware paired-chain matching plus native zero-dependency TCRdist (`tcrsift annotate --match-mode tcrdist`; default paired radius 48), and selected receptors were assembled with native contig leaders, germline V/J completion for truncated contigs, and repeat-free focal codon optimization.

## Point-by-point informatics replies to *J. Immunol.* reviewers

*Appendix E*

This appendix reproduces each computational question raised in the peer review of the H37 osteosarcoma manuscript (`JIMMUNOL-RA-2026-840`) together with self-contained, reviewer-facing responses, tables, and figures focused strictly on the single-cell RNA/TCR informatics methods used in the study.

### 1. CD4/CD8 assignment of the 26 Round 1 TCRs (Reviewer 1, Major 3c)

*Reviewer 1 comment: “How CD4-derived/MHCII restricted TCRs were selected from a CD8-focused bioinformatics pipeline is not discussed. When mapped back onto the scSeq data, how clear was the CD4/CD8 assignment of the four MHCII restricted TCRs vs the rest? E.g. TCR-T 25 recognizes the vaccine peptide as well as 11-mer peptides, but the authors still go on and predict binding to MHCI alleles. Wouldn’t the first step be to go back to the gene-expression data and verify this TCR is CD8-derived or possibly misassigned?”*

> **Response:** We mapped all 26 Round 1 tested TCRs back to the 91,493-cell scRNA-seq matrix and quantified droplet-QC-passing (`2–8%` MT, CD3, UMI, and gene filters) `CD4` versus `CD8A+CD8B` expression per clone across three sequential filtering corrections (Figures E1 and E2). Across the full repertoire (`37,589` QC-passing paired clones: `9,958` CD8-majority, `13,308` CD4-majority, `14,323` tie/no-coreceptor), **143** CD4-majority clones carried `≥ 1` dual-β CD8+ doublet, and **6,629 of 17,678** α-dropout (β-only) droplets failed mitochondrial/droplet QC (Figure E1B). In the Round 1 shortlist of 26 picks (Figure E1A, Figure E2): **(1)** expanding multi-chain (`CTaa`) records *before* assigning lineage removes **6 picks** (`TCR-1`, `TCR-7`, `TCR-8`, `TCR-9`, `TCR-13`, `TCR-14`) where 16–33 CD4+ cells were overridden by a single multi-chain CD8+ cell (5 dual-β doublets plus 1 dual-α cell for `TCR-7`; `TCR-9`: 33 CD4+ vs. 0 single-β CD8+ cells); **(2)** enforcing droplet QC (`2–8%` MT) on α-dropout cells before partial-β rescue removes **TCR-24** (`0` droplet-QC-passing single-β cells; 6 dying `>8%` MT β-only cells, 4 CD4+) and admits 1 untested candidate (`CAESPFSGTYKYIF/CASSQEGGTYEQYF`, `P15`, 0 cells in TILs/Round 2/SCT); and **(3)** clone-level paired CD4/CD8 majority voting (excluding dual-β doublets and counting Confident + Likely single-coreceptor cells) removes **3 picks** — **TCR-25** (paired cells tied 2 CD8+ vs. 2 CD4+, no CD8+ majority), **TCR-26** (0 QC-passing CD8+ vs. 2 CD4+ cells + 1 doublet, and CD4-assigned in matched TILs), and `TCR-17` (0 single-β paired cells). All four wet-lab-validated MHC class II vaccine hits (`TCR-9`, `TCR-24`, `TCR-25`, `TCR-26`) are reclassified out of the CD8+ shortlist (`TCR-1`, `TCR-7`, `TCR-9`, and `TCR-26` qualify on the CD4+ list), leaving 16 retained CD8+ clonotypes (`TCR-16` is 8 CD8+ vs. 1 CD4+ once 72 dying `>8%` MT β-only cells are excluded). In wet-lab testing of those 16 retained CD8+ clones, **0 validated against a minimal MHC-I vaccine epitope** (2 — `TCR-4` and `TCR-10` — showed peptide-independent IFNγ reactivity to autologous EBV-LCLs in both DMSO and peptide wells, and 14 were non-reactive); genuine minimal MHC-I vaccine-epitope reactivity was established only in Round 2 (`TCR-32` and `TCR-34`, `MAP2` `GRVVPFTKA` / `HLA-B*27:05`). We now include this audit in the revised manuscript and have removed the MHC-I binding analysis for `TCR-25`.

![Step-by-step lineage and QC filtering cascade across the 26 Round 1 CD8 picks and repertoire-wide clone and droplet counts on both sides of each filter.](assets/whitepaper/figures/appendix_e1_filtering_flow.svg)

*Figure E1.  A) Exact clone counts on both sides of the three lineage/QC filtering rules across the 26 Round 1 CD8+ picks (26 → 20 → 20 → 17). B) Repertoire-wide scope across all 37,589 droplet-QC-passing paired clonotypes (including 143 CD4-majority clones vulnerable to dual-β CD8+ doublet override) and all 17,678 β-only droplets (6,629 failing 2–8% MT / droplet QC).*

![Droplet-QC-passing scRNA-seq CD4 versus CD8 supporting cell counts across all 26 Round 1 tested TCRs grouped by filtering step.](assets/whitepaper/figures/appendix_e2_tcr26_cd4_cd8.svg)

*Figure E2.  Droplet-QC-passing (2–8% MT) single-β scRNA-seq CD4+ vs. CD8+ cell counts across all 26 Round 1 TCRs, stacked into paired αβ (dark) and β-only α-dropout (light) droplets (`paired+β-only` labeled at bar ends) so Step 3 paired-cell voting is directly visible. All 4 wet-lab-validated MHC-II hits (shaded) exit CD8+; among 16 retained CD8+ picks, 0 validated against a minimal MHC-I vaccine epitope (2 EBV-LCL DMSO+, 14 non-reactive).*

### 2. Per-culture QC, clonotype counts, and CD4/CD8 separation (Reviewer 1, Pipeline #1; Reviewer 2, Major #3)

*Reviewer 1 comment: “How many cells were sequenced per culture, how many clonotypes were retrieved? Did clonotypes clearly separate by CD4/CD8 expression? Such information would be useful for the reader to judge the quality of the scSeq dataset.”  Reviewer 2 comment: “In addition, data describing the expanded TCR clonotypes … are largely not included in the main body. Given their relevance to the study’s conclusions, these data should be included in greater detail.”*

> **Response:** Across the 15 single-peptide cultures, 91,493 droplets were sequenced and 53,391 passed droplet QC (500–100,000 UMIs, 250–15,000 detected genes, 2–8% mitochondrial reads, detectable CD3 transcripts) with complete paired αβ TCRs (Table below; Figure E3). Thirteen cultures showed healthy mitochondrial and library-complexity profiles (median 4.2%–5.6% MT, 2,000–3,068 detected genes, 53.5%–76.2% overall retention), whereas two cultures — `P3 (KDM3B)` and `P15 (EXOC4)` — experienced pronounced cellular stress: 91.2% of `P3` droplets (median 12.3% MT, 764 genes) and 74.8% of `P15` droplets (median 9.6% MT, 1,295 genes) fell outside the 2–8% MT window, combining with 40.6% and 52.1% unpaired-TCR dropout to exclude 93.9% and 86.6% of droplets overall. Within QC-passing paired cells, `CD4` and `CD8A+CD8B` expression separated cleanly into 18,819 Confident CD8+ (1,392 Likely CD8+) and 8,360 Confident CD4+ (12,473 Likely CD4+) cells, with only 1,736 ambiguous droplets (3.3%). Applying clone-level CD4/CD8 majority voting across all 15 cultures yields 17 scRNA-called CD8+ candidates (16 of the original 26 plus 1 untested clone) with zero wet-lab-validated CD8+ hits missed.

![Per-culture H37004 QC distributions showing mitochondrial percentage versus the 2 to 8 percent window, detected genes library complexity drop, and per-filter attrition across all 15 cultures.](assets/whitepaper/figures/appendix_e3_h37_qc_metrics.svg)

*Figure E3.  Per-culture droplet QC across all 91,493 sequenced cells in H37004. A) Mitochondrial transcript percentage (`percent.mt`) distributions versus the 2–8% culture window; P3 (median 12.3%) and P15 (9.6%) shift sharply above 8%. B) Concomitant 2–4× drop in detected genes per droplet in P3 (764) and P15 (1,295) versus healthy cultures (2,000–3,068). C) Per-filter attrition showing how elevated MT% and unpaired αβ TCR dropout jointly drove 93.9% (P3) and 86.6% (P15) overall exclusion.*

| Culture | Seq. cells | QC + paired | Conf/Like CD8+ | Conf/Like CD4+ | Uniq. paired | Uniq. CD8+ | Uniq. CD4+ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| P1 (EPG5) | 4,693 | 3,299 | 1,183 / 100 | 433 / 808 | 2,622 | 834 | 315 |
| P2 (KIF1C) | 4,345 | 3,207 | 983 / 56 | 841 / 715 | 2,170 | 697 | 322 |
| P3 (KDM3B) | 8,123 | 497 | 59 / 40 | 36 / 125 | 267 | 51 | 20 |
| P4 (BTD) | 2,917 | 2,084 | 733 / 42 | 353 / 504 | 1,704 | 564 | 230 |
| P5 (MYO15B) | 7,581 | 5,195 | 1,943 / 189 | 506 / 1,232 | 3,994 | 1,268 | 396 |
| P6 (SLC25A12) | 5,691 | 4,057 | 1,465 / 115 | 503 / 946 | 3,220 | 1,031 | 390 |
| P7 (TECPR1.C2) | 7,727 | 5,460 | 2,046 / 107 | 624 / 1,357 | 4,260 | 1,387 | 457 |
| P8 (TECPR1.C1) | 3,253 | 2,466 | 857 / 39 | 453 / 620 | 1,911 | 595 | 319 |
| P9 (MAP2) | 5,498 | 4,188 | 1,414 / 61 | 1,129 / 897 | 2,767 | 937 | 434 |
| P10 (DYNC1H1) | 4,157 | 2,993 | 1,115 / 41 | 643 / 639 | 2,267 | 784 | 387 |
| P11 (MYO9A) | 3,821 | 2,731 | 1,037 / 40 | 439 / 628 | 2,071 | 696 | 306 |
| P12 (NR2F2) | 11,636 | 7,983 | 3,098 / 195 | 922 / 1,885 | 5,876 | 1,999 | 604 |
| P13 (CUL9) | 5,192 | 3,259 | 1,207 / 82 | 479 / 784 | 2,560 | 826 | 352 |
| P14 (ADGRF5) | 9,252 | 4,949 | 1,560 / 147 | 901 / 1,155 | 3,354 | 1,093 | 381 |
| P15 (EXOC4) | 7,607 | 1,023 | 159 / 139 | 58 / 179 | 575 | 116 | 35 |
| **Total** | **91,493** | **53,391** | **18,819 / 1,392** | **8,360 / 12,473** | **37,318** | **12,878** | **4,948** |

### 3. Parallel CD4+ expansion and revised Supplemental Figure 2A (Reviewer 1, Major 3b & Pipeline #4)

*Reviewer 1 comments: “To further show that relevant antigen-specific expansion even takes place in vitro, the authors should do a parallel analysis of CD4-expressing T cells … Given the overall very low number of candidate peptide reactive TCRs identified, this would also help the reader to understand whether CD4 T cell responses to long peptide vaccination are much broader than CD8 responses.”  “Supplemental Figure 2 is difficult to understand. Not all colors shown in the figure are described in the legend. I would propose to highlight TCRs selected for validation in this figure. Once revised, it might even become a main Figure.”*

> **Response:** Parallel analysis of CD4+ T cells across all 15 long-peptide cultures confirms that in vitro expansion was substantially broader in the CD4+ compartment: **197** single-culture-exclusive non-viral CD4+ clones expanded to `≥ 3` complete cells (`≥ 99%` exclusivity) versus **54** CD8+ clones (**3.6-fold broader CD4+ expansion**, yielding **56** logistic-FDR-passing CD4+ candidates vs. **26** CD8+; Figure E4A). While synthesizing and testing an additional CD4+ TCR library is beyond the scope of the present revision, this quantitative CD4-vs-CD8 comparison directly explains both the moderate CD4-to-ELISpot correlation and why long-peptide whole-PBMC stimulation favored CD4+ responses. In Figure E4B, we provide a revised Supplemental Figure 2A with every clone category explicitly labeled in the legend (single-culture non-viral, multi-culture bystander `< 99%`, VDJdb/IEDB viral CDR3β match), the 0.333% logistic FDR threshold marked, and all tested Round 1 TCRs highlighted by experimental outcome (wet-lab-validated MHC-II hit, EBV-LCL reactive, non-reactive).

![Per-culture CD4 versus CD8 single-culture-exclusive clonal expansion and revised Supplemental Figure 2A showing all clone classes, the 0.333 percent logistic FDR threshold, and tested TCR outcomes.](assets/whitepaper/figures/appendix_e4_per_culture_cd4_cd8.svg)

*Figure E4.  A) Single-culture-exclusive non-viral clones (≥3 complete cells, ≥99% exclusivity) per peptide culture, showing 3.6× broader CD4+ expansion (197 vs. 54 clones). B) Revised Supplemental Figure 2A plotting peak CD8+ frequency against single-culture exclusivity with every color class labeled, the 0.333% logistic FDR cutoff, wet-lab-tested TCR outcomes, and the single non-patient-HLA CMV-excluded clone above cutoff (*TCR-24/26 entered via partial-β rescue).*

### 4. Viral TCR exclusion and HLA restriction (Reviewer 1, Pipeline #2)

*Reviewer 1 comment: “TCRs associated with viral reactivity were excluded. Was the reported HLA restriction of the public TCRs considered in this step? If not, this could have led to exclusion of relevant TCRs.”*

> **Response:** The initial viral-exclusion step matched exact CDR3β sequences against VDJdb and IEDB without filtering by patient HLA restriction, and we agree that HLA-agnostic β-chain matching can in principle exclude a relevant clone restricted by a different allele. To quantify the actual impact on this dataset, we audited all 543 VDJdb/IEDB β-matched CD8+ clones (7.1% of 7,671 complete CD8+ clones) against the patient’s six HLA Class I alleles (`HLA-A*01:01`, `HLA-A*24:03`, `HLA-B*08:01`, `HLA-B*27:05`, `HLA-C*01:02`, `HLA-C*07:01`). Only four viral-flagged CD8+ clones passed both `≥ 3` cells and `≥ 99%` single-culture exclusivity, and only two cleared the 0.333% logistic FDR cutoff: `CAGQPGSSNYKLTF/CASSVQGATEAFF` (`P12`, 0.530%, `HLA-A*03:01` CMV — which still entered the 26-TCR shortlist via multi-chain counting as `TCR-14`, proved CD4-skewed, and tested negative) and `CALSELTGGGNKLTF/CASSPSDYGYTF` (`P14`, 6 cells, 0.446%, `HLA-A*02:01` CMV). Thus only **one** CD8+ clone above cutoff was excluded due to a non-patient-HLA database entry, and retrospective lookup confirmed it had zero cells in matched tumor biopsies, Round 2 DC co-cultures, and the single-chain-trimer screen. We now explicitly note this limitation in Methods and recommend paired-chain (`CDR3αβ`) audit flagging rather than hard β-only exclusion in future analyses.

### 5. Expansion specificity parameters without a sequenced DMSO control (Reviewer 1, Pipeline #3)

*Reviewer 1 comment: “It is unclear from the description which parameters are used to define antigen-specific expansion of a clonotype. While a negative control is included in the assay, it seems that this is not used to assess specificity vs unspecific expansion. Please clarify.”*

> **Response:** The reviewer is correct that the unstimulated DMSO negative-control well was not sequenced. Instead, because the 15 cultures stimulated the same PBMC pool against 15 distinct individual peptides, the **other 14 heterologous peptide cultures served as internal negative controls** for nonspecific and bystander expansion. Specifically, a clonotype was defined as antigen-specifically expanded only if it satisfied three quantitative criteria: (1) `≥ 3` cells in its dominant peptide culture, (2) **single-culture exclusivity** `f_max / Σf_1..15 ≥ 0.99` (clones expanding nonspecifically across multiple wells fall below 0.99, reducing CD8+ candidates from 846 to 132), and (3) peak within-culture frequency exceeding the 1D logistic regression FDR cutoff calibrated against pathogen-matched false positives across five nested FDR tiers (`0.0001–0.15`; thresholds `0.333%` for complete single pairs, `0.393%` for fractionally split multi-chain cells, and `0.447%` for partial-β rescued cells). We now state these exact parameters in Methods and acknowledge that sequencing an unstimulated control well would further guard against stochastic single-well bystander drift (consistent with the two EBV-LCL-reactive and 14 non-reactive CD8+ picks).

### 6. Round 2 selection basis and Supplemental Figure 8B (Reviewer 1, Minor #2)

*Reviewer 1 comment: “Supplemental Figure 8B needs to be revised to help the reader understand what TCR selection was based on and why some TCRs disregarded in the first assay were selected in the second run. Please include TCR numbering and highlight TCRs tested reactive.”*

> **Response:** Of the 10 Round 2 TCRs (`TCR-27`–`TCR-36`), 9 were selected from the isolated-CD8+ T cell + autologous-DC five-peptide pools (`Pools 1–3`) and 1 from the PBMC + anti-MHC-II blockade pool, based on stricter CD8+ lineage filtering, high within-pool expansion, and single-pool specificity (Figure E5). In direct contrast to Round 1 (where 10 of 26 picks showed CD4+ or QC leakage), **all 10 of 10 Round 2 clones show pure CD8+ scRNA-seq lineage** (0 CD4+ cells in 9 of 10 clones; 1,320 CD8+ vs. 1 CD4+ in `TCR-27`), splitting cleanly into 5 clones expanded directly in the UNC CD8+ + DC pools (`TCR-27`, `30`, `34`, `35`, `36`; 31–1,311 CD8+ cells) and 5 clones detected at 1 CD8+ cell in UNC DC/PBMC+αMHC-II and 96–475 CD8+ cells in parallel BLCL pools (`TCR-28`, `29`, `31`, `32`, `33`). Retrospective lookup across all 91,493 Round 1 droplets showed that only 4 of the 10 Round 2 clones were detected at all in Round 1 (`TCR-27`, `TCR-31`, and `TCR-33` fell below Round 1 exclusivity cutoffs; `TCR-28` sat at 1 cell / ~0.01%), and **both validated MAP2 frameshift CD8+ hits (TCR-32 and TCR-34, Pool 2) had zero cells across all 15 Round 1 cultures**. Comparing coreceptor and effector/activation markers across stages (Figure E5B) shows high `CD8`, near-zero `CD4`, and strong `PDCD1`/`GZMB`/`PRF1`/`IFNG` elevation in the Round 2 `MAP2` hits (notably `TCR-34` at `1.89` mean `PDCD1` and `4.95` `PRF1` in DC co-culture) relative to Round 1’s non-reactive CD8+ clones (`0.00` median `PDCD1` and `IFNG`).

![Round 2 TCR-27 to TCR-36 scRNA-seq CD4 versus CD8 cell counts and pool origin alongside a mean UMI marker heatmap comparing Round 2 clones against Round 1 outcome groups.](assets/whitepaper/figures/appendix_e7_round2_comparison.svg)

*Figure E5.  Round 2 companion to Figure E2 and cross-stage marker comparison. A) scRNA-seq CD4+ vs. CD8+ cell counts (log scale) and culture origin across all 10 Round 2 TCRs (`TCR-27`–`36`), confirming 10/10 pure CD8+ lineage and zero Round 1 droplets for both validated `MAP2` frameshift MHC-I hits (`TCR-32` & `TCR-34`). B) Mean UMI expression of `CD8`, `CD4`, `PDCD1`, `GZMB`, `PRF1`, and `IFNG` across all 10 Round 2 clones (primary expanded pool) contrasted with Round 1 outcome-group medians.*

### 7. MHC-I allele breadth and `TCR-32` epitope prediction (Reviewer 1, Minor #3 & Major)

*Reviewer 1 comments: “The discussion states that reactivity is observed across 5 HLA alleles … data shown do not allow any conclusion on MHC I restriction of these responses. Based on PBMC Elispot they might all be CD4-mediated.”  “The authors suggest that the epitope predicted for TCR-32 might not be correct. This could easily be investigated and discussed with respect to the accuracy of HLA-binding prediction, especially for less common HLA-alleles.”*

> **Response:** We agree and have revised the Discussion to clearly separate *predicted MHC class I candidate epitopes contained within ELISpot-positive long peptides* from *experimentally confirmed MHC class I restriction* (demonstrated here for `TCR-32` and `TCR-34` on `HLA-B*27:05`). Regarding `TCR-32`, we clarify that the predicted 9-mer (`GRVVPFTKA`) clearly elicited reactivity, so the prediction was not wholly incorrect; however, standard MHC-I binding predictors have sparser training data for less common alleles such as `HLA-B*27:05` and frameshift-derived sequences, and a 1–2 amino-acid register shift or 8-/10-/11-mer length variant within the vaccine long peptide commonly accounts for stronger reactivity to the long peptide than to a single predicted 9-mer core.

### 8. End-to-end study synthesis, root-cause accounting, and transcriptional signatures (Reviewer 1, Major 1–3; Reviewer 2, Major #3)

*Reviewer synthesis: How all 36 tested TCRs across Round 1 (n = 26) and Round 2 (n = 10) fit together, what drove false positives versus validated SNV (MHC-II) and frameshift (MHC-I) hits, and whether single-cell transcriptional signatures and Treg filtering improve selection precision beyond clonal expansion alone.*

> **Response:** Combining the Round 1 (26 tested TCRs) and Round 2 (10 tested TCRs) datasets resolves both the low initial precision and the shift from MHC-II SNV hits to MHC-I frameshift hits (Figure E6A–B). In Round 1, **16 of 22 non-vaccine picks** reflected preventable computational or culture-stress artifacts: 5 CD4+ clones flipped by pre-expansion multi-chain grouping (`TCR-1`, `7`, `8`, `13`, `14`; 4 from ELISpot-negative wells), 6 picks in stressed `P3`/`P15` driven solely by unfiltered `>8%` MT β-only rescue (`TCR-3`, `16–19`, `21`), 3 tiny `2–3`-cell `P15` clones inflated by the collapsed `159`-cell CD8+ denominator (`TCR-20`, `22`, `23`), and 2 synthesis slots spent on one uncollapsed dual-α clone (`TCR-5`, `6`). Of the remaining 6 clean single-α CD8+ clones, 2 came from ELISpot-negative/low wells (`TCR-12`, `15`), 2 were unannotated EBV-LCL-reactive memory CD8+ clones (`TCR-4`, `10`), and 2 were bystanders in CD4-driven wells (`TCR-2`, `11`). Meanwhile, all 4 validated Round 1 vaccine hits (`TCR-9`, `24`, `25`, `26`) were MHC-II SNV clones from strongly ELISpot-positive wells (`P10`, `P15`), whereas both validated `MAP2` frameshift MHC-I hits (`TCR-32`, `TCR-34`; `GRVVPFTKA` / `HLA-B*27:05`) required isolated CD8+ T cell + autologous DC cross-presentation in Round 2 (0 droplets in Round 1). Retrospectively evaluating single-cell transcriptional signatures across both rounds (Figure E7) shows that gene-expression scoring substantially outperforms clonal expansion alone when matched to assay context: in Round 1, pairing an activation-induced marker score (`AIM`: `TNFRSF9` + `TNFRSF4`) with `FOXP3 < 50%` Treg exclusion lifted AUROC from `0.750` to `0.844` (`p = 0.042`, removing 6 of 22 non-hits including Treg false positives `TCR-7` and `TCR-8` with 0 hits lost), whereas chronic CD8 TIL programs sat at or below chance (`NeoTCR8` `0.47`, `MANAscore` `0.34`). Conversely, in Round 2 isolated CD8+ + DC cultures, published CD8 tumor-reactive and exhaustion/activation gene programs (`NeoTCR8`, `MANAscore`, and `CXCL13/CD39/PD1/4-1BB`) each ranked `TCR-32` and `TCR-34` **#1–#2 (AUROC 1.00)** and a sequence-rarity + activation composite reached `0.97`, compared with `0.44` for clone size alone (with small-sample caution at `n = 2` hits vs. `8` non-hits).

![End-to-end H37004 discovery map showing Round 1 and Round 2 root-cause breakdowns across all 36 tested TCRs and a structured map linking each peer-review question to its quantitative resolution.](assets/whitepaper/figures/appendix_e5_study_overview_and_causes.svg)

*Figure E6.  A) Unified outcome and root-cause accounting across all 36 tested H37004 TCRs in Round 1 (whole PBMC, n = 26) and Round 2 (CD8+ + DCs and PBMC + anti-MHC-II, n = 10). B) Cross-reference mapping each major peer-review question to its quantitative resolution.*

![Retrospective transcriptional signature and FOXP3 Treg-filter benchmark across Round 1 whole-PBMC cultures and Round 2 isolated CD8 plus autologous DC cultures.](assets/whitepaper/figures/appendix_e6_signature_benchmark.svg)

*Figure E7.  Retrospective transcriptional signature AUROCs across both rounds. A) Round 1 (n = 26: 4 MHC-II SNV hits vs. 22 non-hits), comparing all 26 picks vs. FOXP3 < 50% Treg exclusion (n = 20, dropping 6 non-hits with 0 hits lost). B) Round 2 CD8+ + DC cultures (n = 10: 2 MAP2 frameshift MHC-I hits vs. 8 non-hits), contrasting clone size (0.44) vs. published CD8 tumor-reactive and activation/exhaustion programs (1.00, ranking TCR-32 & TCR-34 #1–#2).*
