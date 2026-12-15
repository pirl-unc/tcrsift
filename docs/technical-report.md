# TCRsift: Prioritizing and assembling antigen-reactive T cell receptors from single-cell sequencing

Statistical clonotype selection and empirical evaluation across 15 harmonized public single-cell cohorts

*Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA*

**December 2026** · [Download Technical Report PDF](assets/technical-report/tcrsift-technical-report.pdf) · [Download Word](assets/technical-report/tcrsift-technical-report.docx) · [Preprint Draft (WIP) PDF](https://github.com/pirl-unc/tcrsift/blob/main/preprint/tcrsift-preprint-main.pdf) · [Reanalysis methods](https://github.com/pirl-unc/tcrsift/blob/main/benchmarks/REANALYSIS_METHODS.md)

### Abstract

Single-cell RNA and paired V(D)J sequencing routinely recover thousands of T cell receptor (TCR) clonotypes per sample, yet downstream cloning can test only tens to hundreds. Candidate selection is confounded by clone-size variance, coreceptor transcript dropout, regulatory T cell (Treg) infiltration, chain-pairing promiscuity, and tissue-specific shifts in T cell state.

Here we present **TCRsift**, an open-source framework for single-cell TCR prioritization and construct assembly. TCRsift integrates droplet quality control, coreceptor lineage voting, within-stratum expression scoring, and size-matched empirical nulls across clone-mean and minority-subset evidence routes. It adds abundance-weighted chain-exclusivity deflation, priority-tiered round-robin budgeting, database and multimer auditing, and full-length β–T2A–α coding sequence assembly.

Evaluating 21 scoring rules across 15 harmonized human and mouse cohorts (16 contrasts) and nine external tools reveals five functional axes. Published “tumor-reactive” signatures do not detect cancer per se; they report chronic tissue-localized or actively recalled TCR engagement. The same panels fire in non-malignant colon tissue-resident memory (TRM), autoimmune mouse islets (50/51 sister clones higher in islet than spleen; AUROC 0.97), cancer blood, and Day-7 vaccine recall (r = 0.71–0.80 with solid TILs). Within those TIL panels, exhaustion/TRM-selective signatures (`TRTpred`, `NeoTCR4`, `MANAscore`) reject resting viral memory (`TRTpred` 0.41), whereas memory-leaking panels (`Meng_TR30` 0.88, `NeoTCR8` 0.87) fire strongly in resting blood. Activation-induced marker (`AIM`) panels are the strongest intratumoral Treg magnets (0.82–0.84) yet the only transcriptional panels surviving PD-1⁺ pre-sorting. Clone size acts orthogonally—trailing in labeled solid TILs (0.34–0.49 vs. 0.78–0.81) while leading when pre-sorting or unlabeled backgrounds compress transcriptional contrast (0.73–0.74).

### Introduction

Translating single-cell immune profiling into engineered TCR therapies or epitope discovery requires compressing 10³–10⁵ paired receptors into a shortlist of 10–200 candidates. Simple heuristics fail in predictable ways. Ranking by clonal expansion favors abundant viral or germline-biased bystanders over smaller, freshly engaged clones. Ranking by raw clone-mean expression inflates noisy two-cell spikes while missing large clones with an active subpopulation. Applying one solid-tumor exhaustion panel across blood, post-therapy biopsies, short-term cultures, or non-solid organs misreads how T cell transcription shifts across tissues and time.

Existing open-source tools address valuable individual stages of single-cell TCR analysis. General repertoire toolkits—such as `scirpy` [3], `scRepertoire` [39], `Dandelion` [40], and `STARTRAC` [41]—excel at clonal diversity, contig re-annotation, lymphocyte developmental trajectories, and cross-tissue lineage tracking. Sequence-based and multimodal integration methods—including `tcrdist3` [4], `GLIPH2` [44], `CoNGA` [42], `TESSA` [43], and `MixTCRpred` [45]—discover convergent sequence motifs, joint sequence–expression neighborhoods, or binding to curated epitopes. Gene-expression scorers (`Scanpy` [1], `UCell` [2]) and supervised tumor-reactivity models (`NeoTCR` [27, 33], `MANAscore` [28], `TRTpred` [26], `PredicTCR` [46], and bone-marrow `TFiT` [38]) rank reactive transcriptional states, while `muon` / DSB [5, 6] and `ICON` [47] denoise pMHC multimer counts, `OLGA` [7] and `soNNia` [8] model recombination and selection probabilities, and `stitchr` [9] and `DNAChisel` [10] stitch or codon-optimize receptor constructs. In practice, however, translating raw single-cell data into a synthesis-ready TCR shortlist still requires gluing together ad hoc scripts across incompatible data models while leaving clone-size variance calibration, Treg exclusion, coreceptor dropout rescue, doublet-resistant chain exclusivity, donor/panel slot budgeting, and native-contig construct assembly unsolved.

TCRsift addresses these failure modes inside one auditable pipeline, from Cell Ranger outputs through synthesis-ready DNA constructs (Table 1). Rather than hard-coding one universal exhaustion score, TCRsift provides modular context presets spanning fresh tissues, blood, expansion cultures, and short paired restimulation assays, coupled with clone-size-calibrated empirical nulls, database holdout-aware specificity auditing, and germline-assisted construct assembly.

Running one calibrated scoring engine across 15 harmonized public human and mouse datasets [11–25]—and benchmarking all six pipeline stages head-to-head against nine external tools [1–10]—also turns the software into an empirical probe of what transcriptional and sequence features actually separate antigen-reactive clones from controls across tissues, sorting gates, and timepoints.

**Table 1.** TCRsift selection workflows mapped by experimental starting material and primary evidence.

| Starting material | Core biological question | Primary selection evidence |
| --- | --- | --- |
| Fresh tumor or blood | Which clones occupy a target transcriptional state? | Calibrated expression, chain exclusivity, and clone size |
| Expansion cultures | Which clones accumulated in one peptide well? | Within-culture counts, frequency, and multi-well exclusivity |
| Paired restimulation | Which persistent clones responded to short-term peptide? | Paired activation-score delta and Fisher count enrichment |
| Single-cell atlas* | Which cell types and lineages populate the tissue? | Normalized expression, clustering, and lineage annotations |

*\*This manuscript evaluates the clonotype-selection workflows; the companion single-cell atlas module (`tcrsift cells`) is documented in the software documentation.*

## Functional scoring axes across 15 public cohorts

*Results*

To test what single-cell TCR scoring rules actually measure across tissues, antigen classes, and assay designs, we harmonized 15 public human and mouse RNA + V(D)J cohorts [11–25] (Figure 1; Supplementary Table S1). The cohorts span cloned TCR functional assays [11–14], pMHC multimer binding [15, 16, 19, 20, 24, 25], paired ex vivo peptide restimulation [21], and tissue or lineage controls [17, 18, 22, 23], covering tumor/neoantigen, oncovirus, autoimmune/self, vaccine/pathogen, and tissue/lineage contrasts.

![Overview of the 15 harmonized public human and mouse single-cell validation cohorts grouped by experimental labeling assay.](assets/technical-report/figures/public_datasets_ground_truth.svg)

*Figure 1.  Overview of the 15 harmonized human and mouse single-cell validation cohorts, grouped by labeling assay (left brackets), showing species, T-cell lineage, antigen category (matching Figure 2’s ribbon), and evaluated positive versus comparator clonotype counts. Solid gray bars denote defined negative controls; hatched gray bars mark comparisons against all other clones in the sample when no explicit negatives were tested (full accessions and caveats in Supplementary Table S1).*

We scored 21 rules under identical donor, sample, and lineage stratification across 16 contrasts from these cohorts (Figure 2; gene counts, full short-panel markers, and pairwise gene overlap in Supplementary Figures S9–S10 and Supplementary Table S2). The rules span ten published tumor-reactive signatures [11, 26–33], eight core state panels, legacy 4-term PRISM, sequence-only `−Ppost`, and clone size. Grouping rows by empirical functional axis and columns by immune regime exposes a clear block structure.

![Clone-level AUROC for 21 scoring rules grouped into five functional axes across 16 public contrasts organized into six biological regimes.](assets/figures/signature_benchmark_16cohorts.svg)

*Figure 2.  Clone-level AUROC across 16 public contrasts grouped by functional signature axis (right brackets) and biological regime (top brackets) with antigen-class ribbon; row subtitles indicate source study and up/down gene counts (complete marker lists and pairwise overlap in Supplementary Figures S9–S10 and Table S2). Oh Bladder CD4⁺ TIL is oriented as Treg versus CD4⁺ effector (`1 − AUROC`) so red denotes enrichment on Tregs, matching every other non-tumor column. 10x Blood shows the two-donor mean; dashes mark unavailable chains or orthologs.*

### Published TIL signatures split into exhaustion/TRM-selective versus memory-leaking axes

Across the four antigen-validated solid-tumor TIL cohorts (Meng [11], Chiffelle [12], Caushi [13], Veatch [14]), nine published and core TIL panels cluster tightly at 0.70–0.78 mean AUROC. `TRTpred` [26] (0.784), `NeoTCR4` [27] (0.779), and TCRsift’s nine-gene `TumorReactive` (0.765) lead closely, with two-gene `Duhen` [29] at 0.637. Every transcriptional TIL panel beats legacy PRISM (0.608), `−Ppost` (0.543), and clone size (0.477).

Steady-state healthy resting blood (`10x Blood` [19]: Flu/EBV/CMV memory vs. naive MART-1), however, divides those ten TIL panels into two distinct sub-families. **Exhaustion/TRM-selective panels** (`TRTpred` [26], `NeoTCR4` [27], `MANAscore` [28], `Oliveira` [31], `VanDerLeun_TRT` [30], `Duhen` [29]) stay low or moderate in resting viral memory (`TRTpred` 0.41, `MANAscore` 0.56, `Oliveira` 0.57). `TRTpred` achieves the sharpest rejection of both resting viral memory (0.41) and ulcerative colitis (0.42) because its 89 downregulated genes explicitly subtract generic effector-memory transcripts. By contrast, **mixed exhaustion-plus-memory panels** (`Meng_TR30` [11] 0.88, `NeoTCR8` [27] 0.87, `TumorReactive` 0.77, `Hanada_CD8` [32] 0.76) fire as strongly on resting viral memory as circulating effector markers (`Differentiated` 0.89, `AntigenExperienced` 0.88).

### Active blood phenocopies solid-tumor TILs, not resting blood

Circulating T cells undergoing active antigen engagement closely mirror intratumoral TILs rather than steady-state resting blood. Across the 18 transcriptional panels, Pulliam’s circulating Merkel cell carcinoma (MCC) blood [16] and Minervina’s Day-7 vaccine recall [20] correlate strongly with Meng PDAC TILs [11] (Spearman r = 0.71 and r = 0.80) and with Chiffelle [12] and Veatch [14] TILs (r = 0.71). Non-malignant colon TRM (Boland [18]) and autoimmune mouse islets (Kasmani [24]) likewise activate the same TIL modules (Caushi lung [13] vs. Kasmani islet [24] r = 0.79).

Outside chronic tissue or recent recall, other axes dominate. In acute pediatric MIS-C blood (Ramaswamy `GSE166489` [22]), circulating effector panels lead (`NeoTCR_PBL` [33] 0.70, `NeoTCR8` 0.68, `Cytolytic` 0.67) while `TumorReactive` sits at chance (0.50). In 16-hour peptide restimulation [21], rapid activation and cytokine panels rise ahead of static exhaustion and proliferation markers.

### TCR activation and circulating effector panels invert across Tregs and oncovirus TILs

Orienting Oh’s bladder CD4⁺ TIL cohort [17] as Treg versus CD4⁺ effector reveals an exact mirror-image polarity across the lower half of Figure 2. TCR-activation panels (`AIM` 0.84, `AIMBroad` 0.82, `AcuteActivation` 0.68) are the strongest Treg magnets in the benchmark. Yet they are also the **only** transcriptional panels staying consistently above 0.57–0.70 across both PD-1⁺-sorted or unlabeled oncovirus TIL cohorts (`Eberhardt` [15] 0.57–0.59, `Pulliam MCC TIL` [16] 0.62–0.70; Spearman r = 0.76 between Eberhardt and Treg).

Circulating effector panels show the exact opposite sign. They actively avoid Tregs (`AntigenExperienced` 0.14, `Differentiated` 0.17, `Cytolytic` 0.28) and invert inside PD-1⁺-saturated oncovirus TILs (0.34–0.39). Meanwhile, clone size acts orthogonally to every transcriptional axis. It scores at or below chance in labeled solid TILs (0.48), colon TRM (0.41), and autoimmune islets (0.13), yet leads (0.73–0.74) whenever pre-sorting or unlabeled backgrounds compress transcriptional contrast.

## Why TIL signatures succeed or invert: denominators, PD-1⁺ sorting, and therapy timing

*Results*

Zooming into the five human solid-tumor CD8⁺ TIL cohorts (33 patients) clarifies why transcriptional scores dominate some tumor biopsies and invert in others (Figure 3; Table 2). **Meng** (PDAC, `GSE254250` [11]) and **Chiffelle** (melanoma baseline, `GSE222448` [12]) tested cloned TCRs against autologous tumor cells, establishing verified tumor-reactive (TR) and non-reactive (NTR) controls. **Caushi** (NSCLC post-anti-PD-1, `GSE176021` [13]) separated MANAFEST neoantigen (MANA) from Flu/EBV/CMV viral clones. By contrast, **Eberhardt** (HPV⁺ HNSCC, `GSE180268` [15]) and **Pulliam** (MCC, `GSE227708` [16]) labeled oncovirus-specific clones via pMHC multimers against *unlabeled* TILs.

![Paired TumorReactive versus clone-size AUROC across five human solid-tumor CD8+ TIL cohorts. An AUROC of 0.50 represents chance ordering for the stated comparison.](assets/figures/benchmark_auroc_by_dataset.svg)

*Figure 3.  Paired clone-level AUROC (95% bootstrap intervals) comparing TCRsift’s nine-gene TumorReactive score (blue circles) against clone size (slate squares) across five human solid-tumor CD8⁺ TIL cohorts. Solid symbols mark cohorts with defined negative controls; hollow symbols mark unlabeled backgrounds. Dashed line marks chance (0.50).*

**Table 2.** Clone-level AUROC of `TumorReactive` versus clone size across five human solid-tumor CD8⁺ TIL cohorts.

| Cohort | Ground-truth comparison | TumorReactive AUROC | Clone size AUROC |
| --- | --- | --- | --- |
| Meng, pancreas [11] | 94 autologous TR vs. 55 tested NTR | 0.81 | 0.34 |
| Chiffelle, melanoma [12] | 72 autologous TR vs. 94 tested NTR | 0.78 | 0.49 |
| Caushi, lung [13] | 18 MANA neoantigen vs. 13 viral clones | 0.69 | 0.45 |
| Eberhardt, head & neck [15] | 56 HPV16 E2 Tet⁺ vs. 710 unlabeled PD-1⁺ sorted | 0.47 | 0.74 |
| Pulliam, Merkel cell [16] | 5 MCPyV multimer⁺ vs. 53 unlabeled TILs | 0.58 | 0.73 |

### Labeled negative controls favor transcriptional reactivity over clone size

Where tested non-reactive or viral controls were available, exhaustion/reactivity panels decisively beat clone size. In Meng PDAC [11], `TumorReactive` reached AUROC 0.81 while clone size dropped to 0.34 because many of the largest intratumoral expansions were verified non-reactive bystanders.

Default size-matched cutoffs admitted 73% of reactive clones versus 31% of tested non-reactive clones. Priority-tiered scheduling with tissue-matched backfill picked 26 reactive and 2 non-reactive clones at a 50-slot budget (compared with 14 and 1 under flat scheduling) and 43 reactive versus 3 non-reactive clones at 100 slots (compared with 35 and 7 under flat scheduling). In Chiffelle melanoma [12], `TumorReactive` scored 0.78 versus 0.49 for clone size, and TCRsift’s solid-tumor shortlist (196 qualifying slots at a 200-slot budget) recovered 27 reactive versus 13 non-reactive clones (67.5% tested precision). In Caushi NSCLC [13], `TumorReactive` reached 0.69 versus 0.45; `MANAscore` [28] scored 0.78 there, but its three genes were derived on Caushi itself and cannot serve as an independent benchmark.

### PD-1⁺ pre-sorting and unlabeled backgrounds invert the ranking

In Eberhardt HPV⁺ HNSCC [15] and Pulliam MCC TIL biopsies [16], clone size outperformed `TumorReactive` (0.74 vs. 0.47 and 0.73 vs. 0.58). This inversion reflects assay design rather than an absence of transcriptional signal in oncovirus-specific T cells.

Eberhardt FACS-sorted exclusively PD-1⁺ CD8⁺ TILs before sequencing, stripping out the PD-1⁻ bystander tail and leaving high baseline exhaustion across the unlabeled comparator pool (background mean log(1+CP10K): `CXCL13` 1.70, `PDCD1` 0.58, `LAG3` 0.72, `ITGAE` 0.94). Moreover, the positive set labels only two `HLA-A*01:01` HPV16 E2 epitopes, while the 710 unlabeled PD-1⁺ comparators include unmeasured HPV E6/E7, non-`A*01:01` HPV, and neoantigen-reactive TILs with slightly higher terminal-exhaustion expression (`LAG3`, `HAVCR2`, `TOX`, `TNFRSF9` single-gene AUROC 0.41–0.50); meanwhile, consistent with Eberhardt’s main finding, HPV E2-tetramer⁺ clones retain a prominent `IL7R`⁺ progenitor subset in tumor (single-gene `IL7R` AUROC 0.66) alongside stronger clonal expansion (mean 21.3 vs. 11.1 cells, clone-size AUROC 0.74). Pulliam’s paired peripheral blood cohort [16] proves the comparator-pool effect directly. When the exact same MCPyV-specific clones are contrasted against defined CMV/EBV/Flu blood controls, transcriptional panels jump to 0.79–0.87 AUROC (`MANAscore` 0.87, `NeoTCR4` 0.86, `TRTpred` 0.82, `NeoTCR_PBL` [33] 0.82, `TumorReactive` 0.79) and beat clone size (0.72). Replacing those viral controls with unlabeled expanded blood clones drops `NeoTCR_PBL` from 0.82 to 0.62, while single-gene `CXCL13` sits at chance (0.50).

### Post-ACT inflammation narrows bystander separation over time

Sampling time relative to therapy compresses transcriptional contrast much like PD-1⁺ pre-sorting. In Chiffelle’s paired pre-ACT (`T0`, 8 biopsies) versus Day-30 post-ACT (`T30`, 6 biopsies) melanoma subset [12] (Figure 4), `TumorReactive` AUROC fell from 0.74 to 0.61. Tested shortlist precision dropped from 10/16 (62.5%) to 2/7 (28.6%) as post-infusion inflammation activated bystander TILs.

![Chiffelle’s longitudinal melanoma subset, before therapy and at day 30. TR, tumor-reactive; NTR, non-tumor-reactive. This paired-timepoint analysis uses a different subset from the five-cohort baseline comparison.](assets/figures/blood_cd4_auroc_chiffelle_act.svg)

*Figure 4.  Longitudinal signature AUROC in Chiffelle’s paired pre-ACT (T0) versus Day-30 post-ACT (T30) melanoma biopsies (TR, tumor-reactive; NTR, non-tumor-reactive).*

## Microenvironment and timing, not malignancy, drive the transcriptional state

*Results*

### Identical TCRs adopt a “tumor-reactive” program inside autoimmune islets

Holding receptor specificity constant across two organs directly tests whether TIL signatures measure cancer specificity or chronic tissue engagement. Kasmani’s NOD autoimmune diabetes cohort (`GSE200608` [24]) sorted `H-2Kd` IGRP₂₀₆–₂₁₄ (`KYNKANVFL`) self-antigen tetramer-positive CD8⁺ T cells from both inflamed pancreatic islets and spleens (Figure 5).

Among 51 sister clonotypes carrying identical paired CDR3αβ sequences in both organs, **50 of 51** scored higher on mouse `TumorReactive` inside the islet than in the spleen. Across all expanded IGRP⁺ clones (59 islet vs. 75 splenic), mouse `TumorReactive` reached AUROC 0.97 in a non-malignant autoimmune setting. Within the islet itself, comparing IGRP tetramer-positive against tetramer-negative islet clones dropped AUROC to 0.71, reflecting other autoreactive specificities in the tetramer-negative pool.

![Mouse islet versus spleen (circles) and within-islet tetramer-positive versus tetramer-negative (squares) comparisons in the Kasmani cohort.](assets/figures/mouse_auroc_kasmani.svg)

*Figure 5.  Murine signature AUROC in Kasmani’s NOD diabetes cohort comparing IGRP tetramer-positive clones in pancreatic islets versus spleen (circles) and within-islet tetramer-positive versus tetramer-negative clones (squares).*

### Non-malignant human colon TRM and colitis activate the same TIL panels

Human mucosal tissue confirms the same principle without cancer. In Boland’s human rectal colon cohort (`GSE125527` [18]), solid-tumor TIL panels separated healthy colon TRM from matched blood at 0.69–0.78 AUROC (`AIMBroad` 0.78, `NeoTCR4` 0.75, `TRTpred` 0.73, `TumorReactive` 0.69), while blood-trained `NeoTCR_PBL` inverted to 0.24. Comparing inflamed ulcerative colitis TRM against healthy colon TRM further elevated `Meng_TR30` (0.75) and `MANAscore` (0.70).

### Resting blood resolves state rather than epitope, while recall and 16-hour stimulation shift axes

Resting blood from healthy donors sets a baseline for what gene expression alone can separate. Across 10x Genomics’ 50-dextramer Healthy Donors 1 and 2 [19] (Figure 6), the effector-minus-naive `Differentiated` panel separated viral memory clones (Flu, EBV, CMV) from naive germline-biased MART-1 precursors at AUROCs of 0.84 and 0.94. Clones recognizing different viruses, however, share nearly identical memory states; epitope identity in resting blood requires multimer binding or sequence matching.

![Memory and naive reference populations from two 10x donors. The result measures a cell-state contrast with known labels.](assets/figures/benchmark_infectious_auroc_memory_vs_naive.svg)

*Figure 6.  Per-donor clone-level AUROC (95% bootstrap intervals) separating viral memory from naive MART-1 precursors across TCRsift’s core blood panels in 10x Healthy Donors 1 and 2.*

Perturbing peripheral blood immediately shifts which scoring axes work. In Minervina’s longitudinal SARS-CoV-2 cohort (`Zenodo:6232103` [20]), a second vaccine dose raised `TumorReactive` by +0.51 and separated Day-7 recall from convalescence at AUROC 0.74 (`Oliveira` 0.89, `Meng_TR30` 0.88, `TRTpred` 0.84). Recent vaccination or infection can therefore cause circulating pathogen clones to mimic intratumoral exhaustion.

Conversely, in Fischer’s paired 16-hour SARS-CoV-2 Spike restimulation assay (`GSE171037` [21]), responding T cells have not yet divided. A Fisher count test detected 0 of 73 persistent clones at FDR < 0.05, and `Proliferation` (`MKI67`, AUROC 0.51) stayed flat. Paired expression scoring instead captured 11 of 73 clones rising by >0.5 on effector cytokines (`Cytolytic` mean shift +0.65, 89% increasing; `Differentiated` +0.48). Across wells, rapid activation panels (`VanDerLeun_TRT` 0.69, `AIMBroad` 0.67, `TumorReactive` 0.66) led ranking.

### Cross-species ortholog adaptation

Cross-species translation requires verifying marker expression rather than blindly mapping human gene symbols. In syngeneic MC38 murine tumors (`GSE168944` [23]), only 0.11% of CD8⁺ TILs expressed `Cxcl13`. Replacing `CXCL13` with murine `Ccl3` and `Ccl4` lifted tumor-versus-lymphoid ranking to AUROC 0.99, compared with 0.78 for clone size.

## Practical repertoire confounders: Tregs, CD4⁺ dropout, and droplet doublets

*Results*

Beyond biological context shifts, recurrent cellular and technical confounders degrade real-world TCR shortlists unless handled explicitly.

### Intratumoral FOXP3⁺ Treg confounding

Intratumoral FOXP3⁺ Tregs constitutively express `TNFRSF9`, `TNFRSF4`, `TIGIT`, and `CTLA4`, causing them to dominate activation-based panels in CD4⁺ TILs (Figure 2). In Veatch melanoma CD4⁺ TILs (`GSE198265` [14]), enabling `--exclude-treg` cut shortlist Treg contamination to 0% (0/87; vs. 23% for `Scanpy` [1], 37% for `pyucell` [2], and 52% for clone size; Supplementary Figure S2) while keeping all 9/9 neoantigen-labeled CD4⁺ clones. In Oh bladder CD4⁺ TILs [17], pairing `FOXP3` with `RTKN2`/`IL2RA`/`IKZF2` co-marker rescue (`--treg-comarker-rescue`, enabled by default) cut shortlist Treg contamination in half—down to 11.3% (6/53, below `pyucell` at 15.1% and clone size at 30.2%)—while preserving all 39/39 qualifying effector CD4⁺ clones (86.7% effector precision).

### Coreceptor transcript dropout in sorted CD4⁺ libraries

Single-cell RNA libraries routinely suffer severe `CD4` transcript dropout even after physical FACS purification. In Oh’s FACS-sorted bladder CD4⁺ TIL cohort (`GSE149652` [17]), 88.5% of physically sorted CD4⁺ cells carried zero measured `CD4` UMIs. Honoring `pre_sorted=CD4` rescued CD3⁺ double-zero droplets and lifted cell retention nearly ninefold (708 to 6,144 cells) without overriding observed `CD8A`/`CD8B` transcripts. In Khatun’s acute LCMV `GP66` murine CD4⁺ cohort (`GSE158896` [25]), the same rule raised retention from 9,046 to 11,413 cells.

### Abundance-weighted PRISM chain exclusivity removes doublet bias

Combining sequence rarity (`−Ppost`) with transcriptional expression in a fixed 4-term composite (`legacy PRISM`) trailed dedicated TIL panels in solid tumors (mean AUROC 0.608, Figure 2) because averaging sequence rarity with gene expression diluted transcriptional signal. Decoupling chain-pairing promiscuity into a multiplicative modifier avoids that dilution only when weighted by cell abundance.

On raw 10x single-cell data, unweighted `1 / max(k_α, k_β)` flagged 26–59% of expanded clones (correlating +0.40 with clone size in Boland [18]) because sporadic one-cell droplet doublets inflate partner counts on large clones. Abundance-weighted `chain_exclusivity = min(w_αβ / w_α, w_αβ / w_β)` removes the clone-size confound (r = −0.03), cuts single-cell TIL and TRM AUROC drops two- to fivefold, and reduces identically to `1 / max(k_α, k_β)` when co-occurring pairs are equal-sized (Supplementary Methods).

## Head-to-head benchmarking against external tools

*Results*

We benchmarked all six pipeline stages in one unified Python 3.11 environment against nine open-source tools (Supplementary Table S3; Supplementary Figures S1–S8): `Scanpy 1.11.5` [1], `pyucell 0.8.0` [2], `scirpy 0.22.5` [3], `tcrdist3 0.3` [4], `muon 0.1.9` [5, 6], `OLGA 1.3.0` [7], `soNNia 0.4.0` [8], `stitchr`/`thimble 1.3.1` [9], and `DNAChisel 3.2.16` [10].

### Shortlist budgeting versus single-panel ranking

Single-panel tools (`Scanpy` [1] and `pyucell` [2] ranking one `NeoTCR` panel [27, 33]) focus solely on that panel’s top clones, whereas TCRsift balances slots across donors, strata, and tissue-matched tiered panels (Table 3; Supplementary Figure S1). Restricting Tier-2 backfill in tumor presets to activation panels (`AIM`, `AcuteActivation`, `Proliferation`) while placing `TRTpred` in Tier 1 prevented resting-memory dilution across all three CD8⁺ cohorts at matched qualifying slot budgets ($K$). In Meng PDAC [11] ($K = 150$ qualifying clones at a 200-slot budget), TCRsift recovered the highest number of validated positives (52 / 6, 89.7% tested precision vs. 50 / 1 for `Scanpy` and 47 / 1 for `pyucell`), while 50- and 100-slot budgets yielded 26 / 2 and 43 / 3. In Chiffelle melanoma [12] ($K = 196$), TCRsift beat both single-panel baselines on both recall and precision (27 / 13, 67.5% vs. 11 / 7, 61.1% for `Scanpy` and 14 / 9, 60.9% for `pyucell`). In Pulliam MCC blood [16] ($K = 9$), pairing `NeoTCR_PBL`, `TRTpred`, and `MANAscore` in Tier 1 achieved 4 / 0 (100% precision, zero viral false positives) ahead of `pyucell` (3 / 0) and closely tracking `Scanpy` (6 / 0).

**Table 3.** Head-to-head shortlist recovery comparing TCRsift’s context presets against single-panel `NeoTCR` ranking in `Scanpy` and `pyucell` at matched shortlist size $K$.

| Study and shortlist budget | TCRsift (context preset) | Scanpy (`NeoTCR`) | pyucell (`NeoTCR`) |
| --- | --- | --- | --- |
| Meng pancreas [11], $K = 150$ | 52 / 6 (89.7%) | 50 / 1 (98.0%) | 47 / 1 (97.9%) |
| Chiffelle melanoma [12], $K = 196$ | 27 / 13 (67.5%) | 11 / 7 (61.1%) | 14 / 9 (60.9%) |
| Pulliam MCC blood [16], $K = 9$ | 4 / 0 (100%) | 6 / 0 (100%) | 3 / 0 (100%) |

*Entries report labeled positives / labeled negatives (tested shortlist precision). Untested clones filling remaining slots lie outside both counts.*

### Database holdout, exact matching, and native TCRdist

Benchmarking database annotation requires holding out each query study’s own records from VDJdb [34]. In Kasmani [24], because `PMID:35667687` contributes 780 murine rows to VDJdb, querying unmodified VDJdb gave 91.4% β-only recall that fell to 0% once the study’s own entries were removed.

Under strict study holdout, exact paired matching agreed identically with `scirpy` [3] (35/38 cognate matches among 4,212 Minervina clones [20]; 56/56 on 246 10x Donor 1 clones [19]; Supplementary Figure S3). At paired TCRdist radius r ≤ 48, TCRsift’s zero-dependency `tcrsift.tcrdist` recovered 567 cognate Minervina clones (93.3% precision) in 14.4 s, versus 557 clones (93.5%) in 182.7 s for `tcrdist3` [4]—12.7× faster without C++ or `parasail` dependencies.

### Clonal multimer calling and sequence publicness

Requiring within-clone concordance (≥ 2 specific cells, ≥ 50% agreement) cut false calls to sticky CMV `KLGGALQAK` dextramers [19] from 837 (10x per-cell threshold) and 369 (`muon` DSB [5, 6]) down to 31, with 0 HIV Gag false positives (vs. 16 for `muon` DSB; Supplementary Figures S4 and S5). Among called clones with independent paired VDJdb hits, TCRsift reached 109/109 (100%) cognate agreement versus 101/103 (98.1%) for `muon` DSB.

For cross-donor β-chain sharing, TCRsift’s bundled k-mer `Ppost` achieved AUROC 0.739 in human (n = 1,500; 0.04 s) versus 0.744 for `OLGA` [7] (16.6 s) and 0.740 for `soNNia` [8] (53.8 s; Supplementary Figure S6). In mouse (n = 1,781), it scored 0.613 (0.04 s) versus 0.617 (11.5 s) and 0.583 (39.9 s)—roughly 400–1,300× faster at parity accuracy.

### Construct assembly and focal codon optimization

Across 46 intact human clones (Minervina [20]), 160 5′-truncated human clones (Fischer [21]), and 101 murine clones (Bhatt MC38 [23] + Khatun [25]), `tcrsift assemble` returned complete in-frame constructs for 46/46, 160/160 (preserving donor V(D)J polymorphisms in 92/160), and 101/101 clones, versus 46/46, 135/160 (0 polymorphisms preserved), and 78/101 for `stitchr`/`thimble` [9] (Supplementary Figure S7). Focal codon optimization cleared 46/46 restriction, homopolymer, repeat (max 13 bp vs. 19 bp), and GC hazards identically to `DNAChisel` [10] while preserving 97.8% of native donor codons (vs. 46.2%; Supplementary Figure S8).

## Practical guide: matching scoring axes to biological context

*Discussion*

Running one calibrated framework across 15 public datasets [11–25] shows that **no single TCR scoring rule works across all tissues, sorting gates, and timepoints**. Because “tumor-reactive” signatures report chronic tissue-localized or actively recalled TCR engagement rather than malignancy per se, reliable candidate selection requires matching the scoring axis and guardrails to the biological regime (Table 4).

**Table 4.** Context-to-axis decision guide for single-cell TCR prioritization across biological and experimental regimes.

| Experimental regime | Best-performing axis | Primary failure mode to guard against |
| --- | --- | --- |
| Unsorted solid-tumor TILs (CD8⁺) | Exhaustion/TRM-selective (`TRTpred`, `NeoTCR4`, `TumorReactive`, `MANAscore`) | Clone size ranks viral/bystander expansions higher (AUROC 0.34–0.49); memory-heavy panels (`Meng_TR30`, `NeoTCR8`) leak into blood memory. |
| PD-1⁺ pre-sorted or unlabeled oncovirus TILs | Clone size + TCR activation (`AIM`, `AIMBroad`, `AcuteActivation`) | Exhaustion variance is pre-compressed by gating or unlabeled reactive neighbors; circulating effector panels invert (0.34–0.39). |
| Intratumoral CD4⁺ TILs | TIL / AIM panels + `--exclude-treg` + `pre_sorted=CD4` | FOXP3⁺ Tregs dominate `AIM`/`AIMBroad` (0.82–0.84) without exclusion; up to 88.5% `CD4` transcript dropout discards true cells without presorted rescue. |
| Active cancer blood & acute vaccine recall | `NeoTCR_PBL`, `MANAscore`, `NeoTCR4`, `TRTpred` | Recent vaccination or infection phenocopies cancer blood (r = 0.71–0.80 with solid TILs); audit against held-out VDJdb/TCRdist pathogen matches. |
| Steady-state resting healthy blood | `Differentiated` / `AntigenExperienced` + multimer or `tcrsift.tcrdist` | Gene expression resolves differentiation state (0.84–0.94), not epitope identity across shared viral memory pools. |
| Short-term (16 h) paired restimulation | Paired effector / `AIM` score delta (`Cytolytic`, `AIMBroad`, `VanDerLeun_TRT`) | Clones have not yet divided; count-based Fisher tests miss responding clones (0/73) and `MKI67` stays at chance (0.51). |
| Hematologic bone marrow (MM / AML) | Latent-effector classifiers (e.g., Kehl et al. `TFiT` [38]) | Bone marrow tumor-reactive T cells do not adopt canonical `CXCL13`/`ENTPD1`/PD-1 solid-tumor exhaustion. |

### Bone marrow “latent effectors” confirm tissue-specific programs

External evidence from hematologic malignancies reinforces this tissue-specific model. In multiple myeloma and acute myeloid leukemia bone marrow, Kehl et al. (2026) [38] integrated single-cell TCR profiling, HLA immunopeptidomics, and functional screening. Unlike solid-tumor TILs, bone marrow tumor-reactive T cells did not adopt canonical `CXCL13`/`ENTPD1`/PD-1 exhaustion. Instead, they maintained an activatable **“latent effector”** program—captured by their **TFiT** classifier—that outperformed solid-tumor exhaustion panels in bone marrow and predicted response to immunotherapy (such as bispecific antibodies) rather than chemotherapy. Together with our solid-tumor, TRM, islet, and blood benchmarks, this confirms why TCRsift relies on modular, tissue-matched scoring panels rather than one universal exhaustion score.

### Related work and methodological comparison

TCRsift sits at the intersection of exploratory repertoire toolkits, sequence-specificity predictors, single-model tumor-reactivity classifiers, and standalone sequence-engineering utilities, with distinct design goals from each.

Single-cell repertoire frameworks such as `scirpy` [3], `scRepertoire` [39], `Dandelion` [40], and `STARTRAC` [41] focus on exploratory characterization—quantifying clonal expansion, sharing, diversity, cross-compartment migration, or V(D)J-informed developmental trajectories. TCRsift complements these tools by solving the downstream statistical decision problem under a finite cloning budget: deciding which specific clonotypes clear size-matched empirical nulls across clone-mean and minority-subset routes, rescuing FACS-sorted CD4⁺ cells lost to transcript dropout, excluding intratumoral Tregs, deflating doublet-induced chain promiscuity, and allocating synthesis slots fairly across donors and panels.

Sequence-driven and joint-embedding methods—including `GLIPH2` [44], `tcrdist3` [4], `CoNGA` [42], `TESSA` [43], and deep TCR–epitope predictors such as `MixTCRpred` [45]—extract specificity structure from receptor sequence similarity or supervised peptide–MHC training pairs. Those methods are particularly powerful for public viral repertoires, invariant populations (such as MAIT cells), or curated HLA–epitope pairs, whereas private tumor neoantigens rarely recur across donors or appear in reference databases. TCRsift therefore prioritizes candidates antigen-agnostically from within-stratum expression or paired restimulation shifts, while integrating zero-dependency native TCRdist, study-held-out `VDJdb` / `IEDB` / `CEDAR` lookup [34–36], and fast k-mer `Ppost` scoring (at `OLGA` [7] and `soNNia` [8] accuracy) as bystander and publicness audits.

Published tumor-reactivity signatures (`NeoTCR8`/`NeoTCR4` [27], `NeoTCR_PBL` [33], `MANAscore` [28], `Oliveira` [31], `Hanada` [32], `Meng_TR30` [11]) and machine-learning classifiers (`TRTpred` [26], `PredicTCR` [46], and bone-marrow `TFiT` [38]) focus primarily on learning optimal per-cell or per-clone scoring weights from validated cohorts. Our cross-cohort evaluation shows that scoring weights alone do not generalize unchanged across resting blood, recent vaccination, PD-1⁺ pre-sorting, post-ACT inflammation, non-malignant TRM, or bone marrow. Rather than competing with individual classifiers, TCRsift provides a modular, transparent framework in which context-matched panels—or external ML probabilities from models such as `TRTpred`, `PredicTCR`, or `TFiT`—feed directly into size-calibrated qualification, Treg/chain-exclusivity guardrails, and round-robin budgeting.

Finally, for multimodal multimer calling and wet-lab construct engineering, droplet-level denoisers such as `muon` / DSB [5, 6] and `ICON` [47] normalize single-cell dextramer backgrounds, whereas TCRsift layers within-clone concordance (≥ 2 positive cells, ≥ 50% agreement) to eliminate sticky-dextramer false positives while preserving 100% held-out cognate precision. Downstream, unlike `stitchr`/`thimble` [9] (which reconstructs coding sequences from IMGT `*01` germline alleles) and global sequence optimizers such as `DNAChisel` [10], TCRsift assembles full-length β–T2A–α constructs directly from native V(D)J contigs—preserving donor polymorphisms and native leaders while falling back to IMGT only for 5′-truncated ends—and applies focal codon edits that clear synthesis hazards while retaining 97.8% of native donor codons.

### Denominators, circularity, and validation limits

Tested non-reactive clones, heterologous viral controls, and unlabeled backgrounds are distinct denominators that cannot be pooled naively (Figure 1). Circularity must be audited explicitly—both in gene selection (`MANAscore` [28] derived on Caushi [13]) and in database lookups (Kasmani’s 91.4% → 0% VDJdb drop on holdout [24, 34]). Computational prioritization narrows a screening funnel; epitope specificity, HLA restriction, and receptor expression always require wet-lab testing.

## Barcode joining, droplet QC, and within-stratum scoring

*Methods*

### Barcode joining and clonotype identity

TCRsift joins gene-expression and V(D)J libraries by exact cell barcode within each sample. If suffix mismatches yield zero exact hits, it falls back to barcode prefixes while discarding ambiguous matches.

Within each cell, productive alpha (`TRA`) and beta (`TRB`) contigs are ranked by UMI support to pick primary chains. Secondary chains are retained for multi-chain flagging and partial-chain attribution (`tcrsift.attribution`). Identical paired CDR3αβ amino-acid sequences within a donor define a clonotype; identical receptors in two donors stay separate. Within each `(donor, sample, lineage)` stratum, a clone’s frequency is its retained cell count divided by all retained cells in that stratum.

### Droplet quality control and lineage inference

Cells are filtered to remove ambient droplets, dying cells, and non-T cells using context-specific bounds (Table 5). Ex vivo tissue and blood use a 0–8% mitochondrial transcript window, while expansion cultures add a 2% floor to exclude stripped nuclei.

Lineage assignment compares raw `CD4` counts to summed `CD8A + CD8B` counts after adding a pseudocount of one. A ratio above 3 yields a *Confident* call, and a single detected coreceptor yields a *Likely* call. When libraries were physically FACS-sorted (`pre_sorted` metadata), TCRsift rescues CD3⁺ double-zero droplets into the sorted lineage while still honoring any observed opposing coreceptor transcript.

**Table 5.** Documented ex vivo droplet quality-control and lineage-calling defaults.

| Measurement | Documented ex vivo defaults |
| --- | --- |
| Library complexity | 250–15,000 detected genes and 500–100,000 total UMIs per cell. |
| Mitochondrial transcripts | At most 8% of counts (expansion cultures add a 2% lower bound). |
| T cell and receptor evidence | At least 3 summed `CD3D + CD3E + CD3G` UMIs, canonical paired α/β CDR3s, and ≥2 UMIs per primary chain. |
| CD4 or CD8 lineage | (+1) pseudocount coreceptor ratio > 3 for *Confident*; single coreceptor for *Likely*; optional presorted rescue. |

### Within-stratum normalization and signature scoring

Counts are normalized to 10,000 per cell (`CP10K`) and `log1p`-transformed, with automatic HGNC/MGI synonym, Ensembl ID, and duplicate-symbol resolution (`tcrsift.genes`). TCR/Ig V(D)J/C segment transcripts are stripped prior to scoring to prevent receptor-mRNA leakage. All scoring runs strictly within each `(donor, sample, lineage)` stratum so batch or donor shifts cannot distort ranks.

TCRsift implements three scoring families under one registry (`tcrsift.signature_methods`; complete gene lists and formulas in Supplementary Table S2 and Supplementary Methods). First, signed z-score panels subtract the mean per-gene z-score of downregulated genes from upregulated genes, covering TCRsift’s nine core state panels (`TumorReactive`, `AcuteActivation`, `AIM`, `AIMBroad`, `Differentiated`, `AntigenExperienced`, `Cytolytic`, `CirculatingMemory`, and `Proliferation`) plus five compact or signed published signatures (`TRTpred` [26], `VanDerLeun_TRT` [30], `Oliveira_TumorSpecific` [31], `Hanada_CD8` [32], and `Duhen_CD39_CD103` [29]). Second, the three-gene `MANAscore` proxy [28] computes `(z(CXCL13) + z(ENTPD1) − z(IL7R)) / √3`. Third, four larger positive-only published signatures (`NeoTCR8` [27], `NeoTCR4` [27], `NeoTCR_PBL` [33], and `Meng_TR30` [11]) use expression-binned control-gene subtraction (`geneset_enrichment`). Raw UMI counts remain available for marker and `FOXP3` Treg audits.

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

Every shortlisted clone retains audit columns for its selecting signature, route, sample, lineage, raw FOXP3⁺ cell fraction, neutral-PBMC k-mer publicness (`Ppost`), paired VDJdb [34] / IEDB [35] / CEDAR [36] and native `tcrsift.tcrdist` matches, and clonal multimer concordance.

![Simulated ranked lists show how a clone can appear in several queues but occupy one place on the shortlist.](assets/figures/round_robin.svg)

*Figure 11.  Priority-tiered round-robin scheduling cycles across active queues, giving each clonotype at most one synthesis slot while balancing donors and panels.*

### Culture contrasts and construct assembly

When an assay includes an experimental contrast, TCRsift uses it directly. Multi-peptide expansion cultures (`tcrsift filter`) combine nested abundance tiers or 1D logistic FDR thresholds with single-culture exclusivity. Short paired restimulation (`score_stimulation_response`) joins Benjamini–Hochberg Fisher count enrichment with within-clone activation-score deltas.

Finally, `tcrsift assemble` builds synthesis-ready full-length β–T2A–α coding sequences directly from V(D)J contigs. It preserves native signal peptides and donor V(D)J polymorphisms, reconstructs 5′-truncated contigs against cached IMGT human or mouse references [37], checks constant-region alleles, and removes synthesis hazards via focal codon optimization.

## Benchmark harmonization and statistical evaluation

*Methods*

All 15 public single-cell cohorts [11–25] were registered in one `datacache`-backed catalog (`benchmarks/cohorts.py`; Supplementary Table S1) and evaluated on a single codebase (`TCRsift v3.46.0`; `vdjdb-2026-11-06` [34]; IMGT human and mouse germline references [37]). Unless explicitly contrasting two physical compartments within the same donor/round (Kasmani islet vs. spleen [24], Boland colon vs. PBMC [18], MC38 tumor vs. lymphoid [23]), cells were normalized and scored strictly within `(donor, sample, lineage)` strata before clone-level aggregation. Clone-level discrimination was summarized by receiver operating characteristic AUROC with 1,000-replicate bootstrap 95% confidence intervals (resampling clones with replacement). For database annotation benchmarks, all entries matching each query study’s PMID or accession were removed from VDJdb prior to indexing. All nine external comparators [1–10] were executed in one isolated Python 3.11 environment (Supplementary Methods; Supplementary Table S3).

## Declarations

*Back matter*

### Data and code availability

TCRsift (`v3.46.0`) is open-source software released under the Apache-2.0 license at [https://github.com/pirl-unc/tcrsift](https://github.com/pirl-unc/tcrsift) and installable from PyPI (`pip install tcrsift`). All 15 validation datasets are publicly accessible through NCBI GEO, Zenodo, and 10x Genomics under the accessions listed in Supplementary Table S1. End-to-end benchmark scripts, comparator setup, and figure generators are included in the repository (`benchmarks/` and `scripts/figures/`).

### Ethics statement

All analyses reported in this manuscript and its Supplementary Information are secondary reanalyses of publicly available, de-identified human and murine single-cell sequencing datasets published under their original institutional review board and animal care approvals [11–25]. No new human subjects or animals were enrolled for the benchmarks reported here.

### Funding

This work was supported by the Jaime Leandro Foundation.

## References

1. Wolf, F. A., Angerer, P. & Theis, F. J. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol.* 19, 15 (2018). [10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0)
2. Andreatta, M. & Carmona, S. J. UCell: robust and scalable single-cell gene signature scoring. *Comput. Struct. Biotechnol. J.* 19, 3796–3798 (2021). [10.1016/j.csbj.2021.06.043](https://doi.org/10.1016/j.csbj.2021.06.043)
3. Sturm, G. et al. Scirpy: a Scanpy extension for analyzing single-cell T-cell receptor-sequencing data. *Bioinformatics* 36, 4817–4818 (2020). [10.1093/bioinformatics/btaa611](https://doi.org/10.1093/bioinformatics/btaa611)
4. Mayer-Blackwell, K. et al. TCR meta-clonotypes for biomarker discovery with tcrdist3 enabled identification of public, HLA-restricted clusters of SARS-CoV-2 TCRs. *eLife* 10, e68605 (2021). [10.7554/eLife.68605](https://doi.org/10.7554/eLife.68605)
5. Bredikhin, D., Kats, I. & Stegle, O. MUON: multimodal omics analysis framework. *Genome Biol.* 23, 42 (2022). [10.1186/s13059-021-02577-8](https://doi.org/10.1186/s13059-021-02577-8)
6. Mulè, M. P., Martins, A. J. & Tsang, J. S. Normalizing and denoising protein expression data from droplet-based single cell profiling. *Nat. Commun.* 13, 2099 (2022). [10.1038/s41467-022-29356-8](https://doi.org/10.1038/s41467-022-29356-8)
7. Sethna, Z., Elhanati, Y., Callan, C. G., Walczak, A. M. & Mora, T. OLGA: fast computation of generation probabilities of B- and T-cell receptor amino acid sequences and motifs. *Bioinformatics* 35, 2974–2981 (2019). [10.1093/bioinformatics/btz035](https://doi.org/10.1093/bioinformatics/btz035)
8. Isacchini, G., Walczak, A. M., Mora, T. & Nourmohammad, A. Deep generative selection models of T and B cell receptor repertoires with soNNia. *Proc. Natl. Acad. Sci. U.S.A.* 118, e2023141118 (2021). [10.1073/pnas.2023141118](https://doi.org/10.1073/pnas.2023141118)
9. Heather, J. M. et al. Stitchr: stitching coding TCR nucleotide sequences from V/J/CDR3 information. *Nucleic Acids Res.* 50, e68 (2022). [10.1093/nar/gkac190](https://doi.org/10.1093/nar/gkac190)
10. Zulkower, V. & Rosser, S. DNA Chisel, a versatile sequence optimizer. *Bioinformatics* 36, 4508–4509 (2020). [10.1093/bioinformatics/btaa558](https://doi.org/10.1093/bioinformatics/btaa558)
11. Meng, Z. et al. Transcriptome-based identification of tumor-reactive and bystander CD8⁺ T cell receptor clonotypes in human pancreatic cancer. *Sci. Transl. Med.* 15, eadh9562 (2023). `GSE254250` · [10.1126/scitranslmed.adh9562](https://doi.org/10.1126/scitranslmed.adh9562)
12. Chiffelle, J. et al. Tumor-reactive T cell clonotype dynamics underlying clinical response to TIL therapy in melanoma. *Immunity* 57, 2466–2482 (2024). `GSE222448` · [10.1016/j.immuni.2024.08.014](https://doi.org/10.1016/j.immuni.2024.08.014)
13. Caushi, J. X. et al. Transcriptional programs of neoantigen-specific TIL in anti-PD-1-treated lung cancers. *Nature* 596, 126–132 (2021). `GSE176021` · [10.1038/s41586-021-03752-4](https://doi.org/10.1038/s41586-021-03752-4)
14. Veatch, J. R. et al. Neoantigen-specific CD4⁺ T cells in human melanoma have diverse differentiation states and correlate with CD8⁺ T cell, macrophage, and B cell function. *Cancer Cell* 40, 393–409 (2022). `GSE198265` · [10.1016/j.ccell.2022.03.006](https://doi.org/10.1016/j.ccell.2022.03.006)
15. Eberhardt, C. S. et al. Functional HPV-specific PD-1⁺ stem-like CD8 T cells in head and neck cancer. *Nature* 597, 279–284 (2021). `GSE180268` · [10.1038/s41586-021-03862-z](https://doi.org/10.1038/s41586-021-03862-z)
16. Pulliam, T. et al. Circulating cancer-specific CD8 T cell frequency is associated with response to PD-1 blockade in Merkel cell carcinoma. *Cell Rep. Med.* 5, 101412 (2024). `GSE227708` · [10.1016/j.xcrm.2024.101412](https://doi.org/10.1016/j.xcrm.2024.101412)
17. Oh, D. Y. et al. Intratumoral CD4⁺ T cells mediate anti-tumor cytotoxicity in human bladder cancer. *Cell* 181, 1612–1625 (2020). `GSE149652` · [10.1016/j.cell.2020.05.017](https://doi.org/10.1016/j.cell.2020.05.017)
18. Boland, B. S. et al. Heterogeneity and clonal relationships of adaptive immune cells in ulcerative colitis revealed by single-cell analyses. *Sci. Immunol.* 5, eabb4432 (2020). `GSE125527` · [10.1126/sciimmunol.abb4432](https://doi.org/10.1126/sciimmunol.abb4432)
19. 10x Genomics. CD8⁺ T cells of Healthy Donors 1 and 2 with 50 dCODE MHC-I dextramers (2019). [10x Genomics Datasets](https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-1-1-standard-3-0-2)
20. Minervina, A. A. et al. SARS-CoV-2 antigen exposure history shapes phenotypes and specificity of memory CD8⁺ T cells. *Nat. Immunol.* 23, 781–790 (2022). `Zenodo:6232103` · [10.1038/s41590-022-01184-4](https://doi.org/10.1038/s41590-022-01184-4)
21. Fischer, D. S. et al. Single-cell RNA sequencing reveals ex vivo signatures of SARS-CoV-2-reactive T cells through “reverse phenotyping”. *Nat. Commun.* 12, 4515 (2021). `GSE171037` · [10.1038/s41467-021-25548-w](https://doi.org/10.1038/s41467-021-25548-w)
22. Ramaswamy, A. et al. Immune dysregulation and autoreactivity correlate with disease severity in SARS-CoV-2-associated multisystem inflammatory syndrome in children. *Immunity* 54, 1083–1095 (2021). `GSE166489` · [10.1016/j.immuni.2021.04.003](https://doi.org/10.1016/j.immuni.2021.04.003)
23. Bhatt, D. et al. STARTRAC analyses of scRNAseq data from tumor models reveal T cell dynamics and therapeutic targets. *J. Exp. Med.* 218, e20201329 (2021). `GSE168944` · [10.1084/jem.20201329](https://doi.org/10.1084/jem.20201329)
24. Kasmani, M. Y. et al. Autoreactive CD8 T cells in NOD mice exhibit phenotypic heterogeneity but restricted TCR diversity. *Life Sci. Alliance* 5, e202201503 (2022). `GSE200608` · [10.26508/lsa.202201503](https://doi.org/10.26508/lsa.202201503)
25. Khatun, A. et al. Single-cell lineage mapping of a diverse virus-specific naive CD4 T cell repertoire. *J. Exp. Med.* 218, e20200650 (2021). `GSE158896` · [10.1084/jem.20200650](https://doi.org/10.1084/jem.20200650)
26. Pétremand, R. et al. Identification of clinically relevant T cell receptors for personalized T cell therapy using combinatorial algorithms. *Nat. Biotechnol.* 43, 557–565 (2025). [10.1038/s41587-024-02232-0](https://doi.org/10.1038/s41587-024-02232-0)
27. Lowery, F. J. et al. Molecular signatures of antitumor neoantigen-reactive T cells from metastatic human cancers. *Science* 375, 877–884 (2022). [10.1126/science.abl5447](https://doi.org/10.1126/science.abl5447)
28. Zeng, Z. et al. A minimal gene set characterizes TIL specific for diverse tumor antigens across different cancer types. *Nat. Commun.* 16, 1280 (2025). [10.1038/s41467-024-55059-3](https://doi.org/10.1038/s41467-024-55059-3)
29. Duhen, T. et al. Co-expression of CD39 and CD103 identifies tumor-reactive CD8 T cells in human solid tumors. *Nat. Commun.* 9, 2724 (2018). [10.1038/s41467-018-05072-0](https://doi.org/10.1038/s41467-018-05072-0)
30. van der Leun, A. M., Thommen, D. S. & Schumacher, T. N. CD8⁺ T cell states in human cancer: insights from single-cell analysis. *Nat. Rev. Cancer* 20, 218–232 (2020). [10.1038/s41568-019-0235-4](https://doi.org/10.1038/s41568-019-0235-4)
31. Oliveira, G. et al. Phenotype, specificity and avidity of antitumour CD8⁺ T cells in melanoma. *Nature* 596, 119–125 (2021). [10.1038/s41586-021-03704-y](https://doi.org/10.1038/s41586-021-03704-y)
32. Hanada, K. I. et al. A phenotypic signature that identifies neoantigen-reactive T cells in fresh human lung cancers. *Cancer Cell* 40, 479–493 (2022). [10.1016/j.ccell.2022.03.012](https://doi.org/10.1016/j.ccell.2022.03.012)
33. Yossef, R. et al. Phenotypic signatures of circulating neoantigen-reactive CD8⁺ T cells in patients with metastatic cancers. *Cancer Cell* 41, 2154–2165 (2023). [10.1016/j.ccell.2023.11.005](https://doi.org/10.1016/j.ccell.2023.11.005)
34. Bagaev, D. V. et al. VDJdb in 2019: database extension, new analysis infrastructure and a T-cell receptor motif compendium. *Nucleic Acids Res.* 48, D1057–D1062 (2020). [10.1093/nar/gkz874](https://doi.org/10.1093/nar/gkz874)
35. Vita, R. et al. The Immune Epitope Database (IEDB): 2018 update. *Nucleic Acids Res.* 47, D339–D343 (2019). [10.1093/nar/gky1006](https://doi.org/10.1093/nar/gky1006)
36. Koşaloğlu-Yalçın, Z. et al. The Cancer Epitope Database and Analysis Resource (CEDAR). *Nucleic Acids Res.* 51, D845–D852 (2023). [10.1093/nar/gkac902](https://doi.org/10.1093/nar/gkac902)
37. Lefranc, M.-P. et al. IMGT®, the international ImMunoGeneTics information system® 25 years on. *Nucleic Acids Res.* 43, D413–D422 (2015). [10.1093/nar/gku1056](https://doi.org/10.1093/nar/gku1056)
38. Kehl, N. et al. Latent effector T cells mediate immunotherapy responses in the bone marrow microenvironment. *Cancer Cell* (2026). `PMID:42575099` · [10.1016/j.ccell.2026.07.011](https://doi.org/10.1016/j.ccell.2026.07.011)
39. Borcherding, N., Bormann, N. L. & Kraus, G. scRepertoire: an R-based toolkit for single-cell immune receptor analysis. *F1000Research* 9, 47 (2020). [10.12688/f1000research.22139.2](https://doi.org/10.12688/f1000research.22139.2)
40. Suo, C. et al. Dandelion uses the single-cell adaptive immune receptor repertoire to explore lymphocyte developmental origins. *Nat. Biotechnol.* 42, 40–51 (2024). [10.1038/s41587-023-01734-7](https://doi.org/10.1038/s41587-023-01734-7)
41. Zhang, L. et al. Lineage tracking reveals dynamic relationships of T cells in colorectal cancer. *Nature* 564, 268–272 (2018). [10.1038/s41586-018-0694-x](https://doi.org/10.1038/s41586-018-0694-x)
42. Schattgen, S. A. et al. Integrating T cell receptor sequences and transcriptional profiles by clonotype neighbor graph analysis (CoNGA). *Nat. Biotechnol.* 40, 54–63 (2022). [10.1038/s41587-021-00989-2](https://doi.org/10.1038/s41587-021-00989-2)
43. Zhang, Z., Xiong, D., Wang, X., Liu, H. & Wang, T. Mapping the functional landscape of T cell receptor repertoires by single-T cell transcriptomics. *Nat. Methods* 18, 92–99 (2021). [10.1038/s41592-020-01020-3](https://doi.org/10.1038/s41592-020-01020-3)
44. Huang, H., Wang, C., Rubelt, F., Scriba, T. J. & Davis, M. M. Analyzing the *Mycobacterium tuberculosis* immune response by T-cell receptor clustering with GLIPH2 and genome-wide antigen screening. *Nat. Biotechnol.* 38, 1194–1202 (2020). [10.1038/s41587-020-0505-4](https://doi.org/10.1038/s41587-020-0505-4)
45. Croce, G. et al. Deep learning predictions of TCR–epitope interactions reveal epitope-specific chains in dual alpha T cells. *Nat. Commun.* 15, 3211 (2024). [10.1038/s41467-024-47543-y](https://doi.org/10.1038/s41467-024-47543-y)
46. Tan, C. L. et al. Prediction of tumor-reactive T cell receptors from scRNA-seq data for personalized T cell therapy. *Nat. Biotechnol.* 43, 134–142 (2025). [10.1038/s41587-024-02161-y](https://doi.org/10.1038/s41587-024-02161-y)
47. Zhang, W. et al. A framework for highly multiplexed dextramer mapping and prediction of T cell receptor sequences to antigen specificity. *Sci. Adv.* 7, eabf5835 (2021). [10.1126/sciadv.abf5835](https://doi.org/10.1126/sciadv.abf5835)

<!-- PART: SUPPLEMENT -->

## Supplementary Methods

*Supplementary Information*

### Harmonized benchmark software and reference snapshot

Every public benchmark suite, AUROC heatmap, and head-to-head comparison in the main manuscript was generated on one unified codebase (`TCRsift v3.46.0`) using:

- **VDJdb** (`vdjdb-2026-11-06` [34]): 280,894 total TRB rows (200,180 paired αβ entries) and 14,008 *Mus musculus* TRB rows (9,647 paired αβ entries).
- **IMGT germline references** [37]: human (`TRAV`, `TRBV`, `TRAJ`, `TRBJ`) and mouse (`Mus_musculus` V, J, and `L-PART1+L-PART2` leaders).
- **IEDB** [35] and **CEDAR** [36] public receptor tables cached via `tcrsift data download`.
- **Harmonized `datacache` store** (`benchmarks/cohorts.py`): registers all 15 public cohorts and writes `cohorts.csv`, `cohorts_manifest.json`, `signature_aurocs.csv`, `labelled_clones.csv.gz`, and SQLite `tcrsift_benchmarks.db`. Full execution runs via `python benchmarks/run_all.py --bench-env /tmp/tcrsift-bench-env --figures`.

### Mathematical definitions of scoring families and chain exclusivity

Within each `(donor, sample, lineage)` stratum, raw UMI counts are scaled to `CP10K` and `log1p`-transformed. Let `z_g(c)` denote the within-stratum z-score of gene `g` in cell `c` (genes with zero variance are omitted, and TCR/Ig V(D)J/C segment transcripts are stripped prior to scoring):

- **Signed z-score (`zscore`)**: `S(c) = mean_{g ∈ G_up} z_g(c) − mean_{g ∈ G_down} z_g(c)` (omitting the second term when `G_down` is empty).
- **Weighted z-score (`weighted_z`, `MANAscore` proxy [28])**: `S(c) = (z_CXCL13(c) + z_ENTPD1(c) − z_IL7R(c)) / √3`.
- **Control-subtracted module enrichment (`geneset_enrichment`)**: `Scanpy`-style expression-binned control subtraction (`sc.tl.score_genes`) across 25 expression bins with 50 control genes per bin for `NeoTCR8`, `NeoTCR4`, `NeoTCR_PBL`, and `Meng_TR30`.
- **Abundance-weighted chain exclusivity**: For paired clonotype `(α, β)` with cell count `w_αβ` inside a donor, let `w_α = Σ_{β'} w_{α,β'}` and `w_β = Σ_{α'} w_{α',β}` be total donor cell counts carrying CDR3α or CDR3β across all partner chains before gating. Then `chain_exclusivity = min(w_αβ / w_α, w_αβ / w_β) ∈ (0, 1]`. When a clone is paired exclusively (`w_αβ = w_α = w_β`), `chain_exclusivity = 1.0`. When `k` equal-sized clones share a promiscuous chain, `chain_exclusivity = 1 / k`, matching unweighted `1 / max(k_α, k_β)` while remaining immune to 1-cell droplet doublets on expanded clones.

### Database holdout and head-to-head comparator protocol

To prevent circular self-retrieval during VDJdb benchmarking, all records linked to the query study’s PMID or accession (`PMID:35667687` for Kasmani [24], `PMID:35383307` for Minervina [20], and 10x Genomics Healthy Donor entries [19]) are stripped from VDJdb prior to building the query index. All nine external tools were installed in a single isolated Python 3.11 environment (`benchmarks/setup_bench_env.sh`; Supplementary Table S3) and invoked on identical preprocessed inputs via `benchmarks/head_to_head/run.py --stage all`.

## Supplementary Tables

*Supplementary Information*

**Table S1.** Complete catalog of the 15 harmonized public single-cell validation cohorts evaluated in this study.

| Cohort | Accession / PMID | Species & lineage | Regime & labeling assay | Positive vs. negative comparator |
| --- | --- | --- | --- | --- |
| Meng PDAC [11] | `GSE254250` / 37967201 | Human CD8⁺ TIL | Solid TIL (Functional TCR) | Autologous TR (n=94) vs. tested NTR (n=55) |
| Chiffelle Melanoma [12] | `GSE222448` / 39321802 | Human CD8⁺ TIL | Solid TIL & T0/T30 ACT (Functional TCR) | Autologous TR (n=72) vs. tested NTR (n=94) |
| Caushi NSCLC [13] | `GSE176021` / 34290408 | Human CD8⁺ TIL | Solid TIL (Functional TCR; MANAscore origin) | MANAFEST neoantigen (n=18) vs. viral (n=13) |
| Veatch Melanoma [14] | `GSE198265` / 35413271 | Human CD4⁺ TIL | Solid TIL (Functional TCR; 397-gene panel) | Cloned neoantigen CD4⁺ vs. self/untested & Tregs |
| Eberhardt HNSCC [15] | `GSE180268` / 34471285 | Human PD-1⁺ CD8⁺ TIL | Oncovirus TIL (pMHC multimer) | HPV16 E2 Tet⁺ (n=56) vs. unlabeled PD-1⁺ (n=710) |
| Pulliam MCC [16] | `GSE227708` / 38340723 | Human CD8⁺ TIL & blood | Oncovirus TIL & active blood (pMHC multimer) | MCPyV multimer⁺ vs. unlabeled TIL or viral blood |
| Oh Bladder [17] | `GSE149652` / 32497499 | Human sorted CD4⁺ TIL | CD4 Treg control (State / tissue; 88.5% CD4 dropout) | Author Treg vs. cytotoxic/CXCL13 effector CD4⁺ |
| Boland Colon [18] | `GSE125527` / 32948673 | Human CD8⁺ TRM & PBMC | Non-tumor TRM & UC (State / tissue) | Colon TRM vs. matched blood; UC vs. healthy TRM |
| 10x Healthy Blood [19] | `10x-Donors-1-2` | Human resting CD8⁺ PBMC | Resting blood (pMHC multimer; VDJdb holdout) | Flu/EBV/CMV memory vs. naive MART-1 dextramer⁺ |
| Minervina COVID [20] | `Zenodo:6232103` / 35383307 | Human CD8⁺ PBMC | Acute vaccine recall (pMHC multimer; VDJdb holdout) | Post-dose-2 Day-7 vs. convalescent dextramer⁺ |
| Fischer COVID [21] | `GSE171037` / 34301934 | Human CD4⁺/CD8⁺ PBMC | 16 h paired restimulation (Ex vivo restim.) | 16 h Spike-stimulated vs. paired unstimulated well |
| Ramaswamy MIS-C [22] | `GSE166489` / 33891889 | Human pediatric PBMC | Acute systemic blood (State / tissue) | Expanded TRBV11-2⁺ MIS-C vs. non-TRBV11-2⁺ clones |
| Bhatt MC38 [23] | `GSE168944` / 34037681 | Mouse CD8⁺ multi-organ | Murine solid TIL (State / tissue) | Tumor-exclusive (≥5 cells) vs. lymphoid-shared |
| Kasmani NOD [24] | `GSE200608` / 35667687 | Mouse CD8⁺ islet/spleen | Autoimmune non-tumor (pMHC multimer; VDJdb holdout) | Islet IGRP Tet⁺ vs. spleen IGRP Tet⁺ & islet Tet⁻ |
| Khatun LCMV [25] | `GSE158896` / 33201171 | Mouse CD4⁺ spleen | Acute viral CD4⁺ (pMHC multimer) | GP66:I-Ab Tet⁺ Th1/Tfh state & germline assembly |

**Table S2.** Complete specification of all 19 transcriptional scoring panels in `tcrsift.signature_methods` (20 rows listing human and mouse `TumorReactive` separately). Figure 2 evaluates 18 transcriptional panels (omitting `Proliferation`, tested separately in 16 h restimulation) together with legacy PRISM, `−Ppost`, and clone size (21 rules total).

| Signature | Scoring method | Gene count (up / down) | Representative or full gene set & source |
| --- | --- | --- | --- |
| `TumorReactive` (human) | `zscore` | 9 / 0 | `CXCL13`, `ENTPD1`, `PDCD1`, `LAG3`, `HAVCR2`, `TIGIT`, `TOX`, `CTLA4`, `ITGAE` (core) |
| `TumorReactive` (mouse) | `zscore` | 10 / 0 | `Entpd1`, `Pdcd1`, `Lag3`, `Havcr2`, `Tigit`, `Tox`, `Ctla4`, `Itgae`, `Ccl3`, `Ccl4` (core) |
| `AcuteActivation` | `zscore` | 2 / 0 | `TNFRSF9`, `MKI67` (core) |
| `AIM` | `zscore` | 2 / 0 | `TNFRSF9`, `TNFRSF4` (core) |
| `AIMBroad` | `zscore` | 5 / 0 | `TNFRSF9`, `TNFRSF4`, `CD69`, `IL2RA`, `CD40LG` (core) |
| `Differentiated` | `zscore` | 5 / 4 | Up: `IFNG`, `GZMB`, `PRF1`, `GNLY`, `NKG7`; Down: `TCF7`, `LEF1`, `CCR7`, `SELL` (core) |
| `AntigenExperienced` | `zscore` | 5 / 0 | `IFNG`, `GZMB`, `PRF1`, `GNLY`, `NKG7` (core) |
| `Cytolytic` | `zscore` | 2 / 0 | `PRF1`, `GZMB` (core) |
| `CirculatingMemory` | `zscore` | 2 / 1 | Up: `GZMK`, `IL7R`; Down: `CCR7` (core) |
| `Proliferation` | `zscore` | 1 / 0 | `MKI67` (core) |
| `TRTpred` | `zscore` | 90 / 89 | Up incl. `CXCL13`, `KIR2DL4`, `TIGIT`, `ZBED2`; Down incl. `SORL1`, `AOAH`, `IL7R` [26] |
| `NeoTCR8` | `geneset_enrichment` | 243 / 0 | Control-subtracted CD8⁺ neoantigen TIL module (`GZMB`, `ENTPD1`, `LAYN`, `CXCR6`, …) [27] |
| `NeoTCR4` | `geneset_enrichment` | 40 / 0 | Control-subtracted CD4⁺ neoantigen TIL module (`CXCL13`, `HMOX1`, `PDCD1`, `TOX`, …) [27] |
| `NeoTCR_PBL` | `geneset_enrichment` | 151 / 0 | Control-subtracted circulating neoantigen CD8⁺ module (`PASK`, `S100A4`, `LIME1`, …) [33] |
| `MANAscore` | `weighted_z` | 2 / 1 | `(z(CXCL13) + z(ENTPD1) − z(IL7R)) / √3` [28] |
| `Duhen_CD39_CD103` | `zscore` | 2 / 0 | `ENTPD1`, `ITGAE` [29] |
| `VanDerLeun_TRT` | `zscore` | 9 / 0 | `CXCL13`, `TNFRSF9`, `LAG3`, `PDCD1`, `HAVCR2`, `ITGAE`, `ENTPD1`, `TNFRSF4`, `MKI67` [30] |
| `Oliveira_TumorSpecific` | `zscore` | 72 / 26 | Up incl. `KRT86`, `RDH10`, `CXCL13`, `ACP5`; Down incl. `RARA`, `AOAH`, `SATB1` [31] |
| `Hanada_CD8` | `zscore` | 27 / 5 | Up incl. `CXCL13`, `ENTPD1`, `BATF`, `PHLDA1`; Down: `IL7R`, `TPT1`, `RPS12/16`, `S100A10` [32] |
| `Meng_TR30` | `geneset_enrichment` | 30 / 0 | Control-subtracted 30-gene PDAC TIL module (`TNFRSF9`, `VCAM1`, `TIGIT`, `HAVCR2`, …) [11] |

**Table S3.** Unified Python 3.11 head-to-head comparator environment (`benchmarks/setup_bench_env.sh`).

| Tool | Version | Pipeline stage evaluated |
| --- | --- | --- |
| `Scanpy` [1] | `1.11.5` | `sc.tl.score_genes` & single-panel top-K shortlist ranking |
| `pyucell` [2] | `0.8.0` | Mann–Whitney UCell gene-set scoring & top-K shortlist ranking |
| `scirpy` [3] | `0.22.5` | Study-held-out VDJdb exact and Levenshtein-1 receptor matching |
| `tcrdist3` [4] | `0.3` (`parasail-python 1.3.4`) | Paired αβ and TRB-only TCRdist similarity matching (`r ≤ 48`) |
| `muon` [5, 6] | `0.1.9` | DSB protein/dextramer denoising for pMHC multimer calling |
| `OLGA` [7] | `1.3.0` | Exact V(D)J recombination generation probability (`Pgen`) |
| `soNNia` [8] | `0.4.0` (`torch 2.15.0`) | Post-thymic selection probability (`Ppost`) |
| `stitchr` / `thimble` [9] | `1.3.1` (`HUMAN` + `MOUSE` IMGT) | Full-length TCR coding-sequence stitching |
| `DNAChisel` [10] | `3.2.16` | Codon optimization & DNA synthesis-hazard clearance |

## Supplementary Figures

*Supplementary Information*

![Head-to-head clone-level AUROC across solid-tumor and blood cohorts comparing TCRsift against Scanpy and pyucell.](assets/figures/h2h_prioritize_auroc.svg)

*Figure S1.  Head-to-head clone-level AUROC comparing TCRsift against Scanpy (`sc.tl.score_genes`) and pyucell across solid-tumor and blood benchmark cohorts.*

![Intratumoral CD4+ Treg contamination and neoantigen recovery in Veatch melanoma comparing TCRsift with Treg exclusion against Scanpy and pyucell.](assets/figures/h2h_prioritize_cd4_treg.svg)

*Figure S2.  Intratumoral Treg contamination across matched-$K$ CD4⁺ TIL shortlists in Veatch melanoma ($K = 87$, left) and Oh bladder cancer ($K = 53$, right). Enabling `--exclude-treg` with default `IL2RA`/`RTKN2`/`IKZF2` co-marker rescue lowers Treg picks to 0% in Veatch melanoma (vs. 23% Scanpy, 37% pyucell, and 52% clone size) while preserving 9/9 validated neoantigen-reactive clones, and reduces `FOXP3`-dropout Treg contamination in Oh bladder to 11.3% (6/53) while retaining 39/39 qualifying effector clones.*

![Head-to-head study-held-out VDJdb exact matching and paired TCRdist speed and precision comparing TCRsift against scirpy and tcrdist3.](assets/figures/h2h_db_matching_scirpy.svg)

*Figure S3.  Study-held-out VDJdb exact matching (parity with `scirpy`) and paired TCRdist (`r ≤ 48`) recall, precision, and wall-clock runtime (`12.7×` speedup vs. `tcrdist3`).*

![Clonal multimer calling counts across sticky CMV and negative-control dextramers comparing TCRsift against 10x thresholds and muon DSB.](assets/figures/h2h_multimer_counts.svg)

*Figure S4.  False-positive calls on sticky CMV `KLGGALQAK` and negative-control HIV Gag dextramers versus canonical Flu/EBV/CMV clones in 10x Healthy Donors across five callers: 10x per-cell cutoff, CLR z ≥ 3, `muon` DSB, 2-component GMM, and TCRsift clonal concordance.*

![Independent paired VDJdb cognate precision of multimer-called clones comparing TCRsift clonal concordance against muon DSB.](assets/figures/h2h_multimer_precision.svg)

*Figure S5.  Cognate precision against study-held-out paired VDJdb for multimer-called clones (109/109 = 100% for TCRsift clonal concordance vs. 101/103 = 98.1% for `muon` DSB).*

![Cross-donor publicness AUROC and runtime comparing TCRsift bundled k-mer Ppost against OLGA and soNNia in human and mouse.](assets/figures/h2h_pgen_olga.svg)

*Figure S6.  Cross-donor β-chain sharing AUROC and wall-clock runtime comparing TCRsift’s bundled k-mer `Ppost` against `OLGA` and `soNNia` across human (n = 1,500) and mouse (n = 1,781) test sets.*

![Full-length construct assembly completion and donor V(D)J polymorphism preservation comparing TCRsift against stitchr/thimble.](assets/figures/h2h_assembly_stitchr.svg)

*Figure S7.  Full-length in-frame TCR construct completion and donor V(D)J polymorphism preservation across intact human (Minervina), 5′-truncated human (Fischer), and murine (MC38 + Khatun) clones vs. `stitchr`/`thimble`.*

![Synthesis hazard clearance and native donor codon retention comparing TCRsift focal codon optimization against DNAChisel.](assets/figures/h2h_codon_opt_dnachisel.svg)

*Figure S8.  DNA synthesis-hazard clearance (restriction sites, homopolymers, repeats, GC bounds) and native donor codon retention (97.8% vs. 46.2%) comparing TCRsift focal optimization against `DNAChisel`.*

![Gene counts (+/−) and exact marker composition across all 18 transcriptional panels.](assets/figures/signature_gene_counts.svg)

*Figure S9.  Up-regulated (+) and down-regulated (−) gene counts (signed square-root scale) and marker composition across all 18 transcriptional scoring panels evaluated in Figure 2, ordered by functional axis. Panels with ≤12 genes display their complete marker lists; larger published panels show their scoring method and representative markers.*

![Pairwise gene overlap matrix across all 18 transcriptional panels.](assets/figures/signature_gene_overlap.svg)

*Figure S10.  Pairwise gene overlap across the 18 transcriptional panels ordered by Figure 2’s four functional axes. Cells are shaded by Szymkiewicz–Simpson overlap coefficient (`|A ∩ B| / min(|A|, |B|)`) and annotated with exact shared gene counts; shaded diagonal cells give each panel’s total gene count.*

<!-- PART: APPENDICES -->

## H37 (PFO004) osteosarcoma study and counterfactual audit

*Appendix A*

*Technical Report Appendix — excluded from the preprint snapshot and retained here for the living Technical Report and sibling-study co-authors.*

The first TCRsift workflow was built in 2024 to analyze 15 single-peptide long-peptide (>16 AA) expansion cultures (91,493 sequenced 10x 5′ droplets) from a patient with locally recurrent osteosarcoma (coded PFO004 in early archives and H37004 in the companion manuscript, Bennett, H. et al., *bioRxiv* 2026, [10.64898/2026.10.09.757920](https://doi.org/10.64898/2026.10.09.757920)) studied within the **Rare Cancer Research Foundation (RCRF)** project. Because each well stimulated whole PBMCs against a different patient mutation, genuinely antigen-specific clones were required to have at least 3 cells, at least 99% single-culture exclusivity (peak frequency divided by the sum of frequencies across all 15 cultures), and no pathogen CDR3β match in VDJdb or IEDB, with peak-frequency cutoffs calibrated by 1D logistic regression across five FDR tiers (0.0001 to 0.15).

![Step-by-step attrition from 91,493 sequenced droplets to the final 26 CD8 and 56 CD4 candidate receptors in H37004.](assets/technical-report/figures/appendix_h37_funnel.svg)

*Figure A1.  Step-by-step attrition from 91,493 sequenced droplets to the final 26 CD8+ and 56 CD4+ candidate receptors in H37004 across 15 patient neoantigen peptide cultures (EPG5, KIF1C, KDM3B, BTD, MYO15B, SLC25A12, TECPR1 MHC-I/II, MAP2, DYNC1H1, MYO9A, NR2F2, CUL9, ADGRF5, EXOC4).*

In Round 1 TCR-T testing, 25 of 26 synthesized receptors expressed functionally and four recognized vaccine peptides (`TCR-9` to `DYNC1H1`; `TCR-24`, `TCR-25`, and `TCR-26` to `EXOC4`, all three rescued by partial CDR3β counting). All four proved MHC class II-restricted; follow-up Round 2 cultures using isolated CD8 T cells and autologous dendritic cells with MHC-II blockade recovered two `MAP2` frameshift-reactive CD8 receptors (`TCR-32` and `TCR-34`), where retrospective `TumorReactive`, `NeoTCR8`, and `MANAscore` scoring each ranked both hits #1–#2 (AUROC 1.00; PRISM 0.97; clone size 0.44).

### Round 1 counterfactual replay and lineage-bug audit

Replaying the 2024 Round 1 selection after fixing two early notebook bugs — calling lineage before expanding multi-chain records (Bug 1, allowing a single dual-chain CD8 doublet to outweigh 15–31 CD4 cells) and crediting QC-failing α-dropout cells in partial-β counts (Bug 2) — plus modern clone-level lineage voting removed 10 of 26 original CD8 picks (including all four MHC-II hits, moving `TCR-9` and `TCR-26` to CD4 testing) while adding only one untested candidate (`CAESPFSGTYKYIF / CASSQEGGTYEQYF`, credited with 3 cells / 0.71% in `P15 EXOC4` under `partial-cdr3b`, absent from TILs, Round 2, and AmplifyBio SCT). After correction, the 1D logistic FDR cutoffs barely shifted (`0.333% → 0.335%` for complete-single, `0.393% → 0.394%` for complete-multi, and `0.447% → 0.436%` for `partial-cdr3b`).

| Selection rules | CD8 list | Originals kept | Originals dropped | New | Original TCR IDs dropped |
| --- | --- | --- | --- | --- | --- |
| 2024 notebook | 26 | 26/26 | 0 | 0 | — |
| Bug 1 fix only | 20 | 20/26 | 6 (23.1%) | 0 | 1, 7, 8, 9, 13, 14 |
| Bug 2 fix only | 26 | 25/26 | 1 (3.8%) | 1 | 24 |
| Both fixes | 20 | 19/26 | 7 (26.9%) | 1 | 1, 7, 8, 9, 13, 14, 24 |
| Both fixes + modern lineage voting | 17 | 16/26 | 10 (38.5%) | 1 | 1, 7, 8, 9, 13, 14, 17, 24, 25, 26 |

> **Why fixing Round 1 could not recover more CD8⁺ hits:** Of the 16 original CD8⁺ picks retained under modern lineage voting, 0 recognized a vaccine peptide in wet-lab testing (2 reacted to autologous EBV-LCLs in both DMSO and peptide wells; 14 tested negative). Checking every independently identified CD8⁺ receptor from Round 2 and the AmplifyBio single-chain-trimer (SCT) screen against all 91,493 Round 1 droplets confirms that the 11-day whole-PBMC long-peptide culture format — not threshold calibration — limited Round 1 CD8⁺ recovery (Table below).

| Independently identified CD8⁺ receptors | Paired-chain matches across all 91,493 Round 1 droplets |
| --- | --- |
| Round 2 `MAP2` (`TCR-32`, `TCR-34`; `HLA-B*27:05`) | Zero cells carried either validated receptor across all 15 Round 1 cultures. |
| AmplifyBio SCT `MAP2` (13 receptors; `HLA-B*27:05` or `B*08:01`) | Only `CLVGPSGYSTLTF / CASSYQGGTNNEQFF` appeared, in a single `P9 (MAP2)` cell (below the 3-cell floor). |
| AmplifyBio SCT `DYNC1H1` (9 receptors; `HLA-C*07:01`) | Zero matches in `P10 (DYNC1H1)`. One receptor appeared in 3 cells split across unrelated `P11` and `P14`. |

### Round 1 signature audit and longitudinal tumor biopsies (`h37-paper`)

Scoring the 26 tested Round 1 culture TCRs retrospectively confirmed that replacing the 15-well exclusivity contrast with `AcuteActivation` or legacy PRISM would have hurt selection (AUROC 0.45 each), whereas pairing `AIM` (`TNFRSF9`/`TNFRSF4`) with TCRsift’s raw `FOXP3 ≥ 50%` Treg audit lifted AUROC from 0.750 to 0.844 by trimming 6 of 22 non-hits with zero hit loss (`log(CD4) − log(CD8)` reached 0.859, reflecting the MHC-II hits). Across matched longitudinal tumor biopsies (`h37-paper`), only 9 of 82 culture-selected clones appeared in TILs (none exhausted in situ), whereas 150 of 178 ex vivo TIL tumor-reactive candidates were absent from culture and 28 sat below the culture cutoff — showing that fresh-TIL `prioritize` and culture expansion sample complementary compartments.

Revisiting H37 alongside longitudinal tumor biopsies introduced three permanent design lessons into TCRsift: (1) normalize and z-score peptide cultures and tumor timepoints strictly within each compartment rather than pooling them; (2) select panel markers by Spearman correlation with clonal expansion rather than raw detectability (dropping ubiquitous `CD69` and separating Treg-enriched `IL2RA`/`TNFRSF4` from `AcuteActivation`); and (3) use lineage-matched minimum culture counts (`≥ 2` cells for CD8⁺ vs. `≥ 5` for CD4⁺ in `til-select`), because requiring 5 culture cells missed genuine tumor-resident CD8⁺ clones. Profiling the full tumor microenvironment around those TILs also produced the companion `tcrsift cells` single-cell atlas pipeline (`≥ 200` genes, `≥ 1,000` UMIs, `< 20%` MT, three-way doublet flagging, Pearson-residual normalization, Harmony integration, and cancer-testis-antigen tumor calling).

| H37 functional panel | Genes | Compartment behavior & `v3.45.0` descendant |
| --- | --- | --- |
| Activation | `TNFRSF9` (4-1BB), `MKI67` (Ki-67) | Tracks acute antigen encounter in culture; became `AcuteActivation`. |
| Cytolytic | `PRF1`, `GZMB` | Moderately concordant across culture and TILs; kept verbatim as `Cytolytic`. |
| Exhaustion | `PDCD1`, `TOX`, `LAG3`, `HAVCR2`, `TIGIT` | Chronic dysfunction readable in TILs; expanded with `CXCL13`, `ENTPD1`, `CTLA4`, `ITGAE` into `TumorReactive`. |

## MART-1 multi-sort TCR-seq study

*Appendix B*

*Technical Report Appendix — excluded from the preprint snapshot and retained here for the living Technical Report and sibling-study co-authors.*

In May–June 2026, a second project adopted an early packaged version of TCRsift (`v0.3–v2.94.0`) to analyze single-cell TCR-seq across seven parallel HLA-A\*02:01 MART-1 (`ELAGIGILTV`) enrichment arms (activation-marker sorting, dye-dilution proliferation, IFN-γ capture, and peptide–MHC tetramers in single and paired gates) across three healthy donors (`B1-2`, `B1-3`, and `B1-4`).

![Share of distinct CD8 clonotypes using the germline-biased TRAV12-2 alpha variable gene across the three MART-1 donors.](assets/technical-report/figures/appendix_mart1_trav12_2.svg)

*Figure A2.  Share of distinct CD8+ clonotypes using the germline-biased TRAV12-2 alpha variable gene across the three MART-1 donors (1,112 of 6,574 in B1-2; 2,185 of 4,696 in B1-3; 3,633 of 8,017 in B1-4). Healthy blood carries a large naive TRAV12-2 precursor pool for MART-1, causing raw abundance to favor public, less-differentiated binders.*

### Why MART-1 reshaped selection, expression panels, and PRISM

Because all seven sort arms targeted the same peptide, true antigen-specific clones appeared across multiple arms, making H37’s 99% single-culture exclusivity unusable. At the same time, the large germline-encoded `TRAV12-2` precursor pool caused pure frequency ranking to overlook rarer, private, more differentiated receptors. MART-1 therefore selected within each sort arm (above a 0.1% frequency floor) the union of the **top 12 clones by frequency** and the **top 3 clones by legacy PRISM**, defined as the mean percentile rank of `[−Ppost(α), −Ppost(β), +AcuteActivation (TNFRSF9, MKI67), −Naive (7-gene)]`, where `Ppost` is an order-2 amino-acid k-mer model trained on five neutral 10x PBMC repertoires (15,948 α and 18,110 β sequences) and the seven-gene naive set (`TCF7`, `LEF1`, `CCR7`, `SELL`, `IL7R`, `CD27`, `CD28`) is z-scored within each sort condition.

Analyzing MART-1 across donors and gates also showed that `TNFRSF9`/`MKI67` was systematically lower in public `TRAV12-2` clones, whereas cytotoxic effector genes minus naive genes outperformed effector-alone in every sort gate and became `Differentiated` (`v2.21`). Together, MART-1 introduced five permanent capabilities into TCRsift: explicit multi-axis metadata (`donor`, `method`, `timepoint`, `apc`), weighted partial-chain attribution with dominance-gated dual-α merging (`tcrsift.attribution`), the effector-minus-naive `Differentiated` panel, contig-verified native signal-peptide construct assembly (62 constructs in `B1-2` and 70 in `B1-3` with zero errors), and later the zero-parameter abundance-weighted chain-exclusivity modifier (`chain_exclusivity = min(w_αβ/w_α, w_αβ/w_β)`), which decouples chain-pairing promiscuity from gene expression without penalizing 10x single-cell doublets (with `--no-prism-deflate` available when intentionally targeting public-α families such as `TRAV12-2`).

## Release history, enduring core conventions, and v3.45.0 architecture crosswalk

*Appendix C*

*Technical Report Appendix — living architectural history excluded from the preprint snapshot.*

![Monthly git commit cadence in pirl-unc/tcrsift from June 2024 through December 2026 showing four study-driven development bursts.](assets/technical-report/figures/appendix_commit_cadence.svg)

*Figure A3.  Monthly commit volume in `pirl-unc/tcrsift` from June 2024 through `v3.45.0` (December 2026), showing four study-driven development bursts: packaging the H37 notebooks (January 2026), building the MART-1 multi-sort workflow (May–June 2026), analyzing H37 longitudinal tumor biopsies and single-cell atlas (July 2026), and developing ex vivo `prioritize`, native `tcrsift.tcrdist`, and the 15-cohort public benchmark suite (October–December 2026).*

| Period | Releases | Primary driver and architectural milestone |
| --- | --- | --- |
| Jun–Aug 2024 | Pre-release | Helper extraction from RCRF H37004 / PFO004 notebooks (`tcrsift.model` logistic FDR and Cell Ranger loader). |
| Jan 2026 | v0.2.0 – v0.2.2 | Packaged CLI with YAML config, Ensembl IDs, and modular expression scoring; notebook directory retired. |
| May–Jul 2026 | v0.3 – v3.20 | Multi-donor MART-1 TCR-seq workflow (PRISM, `Ppost`, partial attribution, native assembly) plus H37 TIL panels and `tcrsift cells`. |
| Oct–Dec 2026 | v3.22 – v3.46.0 | Ex vivo `tcrsift prioritize`, native `tcrsift.tcrdist`, ten published tumor-reactive signatures, abundance-weighted chain exclusivity, co-marker Treg rescue, external ML score ingestion (`--external-scores`), zero-dependency repertoire/motif summaries, and harmonized 15-cohort `datacache` benchmarks. |

### Three architectural shifts and six enduring core definitions

Across those four waves, TCRsift underwent three major shifts: (1) from single-donor notebook scripts to a multi-axis (`donor`, `method`, `timepoint`, `apc`) CLI pipeline with formal fractional partial-chain attribution (`v0.3–v2.31`); (2) from abundance-only selection to multi-modal evidence combining expression signatures, k-mer publicness, and compartment-aware tumor/culture scoring (`v2.26–v3.20`); and (3) from expansion-culture sorting to unexpanded ex vivo discovery (`tcrsift prioritize`), native zero-dependency `tcrsift.tcrdist`, and 15-cohort public benchmarking (`v3.22–v3.45.0`).

At the same time, six core definitions written in the first 2024 H37004 notebook still hold in `v3.45.0`:

| Core element | Original 2024 rule (H37004 v1–v4) | Status in `v3.45.0` |
| --- | --- | --- |
| Clonotype identity | Identical paired CDR3α and CDR3β amino-acid sequences within a donor. | Unchanged; identical receptors in two donors stay separate candidate units. |
| T-cell CD3 gate | Sum raw UMI counts of `CD3D + CD3E + CD3G` to exclude non-T droplets. | Unchanged principle; default floor standardized at `≥ 3` summed CD3 UMIs. |
| CD4 / CD8 lineage call | Compare `CD4` against `CD8A + CD8B` with `+1` pseudocount; ratio `> 3` for *Confident*. | Unchanged formula; added optional `pre_sorted` rescue for FACS-sorted CD4⁺ dropout. |
| Droplet complexity bounds | `250–15,000` detected genes, `500–100,000` UMIs, `≤ 8%` mitochondrial reads. | Unchanged defaults; culture runs keep `2%` MT floor while ex vivo `prioritize` sets `0%`. |
| Partial-chain awareness | Recognized in `v4` that α-dropout hides clones and dual-chain cells need fractional handling. | Formalized in `tcrsift.attribution` with proportional β-sharing and dominance-gated dual-α merging. |
| Construct orientation | Full-length β chain – 2A linker – α chain with canonical constant regions. | Unchanged orientation; upgraded from exogenous `CD8A`/`CD28` leaders to native contig signal peptides. |

> **Why the 2% mitochondrial floor differs across modes:** In expansion cultures (H37 and MART-1), droplets with near-zero mitochondrial RNA are often stripped nuclei or ambient debris, so `LoadConfig` keeps a `2–8%` window. In fresh tumor biopsies and resting blood, metabolically quiet lymphocytes frequently sit below `2%` mitochondrial counts, so ex vivo `prioritize` disables the lower floor (`0–8%`), while the `tcrsift cells` single-cell atlas workflow uses `< 20%` MT to retain resting and stressed tissue cells.

Rather than replacing earlier study workflows when ex vivo prioritization arrived in `v3.22`, TCRsift preserved every workflow as a named mode:

| Pipeline stage | H37 & MART-1 heritage | TCRsift v3.45.0 equivalent and refinement |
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

*Technical Report Appendix — collaborator boilerplate excluded from the preprint snapshot.*

These three paragraphs document the two founding studies as executed and the unified `v3.45.0` workflow so collaborators can cite each analysis accurately without conflating earlier pipelines with current defaults.

### 1. H37 study (PFO004 / `h37-paper`, RCRF osteosarcoma project)

> Paired 10x Genomics single-cell RNA and V(D)J libraries from 15 single-peptide neoantigen expansion cultures were processed with Cell Ranger and filtered to cells with 500–100,000 UMIs, 250–15,000 detected genes, 2–8% mitochondrial reads, detectable CD3 transcripts, and productive α and β CDR3 chains. Lineage required a threefold ratio between `CD4` and summed `CD8A`/`CD8B` counts after adding a pseudocount of one. Clonotypes were defined by paired CDR3αβ amino-acid sequence and quantified under three counting schemes (single unambiguous pairs, fractionally split multi-chain cells, and complete plus unambiguously rescued β-only cells), retaining clones with at least three cells, at least 99% single-culture exclusivity, and no pathogen CDR3β match in VDJdb or IEDB. Peak within-culture frequency cutoffs were calibrated by 1D logistic regression against viral database matches across five nested false-discovery-rate tiers (0.0001 to 0.15), taking the union across counting schemes (26 CD8+ and 56 CD4+ receptors), and assembled as β–T2A–α constructs with canonical constants and CD8A/CD28 leaders. In `h37-paper`, culture and longitudinal TIL transcriptomes were normalized and z-scored separately within each culture or timepoint across Activation (`TNFRSF9`, `MKI67`), Cytolytic (`PRF1`, `GZMB`), and Exhaustion (`PDCD1`, `TOX`, `LAG3`, `HAVCR2`, `TIGIT`), alongside a Scanpy/Harmony single-cell tumor atlas.

### 2. MART-1 multi-sort TCR-seq study (`tcrsift v2.94.0`)

> Paired 10x Genomics 5′ gene-expression and V(D)J libraries across seven parallel HLA-A\*02:01 MART-1 (`ELAGIGILTV`) sorting arms (activation-marker sorting, dye-dilution proliferation, IFN-γ capture, and peptide–MHC tetramers) in three healthy donors were processed with `tcrsift v2.94.0` using culture bounds (250–15,000 genes, 500–100,000 UMIs, 2–8% mitochondrial reads, at least three CD3 UMIs, at least two UMIs per primary chain, and a threefold CD8/CD4 lineage ratio). Weighted partial-information attribution recovered α-dropout cells via shared CDR3β, split dual-β cells proportionally, and merged recurrent biological dual-α clones present in at least two cells and half of the β chain’s paired cells. Within each sort arm, CD8+ clones above 0.1% frequency were chosen by taking the union of the top 12 by frequency and the top 3 by PRISM, an equal-weight mean percentile rank of low neutral-PBMC k-mer publicness (`Ppost`) on both chains, high `TNFRSF9`/`MKI67` activation, and low seven-gene naive expression z-scored within each condition. Public IEDB, CEDAR, and VDJdb matches were retained as audit flags, and selected clones (62 constructs in donor B1-2 and 70 in B1-3) were assembled as contig-verified β–T2A–α coding sequences using native signal peptides with germline fallback and codon optimization.

### 3. Re-analyzing culture, sort, or fresh-TIL datasets on `tcrsift v3.46.0`

> Single-cell RNA and V(D)J libraries were analyzed with `tcrsift v3.46.0`. Expansion cultures retained the 2–8% mitochondrial window and weighted partial-chain attribution, selecting multi-peptide clones by logistic FDR (`tcrsift filter --method logistic`) and single-epitope multi-arm sorts by `tcrsift select --prism` with bundled neutral k-mer `Ppost` models, abundance-weighted chain exclusivity (`chain_exclusivity = min(w_αβ/w_α, w_αβ/w_β)`), and the `Differentiated` contrast. Fresh ex vivo tissue or blood disabled the 2% mitochondrial floor (0–8% MT) and ran `tcrsift prioritize`, qualifying clones within each donor, sample, and lineage via either a size-matched 99th-percentile mean null (2,000 draws) or hypergeometric high-cell enrichment (at least five cells above the 90th percentile, `P ≤ 0.01`), allocating slots by priority-tiered round-robin across Tier-1 disease panels (`TumorReactive`, `TRTpred`, `NeoTCR4/8/PBL`, `MANAscore`, plus any attached `--external-scores` classifier columns) and tissue-matched Tier-2 activation backfill (`AIM`, `AcuteActivation`, `Proliferation`), with `FOXP3`/`RTKN2`/`IL2RA`/`IKZF2` Treg auditing and automatic `repertoire_summary.csv` diversity outputs. Public specificity annotation used species-aware paired-chain matching plus native zero-dependency TCRdist (`tcrsift annotate --match-mode tcrdist`; default paired radius 48), and selected receptors were assembled with native contig leaders, germline V/J completion for truncated contigs, and repeat-free focal codon optimization.

## Point-by-point informatics replies to *J. Immunol.* reviewers

*Appendix E*

*Technical Report Appendix — confidential sibling-paper review material excluded from the preprint snapshot and retained solely for H37 co-authors.*

This appendix reproduces each computational question raised in the peer review of the H37 osteosarcoma manuscript (`JIMMUNOL-RA-2026-840`) together with self-contained, reviewer-facing responses, tables, and figures focused strictly on the single-cell RNA/TCR informatics methods used in the study.

### 1. CD4/CD8 assignment of the 26 Round 1 TCRs (Reviewer 1, Major 3c)

*Reviewer 1 comment: “How CD4-derived/MHCII restricted TCRs were selected from a CD8-focused bioinformatics pipeline is not discussed. When mapped back onto the scSeq data, how clear was the CD4/CD8 assignment of the four MHCII restricted TCRs vs the rest? E.g. TCR-T 25 recognizes the vaccine peptide as well as 11-mer peptides, but the authors still go on and predict binding to MHCI alleles. Wouldn’t the first step be to go back to the gene-expression data and verify this TCR is CD8-derived or possibly misassigned?”*

> **Response:** We mapped all 26 Round 1 tested TCRs back to the 91,493-cell scRNA-seq matrix and quantified droplet-QC-passing (`2–8%` MT, CD3, UMI, and gene filters) `CD4` versus `CD8A+CD8B` expression per clone across three sequential filtering corrections (Figures E1 and E2). Across the full repertoire (`37,589` QC-passing paired clones: `9,958` CD8-majority, `13,308` CD4-majority, `14,323` tie/no-coreceptor), **143** CD4-majority clones carried `≥ 1` dual-β CD8+ doublet, and **6,629 of 17,678** α-dropout (β-only) droplets failed mitochondrial/droplet QC (Figure E1B). In the Round 1 shortlist of 26 picks (Figure E1A, Figure E2): **(1)** expanding multi-chain (`CTaa`) records *before* assigning lineage removes **6 picks** (`TCR-1`, `TCR-7`, `TCR-8`, `TCR-9`, `TCR-13`, `TCR-14`) where 16–33 CD4+ cells were overridden by a single multi-chain CD8+ cell (5 dual-β doublets plus 1 dual-α cell for `TCR-7`; `TCR-9`: 33 CD4+ vs. 0 single-β CD8+ cells); **(2)** enforcing droplet QC (`2–8%` MT) on α-dropout cells before partial-β rescue removes **TCR-24** (`0` droplet-QC-passing single-β cells; 6 dying `>8%` MT β-only cells, 4 CD4+) and admits 1 untested candidate (`CAESPFSGTYKYIF/CASSQEGGTYEQYF`, `P15`, 0 cells in TILs/Round 2/SCT); and **(3)** clone-level paired CD4/CD8 majority voting (excluding dual-β doublets and counting Confident + Likely single-coreceptor cells) removes **3 picks** — **TCR-25** (paired cells tied 2 CD8+ vs. 2 CD4+, no CD8+ majority), **TCR-26** (0 QC-passing CD8+ vs. 2 CD4+ cells + 1 doublet, and CD4-assigned in matched TILs), and `TCR-17` (0 single-β paired cells). All four wet-lab-validated MHC class II vaccine hits (`TCR-9`, `TCR-24`, `TCR-25`, `TCR-26`) are reclassified out of the CD8+ shortlist (`TCR-1`, `TCR-7`, `TCR-9`, and `TCR-26` qualify on the CD4+ list), leaving 16 retained CD8+ clonotypes (`TCR-16` is 8 CD8+ vs. 1 CD4+ once 72 dying `>8%` MT β-only cells are excluded). In wet-lab testing of those 16 retained CD8+ clones, **0 validated against a minimal MHC-I vaccine epitope** (2 — `TCR-4` and `TCR-10` — showed peptide-independent IFNγ reactivity to autologous EBV-LCLs in both DMSO and peptide wells, and 14 were non-reactive); genuine minimal MHC-I vaccine-epitope reactivity was established only in Round 2 (`TCR-32` and `TCR-34`, `MAP2` `GRVVPFTKA` / `HLA-B*27:05`). We now include this audit in the revised manuscript and have removed the MHC-I binding analysis for `TCR-25`.

![Step-by-step lineage and QC filtering cascade across the 26 Round 1 CD8 picks and repertoire-wide clone and droplet counts on both sides of each filter.](assets/technical-report/figures/appendix_e1_filtering_flow.svg)

*Figure E1.  A) Exact clone counts on both sides of the three lineage/QC filtering rules across the 26 Round 1 CD8+ picks (26 → 20 → 20 → 17). B) Repertoire-wide scope across all 37,589 droplet-QC-passing paired clonotypes (including 143 CD4-majority clones vulnerable to dual-β CD8+ doublet override) and all 17,678 β-only droplets (6,629 failing 2–8% MT / droplet QC).*

![Droplet-QC-passing scRNA-seq CD4 versus CD8 supporting cell counts across all 26 Round 1 tested TCRs grouped by filtering step.](assets/technical-report/figures/appendix_e2_tcr26_cd4_cd8.svg)

*Figure E2.  Droplet-QC-passing (2–8% MT) single-β scRNA-seq CD4+ vs. CD8+ cell counts across all 26 Round 1 TCRs, stacked into paired αβ (dark) and β-only α-dropout (light) droplets (`paired+β-only` labeled at bar ends) so Step 3 paired-cell voting is directly visible. All 4 wet-lab-validated MHC-II hits (shaded) exit CD8+; among 16 retained CD8+ picks, 0 validated against a minimal MHC-I vaccine epitope (2 EBV-LCL DMSO+, 14 non-reactive).*

### 2. Per-culture QC, clonotype counts, and CD4/CD8 separation (Reviewer 1, Pipeline #1; Reviewer 2, Major #3)

*Reviewer 1 comment: “How many cells were sequenced per culture, how many clonotypes were retrieved? Did clonotypes clearly separate by CD4/CD8 expression? Such information would be useful for the reader to judge the quality of the scSeq dataset.”  Reviewer 2 comment: “In addition, data describing the expanded TCR clonotypes … are largely not included in the main body. Given their relevance to the study’s conclusions, these data should be included in greater detail.”*

> **Response:** Across the 15 single-peptide cultures, 91,493 droplets were sequenced and 53,391 passed droplet QC (500–100,000 UMIs, 250–15,000 detected genes, 2–8% mitochondrial reads, detectable CD3 transcripts) with complete paired αβ TCRs (Table below; Figure E3). Thirteen cultures showed healthy mitochondrial and library-complexity profiles (median 4.2%–5.6% MT, 2,000–3,068 detected genes, 53.5%–76.2% overall retention), whereas two cultures — `P3 (KDM3B)` and `P15 (EXOC4)` — experienced pronounced cellular stress: 91.2% of `P3` droplets (median 12.3% MT, 764 genes) and 74.8% of `P15` droplets (median 9.6% MT, 1,295 genes) fell outside the 2–8% MT window, combining with 40.6% and 52.1% unpaired-TCR dropout to exclude 93.9% and 86.6% of droplets overall. Within QC-passing paired cells, `CD4` and `CD8A+CD8B` expression separated cleanly into 18,819 Confident CD8+ (1,392 Likely CD8+) and 8,360 Confident CD4+ (12,473 Likely CD4+) cells, with only 1,736 ambiguous droplets (3.3%). Applying clone-level CD4/CD8 majority voting across all 15 cultures yields 17 scRNA-called CD8+ candidates (16 of the original 26 plus 1 untested clone) with zero wet-lab-validated CD8+ hits missed.

![Per-culture H37004 QC distributions showing mitochondrial percentage versus the 2 to 8 percent window, detected genes library complexity drop, and per-filter attrition across all 15 cultures.](assets/technical-report/figures/appendix_e3_h37_qc_metrics.svg)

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

![Per-culture CD4 versus CD8 single-culture-exclusive clonal expansion and revised Supplemental Figure 2A showing all clone classes, the 0.333 percent logistic FDR threshold, and tested TCR outcomes.](assets/technical-report/figures/appendix_e4_per_culture_cd4_cd8.svg)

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

![Round 2 TCR-27 to TCR-36 scRNA-seq CD4 versus CD8 cell counts and pool origin alongside a mean UMI marker heatmap comparing Round 2 clones against Round 1 outcome groups.](assets/technical-report/figures/appendix_e7_round2_comparison.svg)

*Figure E5.  Round 2 companion to Figure E2 and cross-stage marker comparison. A) scRNA-seq CD4+ vs. CD8+ cell counts (log scale) and culture origin across all 10 Round 2 TCRs (`TCR-27`–`36`), confirming 10/10 pure CD8+ lineage and zero Round 1 droplets for both validated `MAP2` frameshift MHC-I hits (`TCR-32` & `TCR-34`). B) Mean UMI expression of `CD8`, `CD4`, `PDCD1`, `GZMB`, `PRF1`, and `IFNG` across all 10 Round 2 clones (primary expanded pool) contrasted with Round 1 outcome-group medians.*

### 7. MHC-I allele breadth and `TCR-32` epitope prediction (Reviewer 1, Minor #3 & Major)

*Reviewer 1 comments: “The discussion states that reactivity is observed across 5 HLA alleles … data shown do not allow any conclusion on MHC I restriction of these responses. Based on PBMC Elispot they might all be CD4-mediated.”  “The authors suggest that the epitope predicted for TCR-32 might not be correct. This could easily be investigated and discussed with respect to the accuracy of HLA-binding prediction, especially for less common HLA-alleles.”*

> **Response:** We agree and have revised the Discussion to clearly separate *predicted MHC class I candidate epitopes contained within ELISpot-positive long peptides* from *experimentally confirmed MHC class I restriction* (demonstrated here for `TCR-32` and `TCR-34` on `HLA-B*27:05`). Regarding `TCR-32`, we clarify that the predicted 9-mer (`GRVVPFTKA`) clearly elicited reactivity, so the prediction was not wholly incorrect; however, standard MHC-I binding predictors have sparser training data for less common alleles such as `HLA-B*27:05` and frameshift-derived sequences, and a 1–2 amino-acid register shift or 8-/10-/11-mer length variant within the vaccine long peptide commonly accounts for stronger reactivity to the long peptide than to a single predicted 9-mer core.

### 8. End-to-end study synthesis, root-cause accounting, and transcriptional signatures (Reviewer 1, Major 1–3; Reviewer 2, Major #3)

*Reviewer synthesis: How all 36 tested TCRs across Round 1 (n = 26) and Round 2 (n = 10) fit together, what drove false positives versus validated SNV (MHC-II) and frameshift (MHC-I) hits, and whether single-cell transcriptional signatures and Treg filtering improve selection precision beyond clonal expansion alone.*

> **Response:** Combining the Round 1 (26 tested TCRs) and Round 2 (10 tested TCRs) datasets resolves both the low initial precision and the shift from MHC-II SNV hits to MHC-I frameshift hits (Figure E6A–B). In Round 1, **16 of 22 non-vaccine picks** reflected preventable computational or culture-stress artifacts: 5 CD4+ clones flipped by pre-expansion multi-chain grouping (`TCR-1`, `7`, `8`, `13`, `14`; 4 from ELISpot-negative wells), 6 picks in stressed `P3`/`P15` driven solely by unfiltered `>8%` MT β-only rescue (`TCR-3`, `16–19`, `21`), 3 tiny `2–3`-cell `P15` clones inflated by the collapsed `159`-cell CD8+ denominator (`TCR-20`, `22`, `23`), and 2 synthesis slots spent on one uncollapsed dual-α clone (`TCR-5`, `6`). Of the remaining 6 clean single-α CD8+ clones, 2 came from ELISpot-negative/low wells (`TCR-12`, `15`), 2 were unannotated EBV-LCL-reactive memory CD8+ clones (`TCR-4`, `10`), and 2 were bystanders in CD4-driven wells (`TCR-2`, `11`). Meanwhile, all 4 validated Round 1 vaccine hits (`TCR-9`, `24`, `25`, `26`) were MHC-II SNV clones from strongly ELISpot-positive wells (`P10`, `P15`), whereas both validated `MAP2` frameshift MHC-I hits (`TCR-32`, `TCR-34`; `GRVVPFTKA` / `HLA-B*27:05`) required isolated CD8+ T cell + autologous DC cross-presentation in Round 2 (0 droplets in Round 1). Retrospectively evaluating single-cell transcriptional signatures across both rounds (Figure E7) shows that gene-expression scoring substantially outperforms clonal expansion alone when matched to assay context: in Round 1, pairing an activation-induced marker score (`AIM`: `TNFRSF9` + `TNFRSF4`) with `FOXP3 < 50%` Treg exclusion lifted AUROC from `0.750` to `0.844` (`p = 0.042`, removing 6 of 22 non-hits including Treg false positives `TCR-7` and `TCR-8` with 0 hits lost), whereas chronic CD8 TIL programs sat at or below chance (`NeoTCR8` `0.47`, `MANAscore` `0.34`). Conversely, in Round 2 isolated CD8+ + DC cultures, published CD8 tumor-reactive and exhaustion/activation gene programs (`NeoTCR8`, `MANAscore`, and `CXCL13/CD39/PD1/4-1BB`) each ranked `TCR-32` and `TCR-34` **#1–#2 (AUROC 1.00)** and a sequence-rarity + activation composite reached `0.97`, compared with `0.44` for clone size alone (with small-sample caution at `n = 2` hits vs. `8` non-hits).

![End-to-end H37004 discovery map showing Round 1 and Round 2 root-cause breakdowns across all 36 tested TCRs and a structured map linking each peer-review question to its quantitative resolution.](assets/technical-report/figures/appendix_e5_study_overview_and_causes.svg)

*Figure E6.  A) Unified outcome and root-cause accounting across all 36 tested H37004 TCRs in Round 1 (whole PBMC, n = 26) and Round 2 (CD8+ + DCs and PBMC + anti-MHC-II, n = 10). B) Cross-reference mapping each major peer-review question to its quantitative resolution.*

![Retrospective transcriptional signature and FOXP3 Treg-filter benchmark across Round 1 whole-PBMC cultures and Round 2 isolated CD8 plus autologous DC cultures.](assets/technical-report/figures/appendix_e6_signature_benchmark.svg)

*Figure E7.  Retrospective transcriptional signature AUROCs across both rounds. A) Round 1 (n = 26: 4 MHC-II SNV hits vs. 22 non-hits), comparing all 26 picks vs. FOXP3 < 50% Treg exclusion (n = 20, dropping 6 non-hits with 0 hits lost). B) Round 2 CD8+ + DC cultures (n = 10: 2 MAP2 frameshift MHC-I hits vs. 8 non-hits), contrasting clone size (0.44) vs. published CD8 tumor-reactive and activation/exhaustion programs (1.00, ranking TCR-32 & TCR-34 #1–#2).*
