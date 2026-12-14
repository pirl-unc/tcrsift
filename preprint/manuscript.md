# TCRsift: Prioritizing and assembling antigen-reactive T cell receptors from single-cell sequencing

Statistical clonotype selection and empirical evaluation across 15 harmonized public single-cell cohorts

**Alex Rubinsteyn\*, Sarah Bennett, Benjamin G. Vincent**

*Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA · \*Correspondence: alex.rubinsteyn@unc.edu*

*WORK IN PROGRESS — Draft preprint under active preparation (not yet submitted).*

### Abstract

Single-cell RNA and paired V(D)J sequencing routinely recover thousands of T cell receptor (TCR) clonotypes per sample, yet downstream cloning can test only tens to hundreds. Candidate selection is confounded by clone-size variance, coreceptor transcript dropout, regulatory T cell (Treg) infiltration, chain-pairing promiscuity, and tissue-specific shifts in T cell state.

Here we present TCRsift, an open-source framework for single-cell TCR prioritization and construct assembly. TCRsift integrates droplet quality control, coreceptor lineage voting, within-stratum expression scoring, external machine-learning score ingestion, and size-matched empirical nulls across clone-mean and minority-subset evidence routes. It adds co-marker-assisted Treg exclusion, abundance-weighted chain-exclusivity deflation, priority-tiered round-robin budgeting, database, repertoire-diversity, and multimer auditing, and full-length $\beta$–T2A–$\alpha$ coding sequence assembly.

Evaluating 21 scoring rules across 15 harmonized human and mouse cohorts (16 contrasts) and nine external tools reveals distinct functional axes. Published “tumor-reactive” signatures do not detect malignancy per se; they report chronic tissue-localized or actively recalled TCR engagement, firing equally strongly in non-malignant colon tissue-resident memory (TRM), autoimmune mouse islets (50/51 sister clones higher in islet than spleen; AUROC 0.97), cancer blood, and Day-7 vaccine recall ($r = 0.71$–$0.80$ with solid TILs). Within those TIL panels, exhaustion/TRM-selective signatures (`TRTpred`, `NeoTCR4`, `MANAscore`) reject resting viral memory (`TRTpred` 0.41), whereas memory-leaking panels (`Meng_TR30`, `NeoTCR8`) fire strongly in resting blood (0.87–0.88). Activation-induced marker (`AIM`) panels are the strongest intratumoral Treg magnets (0.82–0.84) yet the only transcriptional panels surviving PD-1$^+$ pre-sorting. Clone size acts orthogonally—trailing in labeled solid TILs (0.34–0.49) while leading whenever pre-sorting or unlabeled backgrounds compress transcriptional contrast (0.73–0.74).

## Introduction

Translating single-cell immune profiling into engineered TCR therapies or epitope discovery requires compressing $10^3$–$10^5$ paired receptors into a shortlist of 10–200 candidates. Simple heuristics fail in predictable ways. Ranking by clonal expansion favors abundant viral or germline-biased bystanders over smaller, freshly engaged clones. Ranking by raw clone-mean expression inflates noisy two-cell spikes while missing large clones with an active subpopulation. Applying a single solid-tumor exhaustion panel across blood, post-therapy biopsies, short-term cultures, or non-solid organs misreads how T cell transcription shifts across tissues and time.

Existing open-source tools address valuable individual stages of single-cell TCR analysis. General repertoire toolkits—such as `scirpy` [3], `scRepertoire` [39], `Dandelion` [40], and `STARTRAC` [41]—excel at clonal diversity, contig re-annotation, lymphocyte developmental trajectories, and cross-tissue lineage tracking. Sequence-based and multimodal integration methods—including `tcrdist3` [4], `GLIPH2` [44], `CoNGA` [42], `TESSA` [43], and `MixTCRpred` [45]—discover convergent sequence motifs, joint sequence–expression neighborhoods, or binding to curated epitopes. Gene-expression scorers (`Scanpy` [1], `UCell` [2]) and supervised tumor-reactivity models (`NeoTCR` [27, 33], `MANAscore` [28], `TRTpred` [26], `PredicTCR` [46], and bone-marrow `TFiT` [38]) rank reactive transcriptional states, while `muon` / DSB [5, 6] and `ICON` [47] denoise pMHC multimer counts, `OLGA` [7] and `soNNia` [8] model recombination and selection probabilities, and `stitchr` [9] and `DNAChisel` [10] stitch or codon-optimize receptor constructs. In practice, however, translating raw single-cell data into a synthesis-ready TCR shortlist still requires gluing together ad hoc scripts across incompatible data models while leaving clone-size variance calibration, Treg exclusion, coreceptor dropout rescue, doublet-resistant chain exclusivity, donor and panel slot budgeting, and native-contig construct assembly unsolved.

TCRsift addresses these failure modes inside one auditable pipeline, from Cell Ranger outputs through synthesis-ready DNA constructs (Figure 1; Table 1). Rather than hard-coding one universal exhaustion score, TCRsift provides modular context presets spanning fresh tissues, blood, expansion cultures, and short paired restimulation assays—plus direct ingestion of external per-cell or per-clone classifier scores (`--external-scores`)—coupled with clone-size-calibrated empirical nulls, co-marker-assisted Treg exclusion, database holdout-aware specificity and repertoire auditing, and germline-assisted construct assembly.

![TCRsift end-to-end single-cell clonotype prioritization and construct assembly pipeline.](figures/tcrsift_pipeline_overview.pdf)

*Figure 1. Overview of the TCRsift end-to-end pipeline from paired single-cell gene-expression and V(D)J inputs through quality control, context-matched or external-classifier scoring, size-matched empirical null calibration, confounder and specificity auditing, priority-tiered slot budgeting, and native-contig construct assembly.*

Running one calibrated scoring engine across 15 harmonized public human and mouse datasets [11–25]—and benchmarking all six pipeline stages head-to-head against nine external tools [1–10]—also turns the software into an empirical probe of what transcriptional and sequence features actually separate antigen-reactive clones from controls across tissues, sorting gates, and timepoints.

**Table 1.** TCRsift selection workflows mapped by experimental starting material and primary evidence.

| Starting material | Core biological question | Primary selection evidence |
| --- | --- | --- |
| Fresh tumor or blood | Which clones occupy a target transcriptional state? | Calibrated expression, chain exclusivity, and clone size |
| Paired restimulation | Which persistent clones responded to short-term peptide? | Paired activation-score delta and Fisher count enrichment |
| Expansion cultures* | Which clones accumulated in one peptide well? | Within-culture counts, frequency, and multi-well exclusivity |
| Single-cell atlas* | Which cell types and lineages populate the tissue? | Normalized expression, clustering, and lineage annotations |

*\*This preprint benchmarks the ex vivo (`tcrsift prioritize`) and paired restimulation workflows on public cohorts; multi-well peptide expansion cultures (`tcrsift filter`) and the single-cell atlas module (`tcrsift cells`) are documented in the software documentation and Technical Report.*

## Results

### Functional scoring axes across 15 public cohorts

To test what single-cell TCR scoring rules actually measure across tissues, antigen classes, and assay designs, we harmonized 15 public human and mouse RNA + V(D)J cohorts [11–25] (Figure 2; Supplementary Table S1). The cohorts span cloned TCR functional assays [11–14], pMHC multimer binding [15, 16, 19, 20, 24, 25], paired ex vivo peptide restimulation [21], and tissue or lineage controls [17, 18, 22, 23], covering tumor/neoantigen, oncovirus, autoimmune/self, vaccine/pathogen, and tissue/lineage contrasts.

![Taxonomy of all 15 public benchmark datasets.](figures/public_datasets_ground_truth.pdf)

*Figure 2. Overview of the 15 harmonized human and mouse single-cell validation cohorts, grouped by experimental labeling assay (left brackets), showing species, T-cell lineage, antigen class (matching Figure 3’s ribbon), and evaluated positive versus comparator clonotype counts on a $\log_{10}$ scale. Solid gray comparator bars indicate known or experimentally tested negatives; hatched coral bars mark untested TIL backgrounds that still contain unmeasured tumor-reactive clones (matching Figure 4’s hollow markers). Thirteen cohorts populate the 16-contrast cross-regime matrix in Figure 3 (splitting Pulliam into 32/14 blood and 5/53 TIL, Caushi into tumor and normal lymph node, and Boland into healthy colon TRM and ulcerative colitis), whereas Bhatt MC38 and Khatun LCMV (693 GP66$^+$ clones) evaluate murine ortholog adaptation, presorted CD4$^+$ rescue, Treg specificity, and construct assembly. Veatch displays the 646 non-Treg untested comparators used in Figure 3 (1,122 total untested clones including 476 FOXP3$^+$ Tregs in Figure 7; full accessions and caveats in Supplementary Table S1).*

We scored 21 rules under identical donor, sample, and lineage stratification across 16 contrasts from these cohorts (Figure 3; gene counts, full short-panel markers, and pairwise gene overlap in Supplementary Figures S15–S16 and Supplementary Table S2). The rules span ten published tumor-reactive signatures [11, 26–33], eight core state panels, legacy 4-term PRISM, sequence-only $-\text{Ppost}$, and clone size. To place every gene set on an identical within-stratum statistical footing, published modules with external classifier wrappers (`TRTpred` [26] and `MANAscore` [28]) are evaluated here via their signed z-score and weighted-z gene-set proxies rather than the original authors' supervised machine-learning or mixture-model wrappers. Grouping rows by empirical functional axis and columns by immune regime exposes a clear block structure.

![Clone-level AUROC across 21 scoring rules and 16 public contrasts.](figures/signature_benchmark_16cohorts.pdf)

*Figure 3. Clone-level AUROC across 16 public contrasts grouped by functional signature axis (right brackets) and biological regime (top brackets) with antigen-class ribbon; row subtitles indicate source study and up/down gene counts (complete marker lists and pairwise overlap in Supplementary Figures S15–S16 and Table S2). Published modules `TRTpred` and `MANAscore` are scored via their signed z-score and weighted-z gene-set proxies under unified within-stratum normalization (Supplementary Methods). Oh Bladder CD4$^+$ TIL is oriented as Treg versus CD4$^+$ effector ($1 - \text{AUROC}$) so red denotes enrichment on Tregs, matching every other non-tumor column. 10x Blood shows the two-donor mean; dashes mark unavailable chains or orthologs.*

#### Published TIL signatures split into exhaustion/TRM-selective versus memory-leaking axes

Across the four antigen-validated solid-tumor TIL cohorts (Meng [11], Chiffelle [12], Caushi [13], and Veatch [14]), nine published and core TIL panels cluster tightly at 0.70–0.78 mean AUROC. `TRTpred` [26] (0.784), `NeoTCR4` [27] (0.779), and TCRsift’s nine-gene `TumorReactive` (0.765) lead closely, while two-gene `Duhen` [29] averages 0.637. Every transcriptional TIL panel outperforms legacy PRISM (0.608), $-\text{Ppost}$ (0.543), and clone size (0.477).

Steady-state healthy resting blood (10x Genomics Healthy Donors [19], contrasting Flu/EBV/CMV memory against naive MART-1 precursors) divides those ten TIL panels into two distinct sub-families. Exhaustion/TRM-selective panels (`TRTpred` [26], `NeoTCR4` [27], `MANAscore` [28], `Oliveira` [31], `VanDerLeun_TRT` [30], and `Duhen` [29]) stay low or moderate in resting viral memory (`TRTpred` 0.41, `MANAscore` 0.56, `Oliveira` 0.57). `TRTpred` achieves the sharpest rejection of both resting viral memory (0.41) and ulcerative colitis (0.42) because its 89 downregulated genes explicitly subtract generic effector-memory transcripts. By contrast, mixed exhaustion-plus-memory panels (`Meng_TR30` [11] 0.88, `NeoTCR8` [27] 0.87, `TumorReactive` 0.77, and `Hanada_CD8` [32] 0.76) fire as strongly on resting viral memory as circulating effector markers (`Differentiated` 0.89, `AntigenExperienced` 0.88).

#### Active blood phenocopies solid-tumor TILs, not resting blood

Circulating T cells undergoing active antigen engagement closely mirror intratumoral TILs rather than steady-state resting blood. Across the 18 transcriptional panels, Pulliam’s circulating Merkel cell carcinoma (MCC) blood [16] and Minervina’s Day-7 vaccine recall [20] correlate strongly with Meng PDAC TILs [11] (Spearman $r = 0.71$ and $r = 0.80$) and with Chiffelle [12] and Veatch [14] TILs ($r = 0.71$). Non-malignant colon TRM (Boland [18]) and autoimmune mouse islets (Kasmani [24]) likewise activate the same TIL modules (Caushi lung [13] vs. Kasmani islet [24] $r = 0.79$).

Outside chronic tissue or recent recall, other axes dominate. In acute pediatric MIS-C blood (Ramaswamy [22]), circulating effector panels lead (`NeoTCR_PBL` [33] 0.70, `NeoTCR8` 0.68, `Cytolytic` 0.67) while `TumorReactive` sits at chance (0.50). In 16-hour peptide restimulation [21], rapid activation and cytokine panels rise ahead of static exhaustion and proliferation markers.

#### TCR activation and circulating effector panels invert across Tregs and oncovirus TILs

Orienting Oh’s bladder CD4$^+$ TIL cohort [17] as Treg versus CD4$^+$ effector reveals an exact mirror-image polarity across the lower half of Figure 3. TCR-activation panels (`AIM` 0.84, `AIMBroad` 0.82, `AcuteActivation` 0.68) are the strongest Treg magnets in the benchmark. Yet they are also the *only* transcriptional panels staying consistently above 0.57–0.70 across both PD-1$^+$-sorted or unlabeled oncovirus TIL cohorts (Eberhardt [15] 0.57–0.59, Pulliam MCC TIL [16] 0.62–0.70; Spearman $r = 0.76$ between Eberhardt and Treg).

Circulating effector panels show the opposite sign: they actively avoid Tregs (`AntigenExperienced` 0.14, `Differentiated` 0.17, `Cytolytic` 0.28) and invert inside PD-1$^+$-saturated oncovirus TILs (0.34–0.39). Meanwhile, clone size acts orthogonally to every transcriptional axis, scoring at or below chance in labeled solid TILs (0.48), colon TRM (0.41), and autoimmune islets (0.13), yet leading (0.73–0.74) whenever pre-sorting or unlabeled backgrounds compress transcriptional contrast.

### Why TIL signatures succeed or invert: denominators, PD-1$^+$ sorting, and therapy timing

Zooming into the five human solid-tumor CD8$^+$ TIL cohorts (33 patients) clarifies why transcriptional scores dominate some tumor biopsies and invert in others (Figure 4). Meng (PDAC [11]) and Chiffelle (melanoma baseline [12]) tested cloned TCRs against autologous tumor cells, establishing verified tumor-reactive (TR) and non-reactive (NTR) controls. Caushi (NSCLC post-anti-PD-1 [13]) separated MANAFEST neoantigen (MANA) from Flu/EBV/CMV viral clones. By contrast, Eberhardt (HPV$^+$ HNSCC [15]) and Pulliam (MCC [16]) labeled oncovirus-specific clones via pMHC multimers against *unlabeled* TILs.

![Paired TumorReactive versus clone-size AUROC across five human solid-tumor CD8+ TIL cohorts.](figures/benchmark_auroc_by_dataset.pdf)

*Figure 4. Paired clone-level AUROC (95% bootstrap intervals) comparing TCRsift’s nine-gene `TumorReactive` score (blue circles) against clone size (slate squares) across five human solid-tumor CD8$^+$ TIL cohorts. Solid symbols mark cohorts with defined negative controls; hollow symbols mark unlabeled TIL backgrounds. Dashed line marks chance (0.50); right-hand labels show `TumorReactive` / clone-size AUROCs and evaluated clone counts.*

#### Labeled negative controls favor transcriptional reactivity over clone size

Where tested non-reactive or viral controls were available, exhaustion and reactivity panels decisively outperformed clone size both in pooled analyses and within individual patients. In Meng PDAC [11], pooled `TumorReactive` reached AUROC 0.81 while clone size dropped to 0.34 because many of the largest intratumoral expansions were verified non-reactive bystanders; across the eight informative donors ($\ge 2$ TR and $\ge 2$ NTR clones), median per-donor `TumorReactive` AUROC was 0.769 (IQR 0.646–0.892) versus 0.266 (IQR 0.208–0.423) for clone size, outperforming clone size in 7 of 8 patients. Default size-matched cutoffs admitted 73% of reactive clones versus 31% of tested non-reactive clones; priority-tiered scheduling with tissue-matched backfill picked 26 reactive and 2 non-reactive clones at a 50-slot budget (compared with 14 and 1 under flat scheduling) and 43 reactive versus 3 non-reactive clones at 100 slots (compared with 35 and 7 under flat scheduling; Supplementary Figures S13 and S14).

In Chiffelle melanoma [12], pooled `TumorReactive` scored 0.78 versus 0.49 for clone size, with median per-donor AUROC 0.771 (IQR 0.667–0.886) versus 0.500 (IQR 0.363–0.700) across nine informative patients (outperforming clone size in 8 of 9 patients), and TCRsift’s solid-tumor shortlist (196 qualifying clones at a 200-slot budget) recovered 27 reactive versus 13 non-reactive clones (67.5% tested precision). In Caushi NSCLC [13], `TumorReactive` reached 0.69 versus 0.45; `MANAscore` [28] scored 0.78 there, but its three genes were derived on Caushi itself and cannot serve as an independent benchmark.

#### PD-1$^+$ pre-sorting and unlabeled backgrounds invert the ranking

In Eberhardt HPV$^+$ HNSCC [15] and Pulliam MCC TIL biopsies [16], clone size outperformed `TumorReactive` (0.74 vs. 0.47 and 0.73 vs. 0.58). This inversion reflects assay design rather than an absence of transcriptional signal in oncovirus-specific T cells.

Eberhardt FACS-sorted exclusively PD-1$^+$ CD8$^+$ TILs before sequencing, stripping out the PD-1$^-$ bystander tail and leaving high baseline exhaustion across the unlabeled comparator pool (background mean $\log(1+\text{CP10K})$: `CXCL13` 1.70, `PDCD1` 0.58, `LAG3` 0.72, `ITGAE` 0.94). Moreover, the positive set labels only two `HLA-A*01:01` HPV16 E2 epitopes, while the 710 unlabeled PD-1$^+$ comparators include unmeasured HPV E6/E7, non-`A*01:01` HPV, and neoantigen-reactive TILs with slightly higher terminal-exhaustion expression (`LAG3`, `HAVCR2`, `TOX`, `TNFRSF9` single-gene AUROC 0.41–0.50); meanwhile, consistent with Eberhardt’s main finding, HPV E2-tetramer$^+$ clones retain a prominent `IL7R`$^+$ progenitor subset in tumor (single-gene `IL7R` AUROC 0.66) alongside stronger clonal expansion (mean 21.3 vs. 11.1 cells, clone-size AUROC 0.74). Pulliam’s paired peripheral blood cohort [16] demonstrates the comparator-pool effect directly: when the same MCPyV-specific clones are contrasted against defined CMV/EBV/Flu blood controls, transcriptional panels jump to 0.79–0.87 AUROC (`MANAscore` 0.87, `NeoTCR4` 0.86, `TRTpred` 0.82, `NeoTCR_PBL` [33] 0.82, `TumorReactive` 0.79) and beat clone size (0.72). Replacing those viral controls with unlabeled expanded blood clones drops `NeoTCR_PBL` from 0.82 to 0.62, while single-gene `CXCL13` sits at chance (0.50).

#### Post-ACT inflammation narrows bystander separation over time

Sampling time relative to therapy compresses transcriptional contrast much like PD-1$^+$ pre-sorting. In Chiffelle’s paired pre-ACT (8 biopsies) versus Day-30 post-ACT (6 biopsies) melanoma subset [12] (Figure 5), memory and effector panels collapsed significantly between T0 and T30 (`AntigenExperienced` $0.644 \to 0.290$, two-sided bootstrap $p = 0.0002$; `NeoTCR8` $0.684 \to 0.421$, $p = 0.0059$; `Cytolytic` $0.635 \to 0.430$, $p = 0.039$; `Differentiated` $0.624 \to 0.420$, $p = 0.040$), while `TumorReactive` showed a concordant downward shift ($0.747 \to 0.570$, $p = 0.069$ on the modest T30 sample) and tested shortlist precision fell from 10/16 (62.5%) to 2/7 (28.6%) as post-infusion inflammation activated bystander TILs.

![Longitudinal pre-ACT versus Day-30 post-ACT AUROC in Chiffelle melanoma.](figures/blood_cd4_auroc_chiffelle_act.pdf)

*Figure 5. Longitudinal signature AUROC in Chiffelle’s paired pre-ACT (T0) versus Day-30 post-ACT (T30) melanoma biopsies (TR, tumor-reactive; NTR, non-tumor-reactive).*

### Microenvironment and timing, not malignancy, drive the transcriptional state

#### Identical TCRs adopt a “tumor-reactive” program inside autoimmune islets

Holding receptor specificity constant across two organs directly tests whether TIL signatures measure cancer specificity or chronic tissue engagement. Kasmani’s NOD autoimmune diabetes cohort [24] sorted $\text{H-2K}^d$ IGRP$_{206\text{--}214}$ (`KYNKANVFL`) self-antigen tetramer-positive CD8$^+$ T cells from both inflamed pancreatic islets and spleens (Figure 6).

Among 51 sister clonotypes carrying identical paired CDR3$\alpha\beta$ sequences in both organs, 50 of 51 scored higher on mouse `TumorReactive` inside the islet than in the spleen. Across all expanded IGRP$^+$ clones (59 islet vs. 75 splenic), mouse `TumorReactive` reached AUROC 0.97 in a non-malignant autoimmune setting. Within the islet itself, comparing IGRP tetramer-positive against tetramer-negative islet clones dropped AUROC to 0.71, reflecting other autoreactive specificities in the tetramer-negative pool.

![Mouse islet versus spleen and within-islet AUROC in Kasmani NOD diabetes.](figures/mouse_auroc_kasmani.pdf)

*Figure 6. Murine signature AUROC in Kasmani’s NOD diabetes cohort comparing IGRP tetramer-positive clones in pancreatic islets versus spleen (circles) and within-islet tetramer-positive versus tetramer-negative clones (squares).*

#### Non-malignant human colon TRM and colitis activate the same TIL panels

Human mucosal tissue confirms the same principle without cancer. In Boland’s human rectal colon cohort [18], solid-tumor TIL panels separated healthy colon TRM from matched blood at 0.69–0.78 AUROC (`AIMBroad` 0.78, `NeoTCR4` 0.75, `TRTpred` 0.73, `TumorReactive` 0.69), while blood-trained `NeoTCR_PBL` inverted to 0.24. Comparing inflamed ulcerative colitis TRM against healthy colon TRM further elevated `Meng_TR30` (0.75) and `MANAscore` (0.70).

#### Resting blood resolves state rather than epitope, while recall and 16-hour stimulation shift axes

Resting blood from healthy donors sets a baseline for what gene expression alone can separate. Across 10x Genomics’ 50-dextramer Healthy Donors 1 and 2 [19] (Supplementary Figure S1), the effector-minus-naive `Differentiated` panel separated viral memory clones (Flu, EBV, CMV) from naive germline-biased MART-1 precursors at AUROCs of 0.84 and 0.94. Clones recognizing different viruses, however, share nearly identical memory states; epitope identity in resting blood requires multimer binding or sequence matching.

Perturbing peripheral blood immediately shifts which scoring axes work. In Minervina’s longitudinal SARS-CoV-2 cohort [20], a second vaccine dose raised `TumorReactive` by $+0.51$ and separated Day-7 recall from convalescence at AUROC 0.74 (`Oliveira` 0.89, `Meng_TR30` 0.88, `TRTpred` 0.84). Recent vaccination or infection can therefore cause circulating pathogen clones to mimic intratumoral exhaustion.

Conversely, in Fischer’s paired 16-hour SARS-CoV-2 Spike restimulation assay [21], responding T cells have not yet divided. A Fisher count test detected 0 of 73 persistent clones at $\text{FDR} < 0.05$, and `Proliferation` (`MKI67`, AUROC 0.51) stayed flat. Paired expression scoring instead captured 11 of 73 clones rising by $>0.5$ on effector cytokines (`Cytolytic` mean shift $+0.65$, 89% increasing; `Differentiated` $+0.48$). Across wells, rapid activation panels (`VanDerLeun_TRT` 0.69, `AIMBroad` 0.67, `TumorReactive` 0.66) led ranking.

#### Cross-species ortholog adaptation

Cross-species translation requires verifying marker expression rather than blindly mapping human gene symbols. In syngeneic MC38 murine tumors [23], only 0.11% of CD8$^+$ TILs expressed `Cxcl13`. Replacing `CXCL13` with murine `Ccl3` and `Ccl4` lifted tumor-versus-lymphoid ranking to AUROC 0.99, compared with 0.78 for clone size.

### Practical repertoire confounders: Tregs, CD4$^+$ dropout, and droplet doublets

Beyond biological context shifts, recurrent cellular and technical confounders degrade real-world TCR shortlists unless handled explicitly.

#### Intratumoral FOXP3$^+$ Treg confounding

Intratumoral FOXP3$^+$ Tregs constitutively express `TNFRSF9`, `TNFRSF4`, `TIGIT`, and `CTLA4`, causing them to dominate activation-based panels in CD4$^+$ TILs (Figure 3). In Veatch melanoma CD4$^+$ TILs [14] (28 `CD4_neo` versus 1,122 total untested clones including 476 FOXP3$^+$ Tregs), enabling Treg exclusion (`--exclude-treg`) cut shortlist Treg contamination to 0% (0/87), compared with 23% (20/87) for `Scanpy` [1], 37% (32/87) for `pyucell` [2], and 52% (45/87) for clone size, while keeping all 9/9 neoantigen-labeled CD4$^+$ clones (Figure 7). In Oh bladder CD4$^+$ TILs [17], where author-annotated `CD4IL2RAHI` Tregs exhibit partial `FOXP3` transcript dropout, pairing `FOXP3` with Treg co-marker rescue (`RTKN2`, `IL2RA`, and `IKZF2`) cut shortlist Treg contamination in half relative to `FOXP3`-only filtering—down to 11.3% (6/53), below `pyucell` (15.1%) and clone size (30.2%)—while retaining all 39/39 qualifying effector CD4$^+$ clones (86.7% effector precision). Crucially, because conventional activated CD4$^+$ effectors can transiently upregulate `IL2RA` (`CD25`), the co-marker rule requires `IL2RA` to co-occur with at least one Treg-lineage transcript (`FOXP3`, `RTKN2`, or `IKZF2`): across two independent conventional CD4$^+$ effector controls, co-marker rescue flagged 0/28 (0%) validated `CD4_neo` clones in Veatch melanoma (whereas naive `IL2RA` $\ge 0.30$ alone falsely flagged 1/28) and 0/982 (0%) acute viral LCMV `GP66` Th1/Tfh effector clones in Khatun [25].

![Intratumoral CD4+ Treg contamination in Veatch melanoma and Oh bladder TILs comparing TCRsift against Scanpy and pyucell.](figures/h2h_prioritize_cd4_treg.pdf)

*Figure 7. Intratumoral Treg contamination across matched-$K$ CD4$^+$ TIL shortlists in Veatch melanoma ($K = 87$, left) and Oh bladder cancer ($K = 53$, right). Enabling `--exclude-treg` with default `IL2RA`/`RTKN2`/`IKZF2` co-marker rescue eliminates Tregs in Veatch melanoma (0% vs. 23% `Scanpy`, 37% `pyucell`, and 52% clone size) while keeping 9/9 neoantigen-reactive clones, and holds Treg contamination to 11% in `FOXP3`-dropout Oh bladder TILs while retaining 39/39 qualifying effector clones.*

#### Coreceptor transcript dropout in sorted CD4$^+$ libraries

Single-cell RNA libraries routinely suffer severe `CD4` transcript dropout even after physical FACS purification. In Oh’s FACS-sorted bladder CD4$^+$ TIL cohort [17], 88.5% of physically sorted CD4$^+$ cells carried zero measured `CD4` UMIs. Presorted lineage rescue recovered CD3$^+$ double-zero droplets and lifted cell retention nearly ninefold (708 to 6,144 cells) without overriding observed `CD8A`/`CD8B` transcripts. In Khatun’s acute LCMV `GP66` murine CD4$^+$ cohort [25], the same rule raised retention from 9,046 to 11,413 cells.

#### Abundance-weighted chain exclusivity removes doublet bias

Combining sequence rarity ($-\text{Ppost}$) with transcriptional expression in a fixed 4-term composite (legacy PRISM) trailed dedicated TIL panels in solid tumors (mean AUROC 0.608, Figure 3) because averaging sequence rarity with gene expression diluted transcriptional signal. Decoupling chain-pairing promiscuity into a multiplicative modifier avoids that dilution only when weighted by cell abundance.

On raw 10x single-cell data, unweighted $1 / \max(k_\alpha, k_\beta)$ flagged 26–59% of expanded clones (correlating $+0.40$ with clone size in Boland [18]) because sporadic one-cell droplet doublets inflate partner counts on large clones. Abundance-weighted $\text{chain\_exclusivity} = \min(w_{\alpha\beta} / w_\alpha,\, w_{\alpha\beta} / w_\beta)$ removes the clone-size confound ($r = -0.03$), cuts single-cell TIL and TRM AUROC drops two- to fivefold, and reduces identically to $1 / \max(k_\alpha, k_\beta)$ when co-occurring pairs are equal-sized (Supplementary Methods).

### Head-to-head benchmarking against external tools

We benchmarked all six pipeline stages in one unified Python 3.11 environment against nine open-source tools—`Scanpy` [1], `pyucell` [2], `scirpy` [3], `tcrdist3` [4], `muon` / DSB [5, 6], `OLGA` [7], `soNNia` [8], `stitchr`/`thimble` [9], and `DNAChisel` [10] (exact versions in Supplementary Table S3; Supplementary Figures S2–S8).

#### Shortlist budgeting, component ablation, and external-score calibration

Single-panel tools (`Scanpy` [1] and `pyucell` [2] ranking one `NeoTCR` panel [27, 33]) focus solely on that panel’s top clones globally, whereas TCRsift combines size-matched empirical nulls, minority-subset rescue, tissue-matched tiered panels, and donor-balanced budgeting (Table 2; Supplementary Figure S2). Across both fixed budgets ($K = 25, 50, 100$) and matched qualifying slot counts, TCRsift recovered more validated tumor-reactive clones than either single-panel baseline on solid tumors. In Meng PDAC [11], TCRsift led validated recovery at every budget—13/0 (100.0%) vs. 10/0 (`Scanpy`) and 8/0 (`pyucell`) at $K = 25$; 26/2 (92.9%) vs. 20/0 and 16/1 at $K = 50$; 43/3 (93.5%) vs. 32/1 and 34/1 at $K = 100$; and 52/6 (89.7%) vs. 50/1 and 47/1 at matched $K = 150$. In Chiffelle melanoma [12], TCRsift led at $K = 50$ (7/7 vs. 4/1 and 3/1), $K = 100$ (14/11 vs. 6/4 and 6/4), and matched $K = 196$, where it outperformed both baselines on recall and precision simultaneously (27/13, 67.5% vs. 11/7, 61.1% for `Scanpy` and 14/9, 60.9% for `pyucell`). In Pulliam MCC blood [16] ($K = 9$ qualifying clones), pairing `NeoTCR_PBL`, `TRTpred`, and `MANAscore` in Tier 1 yielded 4/0 (100.0% precision, zero viral false positives) ahead of `pyucell` (3/0), while single-panel `Scanpy` reached 6/0—highlighting a modest precision-versus-recall tradeoff of multi-panel blood presets at tiny budgets.

Component ablation across Meng and Chiffelle clarifies what drives these gains (Supplementary Table S4). Removing the size-matched empirical null (reverting to a raw 90th-percentile mean cutoff) reduced validated recovery by 14 clones in Meng (52/6 $\to$ 38/2) and halved recall in Chiffelle (28/13 $\to$ 14/11 across paired clonotypes, precision 68.3% $\to$ 56.0%) as noisy tiny clones filled the budget. Disabling the minority-subset route dropped 3 heterogeneous reactive clones in Meng (52 $\to$ 49) and 7 in Chiffelle (28 $\to$ 21), while reverting to unfiltered flat backfill lowered precision on both cohorts (Meng 52/6 $\to$ 48/9; Chiffelle 28/13 $\to$ 22/18). Giving `Scanpy` and `pyucell` TCRsift’s exact per-donor slot quotas on Chiffelle lifted their recall from 11/7 and 14/9 to 20/12 (62.5%) and 20/10 (66.7%), showing that roughly half of TCRsift’s multi-patient recall advantage stems from preventing dominant donors from monopolizing slots, while the remaining gain (20 $\to$ 28 TR clones at 68.3% precision) arises from size-matched empirical nulls, minority-subset rescue, and Tier-1 multi-panel scoring.

The same statistical guardrails transfer directly to external classifiers imported via `--external-scores`. Routing external per-cell `Scanpy NeoTCR8` scores through TCRsift’s empirical-null calibration and donor round-robin on Chiffelle tripled validated recovery at matched $K = 64$ (4/2 raw pooled $\to$ 12/7 calibrated). Likewise, routing external `pyucell NeoTCR4` scores through TCRsift with `--exclude-treg` on Veatch CD4$^+$ TILs ($K = 48$) eliminated Treg contamination (16/48 = 33.3% $\to$ 0/48 = 0.0%) while increasing validated `CD4_neo` recovery (4 $\to$ 5). Across realistic dataset sizes, TCRsift’s 2,000-draw empirical-null engine (10 signatures, single CPU core) ran in 40.0 s (88 MB peak heap) on Chiffelle (12,017 cells), 48.3 s on Meng (14,396 cells), and 46.3 s (40 MB peak heap) on a 100,000-cell 10-donor repertoire, scaling sublinearly with total cells because Monte Carlo nulls are drawn per distinct clone size rather than per cell.

**Table 2.** Head-to-head shortlist recovery comparing TCRsift’s context presets against single-panel `NeoTCR` ranking in `Scanpy` and `pyucell` at both fixed ($K = 50$) and matched qualifying shortlist budgets ($K$).

| Study and shortlist budget | TCRsift (context preset) | Scanpy (`NeoTCR`) | pyucell (`NeoTCR`) |
| --- | --- | --- | --- |
| Meng pancreas [11], fixed $K = 50$ | 26 / 2 (92.9%) | 20 / 0 (100.0%) | 16 / 1 (94.1%) |
| Meng pancreas [11], matched $K = 150$ | 52 / 6 (89.7%) | 50 / 1 (98.0%) | 47 / 1 (97.9%) |
| Chiffelle melanoma [12], fixed $K = 50$ | 7 / 7 (50.0%) | 4 / 1 (80.0%) | 3 / 1 (75.0%) |
| Chiffelle melanoma [12], matched $K = 196$ | 27 / 13 (67.5%) | 11 / 7 (61.1%) | 14 / 9 (60.9%) |
| Pulliam MCC blood [16], matched $K = 9$ | 4 / 0 (100.0%) | 6 / 0 (100.0%) | 3 / 0 (100.0%) |

*Entries report labeled positives / labeled negatives (tested shortlist precision). Untested clones filling remaining slots lie outside both counts.*

#### Database holdout, exact matching, and native TCRdist

Benchmarking database annotation requires holding out each query study’s own records from VDJdb [34]. In Kasmani [24], because the original study contributes 780 murine rows to VDJdb, querying unmodified VDJdb gave 91.4% $\beta$-only recall that fell to 0% once the study’s own entries were removed.

Under strict study holdout, exact paired matching agreed identically with `scirpy` [3] on both Minervina (35/38 cognate matches among 4,212 clones [20]) and 10x Donor 1 (56/56 among 246 clones [19]; Supplementary Figure S3). At paired TCRdist radius $r \le 48$, TCRsift’s zero-dependency native TCRdist implementation recovered 567 cognate Minervina clones (93.3% precision) in 14.4 s, compared with 557 clones (93.5%) in 182.7 s for `tcrdist3` [4]—a 12.7$\times$ speedup without C++ or `parasail` dependencies.

#### Clonal multimer calling and sequence publicness

Requiring within-clone concordance ($\ge 2$ specific cells, $\ge 50\%$ agreement) cut false calls to sticky CMV `KLGGALQAK` dextramers [19] from 837 (10x per-cell threshold) and 369 (`muon` DSB [5, 6]) down to 31, with 0 HIV Gag false positives versus 16 for `muon` DSB (Supplementary Figure S4). Among called clones with independent paired VDJdb hits, TCRsift achieved 109/109 (100%) cognate agreement versus 101/103 (98.1%) for `muon` DSB (Supplementary Figure S5).

For cross-donor $\beta$-chain sharing, TCRsift’s bundled k-mer `Ppost` matched `OLGA` [7] and `soNNia` [8] in accuracy while running 400–1,300$\times$ faster (Supplementary Figure S6): AUROC 0.739 in human ($n = 1{,}500$; 0.04 s) versus 0.744 for `OLGA` (16.6 s) and 0.740 for `soNNia` (53.8 s), and 0.613 in mouse ($n = 1{,}781$; 0.04 s) versus 0.617 (11.5 s) and 0.583 (39.9 s).

#### Construct assembly and focal codon optimization

Across intact human clones (Minervina [20], $n = 46$), 5$'$-truncated human clones (Fischer [21], $n = 160$), and murine clones (Bhatt MC38 [23] and Khatun [25], $n = 101$), TCRsift’s germline-assisted construct assembler returned complete in-frame constructs for 100% of clones (46/46, 160/160, and 101/101), preserving donor V(D)J polymorphisms in 9/46 Minervina and 92/160 Fischer clones. Under identical inputs, `stitchr`/`thimble` [9] completed 46/46 intact human, 135/160 truncated human (0 polymorphisms preserved), and 78/101 murine clones (Supplementary Figure S7). Focal codon optimization cleared 46/46 restriction, homopolymer, repeat (max 13 bp vs. 19 bp), and GC hazards identically to `DNAChisel` [10] while preserving 97.8% of native donor codons versus 46.2% (Supplementary Figure S8).

## Discussion

### Matching scoring axes to biological context

Running one calibrated framework across 15 public datasets [11–25] shows that no single TCR scoring rule works across all tissues, sorting gates, and timepoints. Because “tumor-reactive” signatures report chronic tissue-localized or actively recalled TCR engagement rather than malignancy per se, reliable candidate selection requires matching the scoring axis and guardrails to the biological regime (Table 3).

**Table 3.** Context-to-axis decision guide for single-cell TCR prioritization across biological and experimental regimes.

| Experimental regime | Best-performing axis | Primary failure mode to guard against |
| --- | --- | --- |
| Unsorted solid-tumor TILs (CD8$^+$) | Exhaustion/TRM-selective (`TRTpred`, `NeoTCR4`, `TumorReactive`, `MANAscore`) | Clone size ranks viral/bystander expansions higher (AUROC 0.34–0.49); memory-heavy panels (`Meng_TR30`, `NeoTCR8`) leak into blood memory. |
| PD-1$^+$ pre-sorted or unlabeled oncovirus TILs | Clone size + TCR activation (`AIM`, `AIMBroad`, `AcuteActivation`) | Exhaustion variance is pre-compressed by gating or unlabeled reactive neighbors; circulating effector panels invert (0.34–0.39). |
| Intratumoral CD4$^+$ TILs | TIL / AIM panels + `--exclude-treg` + `pre_sorted=CD4` | FOXP3$^+$ Tregs dominate `AIM`/`AIMBroad` (0.82–0.84) without exclusion; up to 88.5% `CD4` transcript dropout discards true cells without presorted rescue. |
| Active cancer blood & acute vaccine recall | `NeoTCR_PBL`, `MANAscore`, `NeoTCR4`, `TRTpred` | Recent vaccination or infection phenocopies cancer blood ($r = 0.71$–$0.80$ with solid TILs); audit against held-out VDJdb/TCRdist pathogen matches. |
| Steady-state resting healthy blood | `Differentiated` / `AntigenExperienced` + multimer or `tcrsift.tcrdist` | Gene expression resolves differentiation state (0.84–0.94), not epitope identity across shared viral memory pools. |
| Short-term (16 h) paired restimulation | Paired effector / `AIM` score delta (`Cytolytic`, `AIMBroad`, `VanDerLeun_TRT`) | Clones have not yet divided; count-based Fisher tests miss responding clones (0/73) and `MKI67` stays at chance (0.51). |
| Hematologic bone marrow (MM / AML) | Latent-effector classifiers (e.g., Kehl et al. `TFiT` [38]) via `--external-scores` | Bone marrow tumor-reactive T cells do not adopt canonical `CXCL13`/`ENTPD1`/PD-1 solid-tumor exhaustion. |

### Bone marrow latent effectors confirm tissue-specific programs

External evidence from hematologic malignancies reinforces this tissue-specific model. In multiple myeloma and acute myeloid leukemia bone marrow, Kehl et al. (2026) [38] integrated single-cell TCR profiling, HLA immunopeptidomics, and functional screening. Unlike solid-tumor TILs, bone marrow tumor-reactive T cells did not adopt canonical `CXCL13`/`ENTPD1`/PD-1 exhaustion. Instead, they maintained an activatable “latent effector” program—captured by their `TFiT` classifier—that outperformed solid-tumor exhaustion panels in bone marrow and predicted response to immunotherapy (such as bispecific antibodies) rather than chemotherapy. Together with our solid-tumor, TRM, islet, and blood benchmarks, this confirms why TCRsift relies on modular, tissue-matched scoring panels rather than one universal exhaustion score.

### Related work and methodological comparison

TCRsift sits at the intersection of exploratory repertoire toolkits, sequence-specificity predictors, single-model tumor-reactivity classifiers, and standalone sequence-engineering utilities, with distinct design goals from each.

Single-cell repertoire frameworks such as `scirpy` [3], `scRepertoire` [39], `Dandelion` [40], and `STARTRAC` [41] focus on exploratory characterization—quantifying clonal expansion, sharing, diversity, cross-compartment migration, or V(D)J-informed developmental trajectories. TCRsift emits standard repertoire diversity summaries (`repertoire_summary.csv`: Shannon entropy, clonality, Gini, inverse Simpson, and D50 via `summarize_repertoire`) and TCRdist convergence clustering (`cluster_tcr_motifs`) out of the box, while focusing primarily on the downstream statistical decision problem under a finite cloning budget: deciding which specific clonotypes clear size-matched empirical nulls across clone-mean and minority-subset routes, rescuing FACS-sorted CD4$^+$ cells lost to transcript dropout, excluding intratumoral Tregs, deflating doublet-induced chain promiscuity, and allocating synthesis slots fairly across donors and panels.

Sequence-driven and joint-embedding methods—including `GLIPH2` [44], `tcrdist3` [4], `CoNGA` [42], `TESSA` [43], and deep TCR–epitope predictors such as `MixTCRpred` [45]—extract specificity structure from receptor sequence similarity or supervised peptide–MHC training pairs. Those methods are particularly powerful for public viral repertoires, invariant populations (such as MAIT cells), or curated HLA–epitope pairs, whereas private tumor neoantigens rarely recur across donors or appear in reference databases. TCRsift therefore prioritizes candidates antigen-agnostically from within-stratum expression or paired restimulation shifts, while integrating zero-dependency native TCRdist, study-held-out `VDJdb` / `IEDB` / `CEDAR` lookup [34–36], and fast k-mer `Ppost` scoring (at `OLGA` [7] and `soNNia` [8] accuracy) as bystander and publicness audits.

Published tumor-reactivity signatures (`NeoTCR8`/`NeoTCR4` [27], `NeoTCR_PBL` [33], `MANAscore` [28], `Oliveira` [31], `Hanada` [32], `Meng_TR30` [11]) and machine-learning classifiers (`TRTpred` [26], `PredicTCR` [46], and bone-marrow `TFiT` [38]) focus primarily on learning optimal per-cell or per-clone scoring weights from validated cohorts. Our cross-cohort evaluation shows that scoring weights alone do not generalize unchanged across resting blood, recent vaccination, PD-1$^+$ pre-sorting, post-ACT inflammation, non-malignant TRM, or bone marrow. Rather than competing with individual classifiers, TCRsift provides a modular, transparent framework in which context-matched panels—or external per-cell/per-clone ML probabilities from models such as `TRTpred`, `PredicTCR`, or `TFiT` imported via `--external-scores`—feed directly into Tier-1 size-calibrated qualification, Treg/chain-exclusivity guardrails, and round-robin budgeting.

Finally, for multimodal multimer calling and wet-lab construct engineering, droplet-level denoisers such as `muon` / DSB [5, 6] and `ICON` [47] normalize single-cell dextramer backgrounds, whereas TCRsift layers within-clone concordance ($\ge 2$ positive cells, $\ge 50\%$ agreement) to eliminate sticky-dextramer false positives while preserving 100% held-out cognate precision. Downstream, unlike `stitchr`/`thimble` [9] (which reconstructs coding sequences from IMGT `*01` germline alleles) and global sequence optimizers such as `DNAChisel` [10], TCRsift assembles full-length $\beta$–T2A–$\alpha$ constructs directly from native V(D)J contigs—preserving donor polymorphisms and native leaders while falling back to IMGT only for 5$'$-truncated ends—and applies focal codon edits that clear synthesis hazards while retaining 97.8% of native donor codons.

### Denominators, circularity, and scope

Tested non-reactive clones, heterologous viral controls, and unlabeled backgrounds are distinct denominators that cannot be pooled naively (Figure 2). Circularity must be audited explicitly—both in gene selection (`MANAscore` [28] derived on Caushi [13]) and in database lookups (Kasmani’s 91.4% $\to$ 0% VDJdb drop on holdout [24, 34]).

Computational prioritization narrows a screening funnel; epitope specificity, HLA restriction, and functional receptor expression always require wet-lab testing. As single-cell immunology expands toward multimodal surface-protein panels, spatial transcriptomics with paired V(D)J capture, and longitudinal clinical biopsies, separating tissue-context scoring from size-calibrated selection, doublet-resistant pairing checks, and native-sequence construct assembly provides a reproducible foundation that can incorporate new organ-specific signatures without rebuilding downstream cloning pipelines.

## Methods

### Barcode joining, droplet QC, and lineage inference

TCRsift joins gene-expression and V(D)J libraries by exact cell barcode within each sample. If suffix mismatches yield zero exact hits, it falls back to barcode prefixes while discarding ambiguous matches. Within each cell, productive alpha (`TRA`) and beta (`TRB`) contigs are ranked by UMI support to pick primary chains; because 10–20% of human T cells express two productive $\alpha$ chains, secondary productive chains are retained as explicit audit columns (`multi_chain`, secondary CDR3/V/J calls) and in partial-chain attribution (`tcrsift.attribution`) rather than silently discarded. Identical paired primary CDR3$\alpha\beta$ amino-acid sequences within a donor define a clonotype, and a clone’s frequency is its retained cell count divided by all retained cells in its `(donor, sample, lineage)` stratum.

Cells are filtered using context-specific bounds (Table 4). Ex vivo tissue and blood use a 0–8% mitochondrial transcript window, while expansion cultures add a 2% floor to exclude stripped nuclei. Lineage assignment compares raw `CD4` counts to summed `CD8A + CD8B` counts after adding a pseudocount of one: a ratio above 3 yields a *Confident* call, and a single detected coreceptor yields a *Likely* call. When libraries were physically FACS-sorted (`pre_sorted` metadata), TCRsift rescues CD3$^+$ double-zero droplets into the sorted lineage while still honoring any observed opposing coreceptor transcript.

**Table 4.** Documented ex vivo droplet quality-control and lineage-calling defaults.

| Measurement | Documented ex vivo defaults |
| --- | --- |
| Library complexity | 250–15,000 detected genes and 500–100,000 total UMIs per cell. |
| Mitochondrial transcripts | At most 8% of counts (expansion cultures add a 2% lower bound). |
| T cell and receptor evidence | At least 3 summed `CD3D + CD3E + CD3G` UMIs, canonical paired $\alpha/\beta$ CDR3s, and $\ge 2$ UMIs per primary chain. |
| CD4 or CD8 lineage | (+1) pseudocount coreceptor ratio $> 3$ for *Confident*; single coreceptor for *Likely*; optional presorted rescue. |

### Within-stratum normalization and signature scoring

Counts are normalized to 10,000 per cell (`CP10K`) and $\log(1 + x)$-transformed, with automatic HGNC/MGI synonym, Ensembl ID, and duplicate-symbol resolution (`tcrsift.genes`). TCR/Ig V(D)J/C segment transcripts are stripped prior to scoring to prevent receptor-mRNA leakage. All scoring runs strictly within each `(donor, sample, lineage)` stratum so batch or donor shifts cannot distort ranks.

TCRsift implements signed z-score panels (`zscore`), the weighted z-score `MANAscore` proxy [28], and expression-binned control-gene subtraction (`geneset_enrichment`) under one registry (`tcrsift.signature_methods`; exact gene lists and equations in Supplementary Table S2 and Supplementary Methods). Signed z-score panels cover TCRsift’s core state signatures (`TumorReactive`, `AcuteActivation`, `AIM`, `AIMBroad`, `Differentiated`, `AntigenExperienced`, `Cytolytic`, `CirculatingMemory`, `Proliferation`) alongside compact or signed published signatures (`TRTpred` [26], `VanDerLeun_TRT` [30], `Oliveira_TumorSpecific` [31], `Hanada_CD8` [32], `Duhen_CD39_CD103` [29]). The `MANAscore` proxy computes $(z_{\text{CXCL13}} + z_{\text{ENTPD1}} - z_{\text{IL7R}})/\sqrt{3}$, and `geneset_enrichment` scores larger positive-only published modules (`NeoTCR8` [27], `NeoTCR4` [27], `NeoTCR_PBL` [33], `Meng_TR30` [11]). Raw UMI counts remain available for marker and Treg audits (`--exclude-treg`), which combine `FOXP3` positivity with `RTKN2` and `IL2RA` co-expression (`FOXP3`/`RTKN2`/`IKZF2`) to rescue `FOXP3`-dropout Tregs (opt-out via `--no-treg-comarker-rescue`). External per-cell or per-clone classifier outputs (e.g., `TFiT` [38] or `PredicTCR` [46]) can be attached via `--external-scores` and `--external-score-cols` to enter Tier-1 size-matched calibration directly.

### Empirical nulls, subset evidence, chain exclusivity, and budgeting

The sampling variance of a clone’s mean score scales as $1/n$, so raw clone-mean cutoffs systematically favor tiny clones. TCRsift removes this bias by constructing a size-specific empirical null for every clone size $n$ within each `(donor, sample, lineage)` stratum (Supplementary Figures S9 and S10): when at most 2,000 distinct $n$-cell subsets exist, it enumerates all of them exactly; otherwise it draws 2,000 random $n$-cell groups without replacement. A clone qualifies via the **mean evidence route** when its mean strictly exceeds the 99th percentile of its size-matched null, its within-stratum clone-mean percentile rank is $\ge 0.90$, and the stratum has nonzero variance.

Because cells sharing one TCR often span multiple activation states, TCRsift pairs the mean route with a **subset evidence route** (Supplementary Figures S11 and S12). Cells scoring strictly above the stratum’s 90th percentile are called *high cells*, and a one-sided hypergeometric tail tests how often a random $n$-cell draw from the same stratum would contain at least $k$ high cells. By default, a clone qualifies with $\ge 5$ high cells, hypergeometric tail $P \le 0.01$, and subset-evidence percentile $\ge 0.90$. Clones with $n < 5$ cells therefore qualify exclusively via the size-matched mean route, while strata with zero signature variance or fewer than two distinct clones are safely skipped from mean-route qualification rather than emitting spurious rank ties; passing either route qualifies larger clones.

Ex vivo selection ordinarily requires $\ge 2$ retained cells per clone, peak frequency $\ge 0.1\%$, and qualification on at least one enabled signature. Before ranking each queue, TCRsift applies a zero-parameter **abundance-weighted chain-exclusivity modifier**:

$$\text{chain\_exclusivity} = \min\!\left(\frac{w_{\alpha\beta}}{w_\alpha},\;\frac{w_{\alpha\beta}}{w_\beta}\right)$$

where $w_{\alpha\beta}$ is the clone’s cell count and $w_\alpha, w_\beta$ are total donor cells carrying its CDR3$\alpha$ or CDR3$\beta$ across all partners before gating. Unique $\alpha\beta$ pairs keep $\text{chain\_exclusivity} = 1.0$, while promiscuous chains are smoothly deflated without penalizing expanded clones for sporadic one-cell doublets (opt-out via `--no-prism-deflate`). To allocate a finite synthesis budget (default 200 slots) without letting one donor or general panel dominate, TCRsift cycles across active `(signature, route, sample, lineage)` queues via **priority-tiered round-robin scheduling** (Supplementary Figures S13 and S14), filling Tier-1 disease-focused panels (e.g., `TumorReactive`, `MANAscore`, `NeoTCR8`/`NeoTCR4`, `TRTpred`, plus any attached external classifier scores in `solid-tumor`; `NeoTCR_PBL`, `TRTpred`, and `MANAscore` in `blood-tumor`) before tissue-matched Tier-2 activation backfill (`AIM`, `AcuteActivation`, `Proliferation`), while keeping general memory panels scored in `all_scored_clones.csv` for audit. Each run also emits per-stratum diversity statistics (`repertoire_summary.csv` via `summarize_repertoire`, alongside zero-dependency TCRdist motif clustering via `cluster_tcr_motifs`) and attaches audit columns for Treg marker fractions, neutral-PBMC k-mer `Ppost`, paired VDJdb [34] / IEDB [35] / CEDAR [36] and native `tcrsift.tcrdist` matches, and clonal multimer concordance.

### Culture contrasts, construct assembly, and benchmark evaluation

For assays with direct experimental contrasts, multi-peptide expansion cultures (`tcrsift filter`) combine nested abundance tiers or 1D logistic FDR thresholds with single-culture exclusivity, while short paired restimulation (`score_stimulation_response`) joins Benjamini–Hochberg Fisher count enrichment with within-clone activation-score deltas. Finally, `tcrsift assemble` builds synthesis-ready full-length $\beta$–T2A–$\alpha$ coding sequences directly from V(D)J contigs, preserving native signal peptides and donor V(D)J polymorphisms, reconstructing 5$'$-truncated contigs against cached IMGT human or mouse references [37], checking constant-region alleles, and clearing synthesis hazards via focal codon optimization.

All 15 public single-cell cohorts [11–25] were registered in one `datacache`-backed catalog (`benchmarks/cohorts.py`; Supplementary Table S1) and evaluated on a single codebase (`TCRsift v3.46.0`; `vdjdb-2026-11-06` [34]; IMGT germline references [37]). Unless contrasting two physical compartments within the same donor/round (Kasmani islet vs. spleen [24], Boland colon vs. PBMC [18], MC38 tumor vs. lymphoid [23]), cells were normalized and scored strictly within `(donor, sample, lineage)` strata before clone-level aggregation. Clone-level discrimination was summarized by AUROC with 1,000-replicate bootstrap 95% confidence intervals. For database annotation benchmarks, all entries matching each query study’s PMID or accession were removed from VDJdb prior to indexing. All nine external comparators [1–10] were executed in one isolated Python 3.11 environment (Supplementary Methods; Supplementary Table S3).

## Declarations

### Data and code availability

TCRsift (`v3.46.0`) is open-source software released under the Apache-2.0 license at [https://github.com/pirl-unc/tcrsift](https://github.com/pirl-unc/tcrsift) and installable from PyPI (`pip install tcrsift`). All 15 validation datasets are publicly accessible through NCBI GEO, Zenodo, and 10x Genomics under the accessions listed in Supplementary Table S1. End-to-end benchmark scripts, comparator setup, and figure generators are included in the repository (`benchmarks/` and `scripts/figures/`).

### Ethics statement

All analyses reported in this manuscript and its Supplementary Information are secondary reanalyses of publicly available, de-identified human and murine single-cell sequencing datasets published under their original institutional review board and animal care approvals [11–25]. No new human subjects or animals were enrolled for the benchmarks reported here.

### Funding

This work was supported by the Jaime Leandro Foundation.

### Author contributions

A.R. conceived the framework, designed and implemented TCRsift, ran the harmonized public benchmarks, and wrote the manuscript. S.B. contributed to software requirements, biological validation analysis, and manuscript review. B.G.V. supervised the translational immunology design and reviewed and edited the manuscript.

### Competing interests

A.R. and B.G.V. are co-founders and equity holders in Pathfinder Oncology and Exergy Bio. S.B. declares no competing interests.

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
11. Meng, Z. et al. Transcriptome-based identification of tumor-reactive and bystander CD8$^+$ T cell receptor clonotypes in human pancreatic cancer. *Sci. Transl. Med.* 15, eadh9562 (2023). `GSE254250` · [10.1126/scitranslmed.adh9562](https://doi.org/10.1126/scitranslmed.adh9562)
12. Chiffelle, J. et al. Tumor-reactive T cell clonotype dynamics underlying clinical response to TIL therapy in melanoma. *Immunity* 57, 2466–2482 (2024). `GSE222448` · [10.1016/j.immuni.2024.08.014](https://doi.org/10.1016/j.immuni.2024.08.014)
13. Caushi, J. X. et al. Transcriptional programs of neoantigen-specific TIL in anti-PD-1-treated lung cancers. *Nature* 596, 126–132 (2021). `GSE176021` · [10.1038/s41586-021-03752-4](https://doi.org/10.1038/s41586-021-03752-4)
14. Veatch, J. R. et al. Neoantigen-specific CD4$^+$ T cells in human melanoma have diverse differentiation states and correlate with CD8$^+$ T cell, macrophage, and B cell function. *Cancer Cell* 40, 393–409 (2022). `GSE198265` · [10.1016/j.ccell.2022.03.006](https://doi.org/10.1016/j.ccell.2022.03.006)
15. Eberhardt, C. S. et al. Functional HPV-specific PD-1$^+$ stem-like CD8 T cells in head and neck cancer. *Nature* 597, 279–284 (2021). `GSE180268` · [10.1038/s41586-021-03862-z](https://doi.org/10.1038/s41586-021-03862-z)
16. Pulliam, T. et al. Circulating cancer-specific CD8 T cell frequency is associated with response to PD-1 blockade in Merkel cell carcinoma. *Cell Rep. Med.* 5, 101412 (2024). `GSE227708` · [10.1016/j.xcrm.2024.101412](https://doi.org/10.1016/j.xcrm.2024.101412)
17. Oh, D. Y. et al. Intratumoral CD4$^+$ T cells mediate anti-tumor cytotoxicity in human bladder cancer. *Cell* 181, 1612–1625 (2020). `GSE149652` · [10.1016/j.cell.2020.05.017](https://doi.org/10.1016/j.cell.2020.05.017)
18. Boland, B. S. et al. Heterogeneity and clonal relationships of adaptive immune cells in ulcerative colitis revealed by single-cell analyses. *Sci. Immunol.* 5, eabb4432 (2020). `GSE125527` · [10.1126/sciimmunol.abb4432](https://doi.org/10.1126/sciimmunol.abb4432)
19. 10x Genomics. CD8$^+$ T cells of Healthy Donors 1 and 2 with 50 dCODE MHC-I dextramers (2019). [10x Genomics Datasets](https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-1-1-standard-3-0-2)
20. Minervina, A. A. et al. SARS-CoV-2 antigen exposure history shapes phenotypes and specificity of memory CD8$^+$ T cells. *Nat. Immunol.* 23, 781–790 (2022). `Zenodo:6232103` · [10.1038/s41590-022-01184-4](https://doi.org/10.1038/s41590-022-01184-4)
21. Fischer, D. S. et al. Single-cell RNA sequencing reveals ex vivo signatures of SARS-CoV-2-reactive T cells through “reverse phenotyping”. *Nat. Commun.* 12, 4515 (2021). `GSE171037` · [10.1038/s41467-021-25548-w](https://doi.org/10.1038/s41467-021-25548-w)
22. Ramaswamy, A. et al. Immune dysregulation and autoreactivity correlate with disease severity in SARS-CoV-2-associated multisystem inflammatory syndrome in children. *Immunity* 54, 1083–1095 (2021). `GSE166489` · [10.1016/j.immuni.2021.04.003](https://doi.org/10.1016/j.immuni.2021.04.003)
23. Bhatt, D. et al. STARTRAC analyses of scRNAseq data from tumor models reveal T cell dynamics and therapeutic targets. *J. Exp. Med.* 218, e20201329 (2021). `GSE168944` · [10.1084/jem.20201329](https://doi.org/10.1084/jem.20201329)
24. Kasmani, M. Y. et al. Autoreactive CD8 T cells in NOD mice exhibit phenotypic heterogeneity but restricted TCR diversity. *Life Sci. Alliance* 5, e202201503 (2022). `GSE200608` · [10.26508/lsa.202201503](https://doi.org/10.26508/lsa.202201503)
25. Khatun, A. et al. Single-cell lineage mapping of a diverse virus-specific naive CD4 T cell repertoire. *J. Exp. Med.* 218, e20200650 (2021). `GSE158896` · [10.1084/jem.20200650](https://doi.org/10.1084/jem.20200650)
26. Pétremand, R. et al. Identification of clinically relevant T cell receptors for personalized T cell therapy using combinatorial algorithms. *Nat. Biotechnol.* 43, 557–565 (2025). [10.1038/s41587-024-02232-0](https://doi.org/10.1038/s41587-024-02232-0)
27. Lowery, F. J. et al. Molecular signatures of antitumor neoantigen-reactive T cells from metastatic human cancers. *Science* 375, 877–884 (2022). [10.1126/science.abl5447](https://doi.org/10.1126/science.abl5447)
28. Zeng, Z. et al. A minimal gene set characterizes TIL specific for diverse tumor antigens across different cancer types. *Nat. Commun.* 16, 1280 (2025). [10.1038/s41467-024-55059-3](https://doi.org/10.1038/s41467-024-55059-3)
29. Duhen, T. et al. Co-expression of CD39 and CD103 identifies tumor-reactive CD8 T cells in human solid tumors. *Nat. Commun.* 9, 2724 (2018). [10.1038/s41467-018-05072-0](https://doi.org/10.1038/s41467-018-05072-0)
30. van der Leun, A. M., Thommen, D. S. & Schumacher, T. N. CD8$^+$ T cell states in human cancer: insights from single-cell analysis. *Nat. Rev. Cancer* 20, 218–232 (2020). [10.1038/s41568-019-0235-4](https://doi.org/10.1038/s41568-019-0235-4)
31. Oliveira, G. et al. Phenotype, specificity and avidity of antitumour CD8$^+$ T cells in melanoma. *Nature* 596, 119–125 (2021). [10.1038/s41586-021-03704-y](https://doi.org/10.1038/s41586-021-03704-y)
32. Hanada, K. I. et al. A phenotypic signature that identifies neoantigen-reactive T cells in fresh human lung cancers. *Cancer Cell* 40, 479–493 (2022). [10.1016/j.ccell.2022.03.012](https://doi.org/10.1016/j.ccell.2022.03.012)
33. Yossef, R. et al. Phenotypic signatures of circulating neoantigen-reactive CD8$^+$ T cells in patients with metastatic cancers. *Cancer Cell* 41, 2154–2165 (2023). [10.1016/j.ccell.2023.11.005](https://doi.org/10.1016/j.ccell.2023.11.005)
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

### Harmonized benchmark software and reference snapshot

Every public benchmark suite, AUROC heatmap, and head-to-head comparison in the main manuscript was generated on one unified codebase (`TCRsift v3.46.0`) using:

- **VDJdb** (`vdjdb-2026-11-06` [34]): 280,894 total TRB rows (200,180 paired $\alpha\beta$ entries) and 14,008 *Mus musculus* TRB rows (9,647 paired $\alpha\beta$ entries).
- **IMGT germline references** [37]: human (`TRAV`, `TRBV`, `TRAJ`, `TRBJ`) and mouse (`Mus_musculus` V, J, and `L-PART1+L-PART2` leaders).
- **IEDB** [35] and **CEDAR** [36] public receptor tables cached via `tcrsift data download`.
- **Harmonized `datacache` store** (`benchmarks/cohorts.py`): registers all 15 public cohorts and writes `cohorts.csv`, `cohorts_manifest.json`, `signature_aurocs.csv`, `labelled_clones.csv.gz`, and SQLite `tcrsift_benchmarks.db`. Full execution runs via `python benchmarks/run_all.py --bench-env /tmp/tcrsift-bench-env --figures`.

### Mathematical definitions of scoring families and chain exclusivity

Within each `(donor, sample, lineage)` stratum, raw UMI counts are scaled to `CP10K` and $\log(1 + x)$-transformed. Let $z_g(c)$ denote the within-stratum z-score of gene $g$ in cell $c$ (genes with zero variance are omitted, and TCR/Ig V(D)J/C segment transcripts are stripped prior to scoring):

- **Signed z-score (`zscore`):**
  $$S(c) = \frac{1}{|G_{\text{up}}|}\sum_{g \in G_{\text{up}}} z_g(c) - \frac{1}{|G_{\text{down}}|}\sum_{g \in G_{\text{down}}} z_g(c)$$
  (omitting the second term when $G_{\text{down}} = \emptyset$).
- **Weighted z-score (`weighted_z`, `MANAscore` proxy [28]):**
  $$S(c) = \frac{z_{\text{CXCL13}}(c) + z_{\text{ENTPD1}}(c) - z_{\text{IL7R}}(c)}{\sqrt{3}}$$
- **Control-subtracted module enrichment (`geneset_enrichment`):** `Scanpy`-style expression-binned control subtraction (`sc.tl.score_genes`) across 25 expression bins with 50 control genes per bin for `NeoTCR8`, `NeoTCR4`, `NeoTCR_PBL`, and `Meng_TR30`.
- **Legacy 4-term PRISM (`PRISM_legacy_4term` in Figure 3):** Equal-weight average within-stratum percentile rank across four terms: low $\alpha$-chain post-selection probability ($-\text{Ppost}_\alpha$), low $\beta$-chain post-selection probability ($-\text{Ppost}_\beta$), high `AcuteActivation`, and high `Differentiated`. `Sequence rarity` (`PRISM_ppost_only`) averages only $-\text{Ppost}_\alpha$ and $-\text{Ppost}_\beta$.
- **Abundance-weighted chain exclusivity:** For paired clonotype $(\alpha, \beta)$ with cell count $w_{\alpha\beta}$ inside a donor, let $w_\alpha = \sum_{\beta'} w_{\alpha,\beta'}$ and $w_\beta = \sum_{\alpha'} w_{\alpha',\beta}$ be total donor cell counts carrying CDR3$\alpha$ or CDR3$\beta$ across all partner chains before gating. Then
  $$\text{chain\_exclusivity}(\alpha,\beta) = \min\!\left(\frac{w_{\alpha\beta}}{w_\alpha},\;\frac{w_{\alpha\beta}}{w_\beta}\right) \in (0, 1].$$
  When a clone is paired exclusively ($w_{\alpha\beta} = w_\alpha = w_\beta$), $\text{chain\_exclusivity} = 1.0$. When $k$ equal-sized clones share a promiscuous chain, $\text{chain\_exclusivity} = 1/k$, matching unweighted $1/\max(k_\alpha, k_\beta)$ while remaining immune to 1-cell droplet doublets on expanded clones.

### Database holdout and head-to-head comparator protocol

To prevent circular self-retrieval during VDJdb benchmarking, all records linked to the query study’s PMID or accession (`PMID:35667687` for Kasmani [24], `PMID:35383307` for Minervina [20], and 10x Genomics Healthy Donor entries [19]) are stripped from VDJdb prior to building the query index. All nine external tools were installed in a single isolated Python 3.11 environment (`benchmarks/setup_bench_env.sh`; Supplementary Table S3) and invoked on identical preprocessed inputs via `benchmarks/head_to_head/run.py --stage all`.

## Supplementary Tables

**Table S1.** Complete catalog of the 15 harmonized public single-cell validation cohorts evaluated in this study.

| Cohort | Accession / PMID | Species & lineage | Regime & labeling assay | Positive vs. negative comparator |
| --- | --- | --- | --- | --- |
| Meng PDAC [11] | `GSE254250` / 37967201 | Human CD8$^+$ TIL | Solid TIL (Functional TCR) | Autologous TR ($n=94$) vs. tested NTR ($n=55$) |
| Chiffelle Melanoma [12] | `GSE222448` / 39321802 | Human CD8$^+$ TIL | Solid TIL & T0/T30 ACT (Functional TCR) | Autologous TR ($n=72$) vs. tested NTR ($n=94$) |
| Caushi NSCLC [13] | `GSE176021` / 34290408 | Human CD8$^+$ TIL | Solid TIL (Functional TCR; MANAscore origin) | MANAFEST neoantigen ($n=18$) vs. viral ($n=13$) |
| Veatch Melanoma [14] | `GSE198265` / 35413271 | Human CD4$^+$ TIL | Solid TIL (Functional TCR; 397-gene panel) | Cloned neoantigen CD4$^+$ vs. self/untested & Tregs |
| Eberhardt HNSCC [15] | `GSE180268` / 34471285 | Human PD-1$^+$ CD8$^+$ TIL | Oncovirus TIL (pMHC multimer) | HPV16 E2 Tet$^+$ ($n=56$) vs. unlabeled PD-1$^+$ ($n=710$) |
| Pulliam MCC [16] | `GSE227708` / 38340723 | Human CD8$^+$ TIL & blood | Oncovirus TIL & active blood (pMHC multimer) | MCPyV multimer$^+$ vs. unlabeled TIL or viral blood |
| Oh Bladder [17] | `GSE149652` / 32497499 | Human sorted CD4$^+$ TIL | CD4 Treg control (State / tissue; 88.5% CD4 dropout) | Author Treg vs. cytotoxic/CXCL13 effector CD4$^+$ |
| Boland Colon [18] | `GSE125527` / 32948673 | Human CD8$^+$ TRM & PBMC | Non-tumor TRM & UC (State / tissue) | Colon TRM vs. matched blood; UC vs. healthy TRM |
| 10x Healthy Blood [19] | `10x-Donors-1-2` | Human resting CD8$^+$ PBMC | Resting blood (pMHC multimer; VDJdb holdout) | Flu/EBV/CMV memory vs. naive MART-1 dextramer$^+$ |
| Minervina COVID [20] | `Zenodo:6232103` / 35383307 | Human CD8$^+$ PBMC | Acute vaccine recall (pMHC multimer; VDJdb holdout) | Post-dose-2 Day-7 vs. convalescent dextramer$^+$ |
| Fischer COVID [21] | `GSE171037` / 34301934 | Human CD4$^+$/CD8$^+$ PBMC | 16 h paired restimulation (Ex vivo restim.) | 16 h Spike-stimulated vs. paired unstimulated well |
| Ramaswamy MIS-C [22] | `GSE166489` / 33891889 | Human pediatric PBMC | Acute systemic blood (State / tissue) | Expanded TRBV11-2$^+$ MIS-C vs. non-TRBV11-2$^+$ clones |
| Bhatt MC38 [23] | `GSE168944` / 34037681 | Mouse CD8$^+$ multi-organ | Murine solid TIL (State / tissue) | Tumor-exclusive ($\ge 5$ cells) vs. lymphoid-shared |
| Kasmani NOD [24] | `GSE200608` / 35667687 | Mouse CD8$^+$ islet/spleen | Autoimmune non-tumor (pMHC multimer; VDJdb holdout) | Islet IGRP Tet$^+$ vs. spleen IGRP Tet$^+$ & islet Tet$^-$ |
| Khatun LCMV [25] | `GSE158896` / 33201171 | Mouse CD4$^+$ spleen | Acute viral CD4$^+$ (pMHC multimer) | GP66:I-A$^b$ Tet$^+$ Th1/Tfh state & germline assembly |

**Table S2.** Complete specification of all 19 transcriptional scoring panels in `tcrsift.signature_methods` (20 rows listing human and mouse `TumorReactive` separately). Figure 3 evaluates 18 transcriptional panels (omitting `Proliferation`, tested separately in 16 h restimulation) together with legacy PRISM, $-\text{Ppost}$, and clone size (21 rules total).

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
| `NeoTCR8` | `geneset_enrichment` | 243 / 0 | Control-subtracted CD8$^+$ neoantigen TIL module (`GZMB`, `ENTPD1`, `LAYN`, `CXCR6`, ...) [27] |
| `NeoTCR4` | `geneset_enrichment` | 40 / 0 | Control-subtracted CD4$^+$ neoantigen TIL module (`CXCL13`, `HMOX1`, `PDCD1`, `TOX`, ...) [27] |
| `NeoTCR_PBL` | `geneset_enrichment` | 151 / 0 | Control-subtracted circulating neoantigen CD8$^+$ module (`PASK`, `S100A4`, `LIME1`, ...) [33] |
| `MANAscore` | `weighted_z` | 2 / 1 | $(z_{\text{CXCL13}} + z_{\text{ENTPD1}} - z_{\text{IL7R}})/\sqrt{3}$ [28] |
| `Duhen_CD39_CD103` | `zscore` | 2 / 0 | `ENTPD1`, `ITGAE` [29] |
| `VanDerLeun_TRT` | `zscore` | 9 / 0 | `CXCL13`, `TNFRSF9`, `LAG3`, `PDCD1`, `HAVCR2`, `ITGAE`, `ENTPD1`, `TNFRSF4`, `MKI67` [30] |
| `Oliveira_TumorSpecific` | `zscore` | 72 / 26 | Up incl. `KRT86`, `RDH10`, `CXCL13`, `ACP5`; Down incl. `RARA`, `AOAH`, `SATB1` [31] |
| `Hanada_CD8` | `zscore` | 27 / 5 | Up incl. `CXCL13`, `ENTPD1`, `BATF`, `PHLDA1`; Down: `IL7R`, `TPT1`, `RPS12/16`, `S100A10` [32] |
| `Meng_TR30` | `geneset_enrichment` | 30 / 0 | Control-subtracted 30-gene PDAC TIL module (`TNFRSF9`, `VCAM1`, `TIGIT`, `HAVCR2`, ...) [11] |

**Table S3.** Unified Python 3.11 head-to-head comparator environment (`benchmarks/setup_bench_env.sh`).

| Tool | Version | Pipeline stage evaluated |
| --- | --- | --- |
| `Scanpy` [1] | `1.11.5` | `sc.tl.score_genes` & single-panel top-$K$ shortlist ranking |
| `pyucell` [2] | `0.8.0` | Mann–Whitney UCell gene-set scoring & top-$K$ shortlist ranking |
| `scirpy` [3] | `0.22.5` | Study-held-out VDJdb exact and Levenshtein-1 receptor matching |
| `tcrdist3` [4] | `0.3` (`parasail-python 1.3.4`) | Paired $\alpha\beta$ and TRB-only TCRdist similarity matching ($r \le 48$) |
| `muon` [5, 6] | `0.1.9` | DSB protein/dextramer denoising for pMHC multimer calling |
| `OLGA` [7] | `1.3.0` | Exact V(D)J recombination generation probability (`Pgen`) |
| `soNNia` [8] | `0.4.0` (`torch 2.15.0`) | Post-thymic selection probability (`Ppost`) |
| `stitchr` / `thimble` [9] | `1.3.1` (`HUMAN` + `MOUSE` IMGT) | Full-length TCR coding-sequence stitching |
| `DNAChisel` [10] | `3.2.16` | Codon optimization & DNA synthesis-hazard clearance |

**Table S4.** Component ablation and donor-balanced comparator decomposition on Meng PDAC ($K = 150$) and Chiffelle melanoma ($K = 197$ paired clonotypes; `27/13` after $\beta$-chain collapse in Table 2).

| Variant or comparator | Meng PDAC TR / NTR (precision) | Chiffelle Melanoma TR / NTR (precision) |
| --- | --- | --- |
| **TCRsift full (`solid-tumor`)** | **52 / 6 (89.7%)** | **28 / 13 (68.3%)** |
| Without tissue-matched backfill (flat) | 48 / 9 (84.2%) | 22 / 18 (55.0%) |
| Without subset route (mean route only) | 49 / 4 (92.5%, $K=139$) | 21 / 10 (67.7%, $K=186$) |
| Without empirical null (raw rank $\ge 0.90$) | 38 / 2 (95.0%) | 14 / 11 (56.0%) |
| Single Tier-1 signature (`TumorReactive` only) | 44 / 2 (95.7%, $K=83$) | 11 / 7 (61.1%, $K=63$) |
| `Scanpy (NeoTCR8)` pooled top-$K$ | 50 / 1 (98.0%) | 11 / 7 (61.1%) |
| `Scanpy (NeoTCR8)` donor-balanced (TCRsift quotas) | 46 / 4 (92.0%) | 20 / 12 (62.5%) |
| `pyucell (NeoTCR8)` pooled top-$K$ | 47 / 1 (97.9%) | 14 / 9 (60.9%) |
| `pyucell (NeoTCR8)` donor-balanced (TCRsift quotas) | 46 / 1 (97.9%) | 20 / 10 (66.7%) |

## Supplementary Figures

![Per-donor viral memory versus naive MART-1 AUROC in 10x Healthy Donors.](figures/benchmark_infectious_auroc_memory_vs_naive.pdf)

*Figure S1. Per-donor clone-level AUROC (95% bootstrap intervals) separating viral memory (Flu, EBV, CMV) from naive MART-1 precursors across TCRsift’s core blood panels in 10x Healthy Donors 1 and 2 [19].*

![Head-to-head clone-level AUROC across solid-tumor and blood cohorts comparing TCRsift against Scanpy and pyucell.](figures/h2h_prioritize_auroc.pdf)

*Figure S2. Head-to-head clone-level AUROC comparing TCRsift context presets against `Scanpy` (`sc.tl.score_genes`) and `pyucell` across solid-tumor and blood benchmark cohorts.*

![Head-to-head study-held-out VDJdb exact matching and paired TCRdist speed and precision comparing TCRsift against scirpy and tcrdist3.](figures/h2h_db_matching_scirpy.pdf)

*Figure S3. Study-held-out VDJdb exact matching (parity with `scirpy`) and paired TCRdist ($r \le 48$) recall, precision, and wall-clock runtime (12.7$\times$ speedup vs. `tcrdist3`).*

![Clonal multimer calling counts across sticky CMV and negative-control dextramers comparing TCRsift against 10x thresholds and muon DSB.](figures/h2h_multimer_counts.pdf)

*Figure S4. False-positive calls on sticky CMV `KLGGALQAK` and negative-control HIV Gag dextramers versus canonical Flu/EBV/CMV clones in 10x Healthy Donors across five callers: 10x per-cell threshold, CLR $z \ge 3$, `muon` DSB, 2-component GMM, and TCRsift clonal concordance.*

![Independent paired VDJdb cognate precision of multimer-called clones comparing TCRsift clonal concordance against muon DSB.](figures/h2h_multimer_precision.pdf)

*Figure S5. Independent study-held-out paired VDJdb cognate precision of multimer-called clones (109/109 = 100% for TCRsift clonal concordance vs. 101/103 = 98.1% for `muon` DSB).*

![Cross-donor publicness AUROC and runtime comparing TCRsift bundled k-mer Ppost against OLGA and soNNia in human and mouse.](figures/h2h_pgen_olga.pdf)

*Figure S6. Cross-donor $\beta$-chain sharing AUROC and wall-clock runtime comparing TCRsift’s bundled k-mer `Ppost` against `OLGA` and `soNNia` across human ($n = 1{,}500$) and mouse ($n = 1{,}781$) test sets (400–1,300$\times$ faster at parity accuracy).*

![Full-length construct assembly completion and donor V(D)J polymorphism preservation comparing TCRsift against stitchr/thimble.](figures/h2h_assembly_stitchr.pdf)

*Figure S7. Full-length in-frame TCR construct completion and donor V(D)J polymorphism preservation across intact human (Minervina), 5$'$-truncated human (Fischer), and murine (MC38 + Khatun) clones vs. `stitchr`/`thimble`.*

![Synthesis hazard clearance and native donor codon retention comparing TCRsift focal codon optimization against DNAChisel.](figures/h2h_codon_opt_dnachisel.pdf)

*Figure S8. DNA synthesis-hazard clearance (restriction sites, homopolymers, repeats, GC bounds) and native donor codon retention (97.8% vs. 46.2%) comparing TCRsift focal optimization against `DNAChisel`.*

![Size-matched empirical null distributions of random n-cell group means.](figures/background_reference.pdf)

*Figure S9. Simulated stratum illustrating size-matched empirical null distributions of random $n$-cell group means ($n = 2$ and $n = 20$) used by TCRsift’s mean evidence route.*

![99th-percentile mean-route threshold as a function of clone size.](figures/background_floor.pdf)

*Figure S10. Size-specific 99th-percentile mean-route threshold across clone sizes $n$: a five-cell clone (Clone B) and twenty-cell clone (Clone C) with identical mean score (0.42) fall below and above their respective size-matched thresholds.*

![Within-clone score distribution illustrating the minority-subset evidence route.](figures/subset_cells.pdf)

*Figure S11. Within-clone score distribution for a simulated heterogeneous 25-cell clone in which 10 cells exceed the stratum’s 90th percentile while the clone mean (0.22) lies below the mean-route threshold (0.30).*

![Hypergeometric null distribution of high-scoring cells.](figures/subset_probability.pdf)

*Figure S12. One-sided hypergeometric null distribution for the number of high-scoring cells drawn by chance in a 25-cell clone, rescuing heterogeneous clones missed by clone-mean averaging.*

![Tumor-reactive clone recovery across synthesis budgets in Meng PDAC comparing priority-tiered round-robin, flat round-robin, single-panel, clone-size, and random selection.](figures/benchmark_selection_reactive.pdf)

*Figure S13. Validated tumor-reactive (TR) clones recovered across synthesis budgets (25, 50, 100, and 200 slots) in Meng PDAC [11], comparing priority-tiered round-robin scheduling against flat unfiltered-backfill round-robin, Tier-1-only tumor signatures, single-panel `TumorReactive`, largest clones, and random abundant baselines.*

![Tested non-reactive clone selection across synthesis budgets in Meng PDAC.](figures/benchmark_selection_nonreactive.pdf)

*Figure S14. Tested non-reactive (NTR) clones admitted across the same Meng PDAC synthesis budgets [11], illustrating why priority-tiered scheduling avoids the bystander burden of clone-size ranking while preserving low false-positive rates across budgets.*

![Gene counts (+/−) and exact marker composition across all 18 transcriptional panels.](figures/signature_gene_counts.pdf)

*Figure S15. Up-regulated ($+$) and down-regulated ($-$) gene counts (signed square-root scale) and marker composition across all 18 transcriptional scoring panels evaluated in Figure 3, ordered by functional axis. Panels with $\le 12$ genes display their complete marker lists; larger published panels show their scoring method and representative markers (full definitions in Supplementary Table S2).*

![Pairwise gene overlap matrix across all 18 transcriptional panels.](figures/signature_gene_overlap.pdf)

*Figure S16. Pairwise gene overlap across the 18 transcriptional panels ordered by Figure 3’s four functional axes. Cells are shaded by Szymkiewicz–Simpson overlap coefficient ($|A \cap B| / \min(|A|, |B|)$) to expose nested short-versus-long modules and annotated with exact shared gene counts; shaded diagonal cells give each panel’s total gene count.*
