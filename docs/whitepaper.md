# TCRsift methods and benchmarks

An illustrated guide to selecting T cell receptor clonotypes from single-cell data.

**November 2026** · [Download PDF](assets/whitepaper/tcrsift-whitepaper.pdf) · [Download Word](assets/whitepaper/tcrsift-whitepaper.docx) · [Select methods for an assay](methods-section.md)

A study may recover thousands of T cell receptors and have capacity to test only tens or hundreds. TCRsift uses paired receptor sequences and measurements from the cells carrying them to choose candidates for that next experiment. Each selected clone retains a record of the evidence that earned its place.

### What the benchmarks show

In pancreatic cancer, a tumor-reactivity expression score ranked experimentally reactive clones above tested nonreactive clones with an area under the receiver operating characteristic curve (AUROC) of 0.81. Clone size alone scored 0.34. In two virus-driven tumors, clone size ranked labeled clones more effectively than the same expression score. The meaning of a rank depends on the tissue, assay and comparison group.

### Choose the evidence that fits the study

| Starting material | Question | Primary evidence |
| --- | --- | --- |
| Fresh tumor or blood | Which clones express a state of interest? | Within-sample expression and clone size |
| Expansion cultures | Which clones accumulated in a culture? | Cell counts and within-culture frequency |
| Paired restimulation | Which clones changed after stimulation? | Change in expression and count enrichment |
| Single-cell atlas | Which cell types contributed to the sample? | Gene expression, clustering and cell annotations |

### Scope of this edition

The software reference is v3.44.13. The four cohort benchmark suites were run with v3.40.1 and the external tool comparisons with v3.43.1. Figures 1–5 illustrate the method with simulated data. The remaining figures report measurements from public datasets.

[Illustrated guide](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/how-it-works.md)   ·   [Methods](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/methods-section.md)   ·   [Benchmark overview](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/benchmarks-overview.md)

## From a cell barcode to a clone

*Methods     /     Paired receptor and gene expression data*

### Define the unit of observation

TCRsift joins the receptor and expression libraries by exact barcode within each sample. If there are no exact matches, it tries the barcode prefix and discards ambiguous matches. It selects the productive alpha and beta chains with the greatest UMI support in each cell. A unique molecular identifier (UMI) represents an observed RNA molecule.

Identical paired CDR3 amino acid sequences define a clonotype within a donor. A receptor found in two donors contributes two candidate units. A clone’s frequency is its cell count divided by the number of retained cells in the same sample and lineage. The same cells supply the background for expression scoring.

### Retain cells with interpretable measurements

| Measurement | Documented ex vivo defaults |
| --- | --- |
| Library complexity | 250–15,000 detected genes and 500–100,000 total UMIs per cell. |
| Mitochondrial transcripts | At most 8% of counts. Expansion cultures also use a 2% lower bound when the matrix includes mitochondrial genes. |
| T cell and receptor evidence | At least 3 summed CD3 UMIs, a canonical paired alpha/beta CDR3 and at least 2 UMIs per primary chain. |
| CD4 or CD8 lineage | Add 1 to each coreceptor count and compare ratios. A ratio above 3 supports a confident lineage call. A single detected coreceptor can support a likely call. |

When a library was physically sorted for a lineage, that metadata can rescue CD3-positive cells with zero measured CD4 and CD8 counts. An observed opposing coreceptor still contributes to the lineage call.

### Score expression within donor, sample and lineage

For expression scoring, counts are normalized to 10,000 per cell and log-transformed. Compact signatures subtract the average standardized expression of downregulated genes from that of upregulated genes. The three-gene MANAscore proxy sums standardized CXCL13 and ENTPD1, subtracts IL7R, then divides by the square root of three. Published NeoTCR panels subtract the mean of expression-matched control genes. Raw counts remain available for marker audits.

[Methods and score definitions](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/methods-section.md)   ·   [Published NeoTCR gene sets](https://doi.org/10.1126/science.abl5447)

## How many cells support the mean

*Illustrated methods     /     Mean evidence route*

A two-cell clone can acquire a high mean score from two unusual cells. Getting the same mean across twenty cells is less likely by chance. TCRsift therefore compares each clone with groups of exactly the same size drawn from the same donor, sample and lineage.

![Simulated cells supply a separate distribution of random-group means for each clone size.](assets/figures/background_reference.svg)

*Figure 1.  Simulated cells supply a separate distribution of random-group means for each clone size.*

![Clones B and C both average 0.42. B has five cells and falls below its size-specific threshold. C has twenty cells and clears its threshold.](assets/figures/background_floor.svg)

*Figure 2.  Clones B and C both average 0.42. B has five cells and falls below its size-specific threshold. C has twenty cells and clears its threshold.*

For each size, enumerate all possible groups when there are at most 2,000. Otherwise draw 2,000 random groups, sampling cells without replacement within each draw. A clone qualifies when its mean exceeds the 99th percentile of those group means, its clone-mean percentile rank is at least 0.90 and the stratum has variation.

## When a minority of cells carries the signal

*Illustrated methods     /     Subset evidence route*

One receptor can occur in cells at different stages of activation. Averaging across all of them can conceal a group with high expression. The second route asks how often a random sample of the same size would contain as many high-scoring cells.

![In this simulated 25-cell clone, ten cells exceed the high-cell cutoff. The clone mean is 0.22, below its mean-route threshold of 0.30.](assets/figures/subset_cells.svg)

*Figure 3.  In this simulated 25-cell clone, ten cells exceed the high-cell cutoff. The clone mean is 0.22, below its mean-route threshold of 0.30.*

![The hypergeometric tail sums the probabilities of observing ten or more high cells under random sampling from the same stratum.](assets/figures/subset_probability.svg)

*Figure 4.  The hypergeometric tail sums the probabilities of observing ten or more high cells under random sampling from the same stratum.*

A high cell scores strictly above the stratum’s 90th percentile. The default subset route requires at least five high cells, a one-sided hypergeometric tail probability of at most 0.01, and a subset evidence percentile rank of at least 0.90. Either evidence route can qualify a clone for a signature.

## From qualifying clones to a shortlist

*Illustrated methods     /     Eligibility, scheduling and assay design*

A clone ordinarily needs at least two retained cells across a donor’s samples and a frequency of at least 0.1% in one sample. For ex vivo selection it must also qualify on an enabled signature. Multiple samples can supply evidence for one donor’s clone.

![Simulated ranked lists show how a clone can appear in several queues but occupy one place on the shortlist.](assets/figures/round_robin.svg)

*Figure 5.  Simulated ranked lists show how a clone can appear in several queues but occupy one place on the shortlist.*

### Allocate the available slots

Each signature, evidence route, sample and lineage supplies its own queue. Disease-focused panels take priority where the context defines them. Within a tier, the selector takes the highest unused clone from each active queue in turn. General state panels fill remaining slots. A partial last round favors signatures and strata with fewer selections in that round. The default budget is 200, and fewer clones can qualify.

### Record why a clone was chosen

The candidate table identifies the selecting signature, route, sample and lineage. Paired-chain database matches, FOXP3-positive cell fractions, sequence sharing probabilities and concordant multimer binding can supply separate audit fields. A database match depends on catalog coverage. Functional testing establishes what the receptor recognizes.

### Use the assay’s own contrast in cultures

Expansion cultures use nested abundance tiers or fitted frequency thresholds. Short restimulation pairs stimulated and control wells from the same donor. A one-sided Fisher test with multiple-testing adjustment measures count enrichment. A separate within-clone difference in mean activation scores captures a response before substantial division.

[Filtering and culture methods](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/user-guide/filtering.md)   ·   [Clone prioritization](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/user-guide/til-signatures.md)

## Fresh tumor infiltrating CD8 cells

*Cohort benchmarks     /     TCRsift v3.40.1*

Five public datasets cover 33 patients. Meng and Chiffelle tested receptors against each patient’s own tumor and reported both positive and negative outcomes. Caushi compared neoantigen and viral labels. Eberhardt and Pulliam used multimer labels with an untested background. These designs answer different questions.

![The TumorReactive expression score across five human tumor cohorts. An AUROC of 0.50 represents chance ordering for the stated comparison.](assets/figures/benchmark_auroc_by_dataset.svg)

*Figure 6.  The TumorReactive expression score across five human tumor cohorts. An AUROC of 0.50 represents chance ordering for the stated comparison.*

| Cohort | Comparison | TumorReactive | Clone size |
| --- | --- | --- | --- |
| Meng, pancreas | 94 reactive and 55 tested nonreactive | 0.81 | 0.34 |
| Chiffelle, melanoma | 72 reactive and 94 tested nonreactive | 0.78 | 0.49 |
| Caushi, lung | 18 neoantigen and 13 viral clones | 0.69 | 0.45 |
| Eberhardt, head and neck | HPV-labeled and unlabeled TILs | 0.47 | 0.74 |
| Pulliam, Merkel cell | Virus-labeled and unlabeled TILs | 0.58 | 0.73 |

### What reached the screening budget

In pancreatic cancer, the default cutoffs admitted 73% of tested reactive clones and 31% of tested nonreactive clones. At a budget of 50, priority-tiered scheduling selected 27 reactive and two nonreactive clones. Flat scheduling selected 11 and three. The remaining slots included untested clones. In lung cancer, the three-gene MANAscore proxy shares its gene-selection cohort with the test data, so that score cannot establish independent performance.

[Cohort tables and assay provenance](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/benchmarks.md)   ·   [Archived run](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/benchmarks/public_til/results/summary.json)

## Blood, treatment timing and CD4 cells

*Cohort benchmarks     /     TCRsift v3.40.1*

A signature that works inside a tumor can miss circulating cells with the same antigen specificity. In Merkel cell carcinoma blood, NeoTCR_PBL scored 0.82 AUROC for 32 cancer-associated viral clones versus 14 other viral clones. CXCL13 alone scored 0.50. Changing the comparison group to unlabeled expanded blood clones reduced NeoTCR_PBL to 0.62.

![Chiffelle’s longitudinal melanoma subset, before therapy and at day 30. This paired-timepoint analysis uses a different subset from the five-cohort baseline comparison.](assets/figures/blood_cd4_auroc_chiffelle_act.svg)

*Figure 7.  Chiffelle’s longitudinal melanoma subset, before therapy and at day 30. This paired-timepoint analysis uses a different subset from the five-cohort baseline comparison.*

### Timing changes the interpretation

After adoptive cell therapy, the TumorReactive AUROC fell from 0.74 to 0.61. Among shortlisted clones with tested labels, precision fell from 10/16 to 2/7. Treatment changes the expression states of bystander cells as well as the cells of interest.

### Regulatory cells and missing CD4 transcripts

In Veatch melanoma, a FOXP3-based exclusion removed 61 regulatory T cell picks while retaining all nine previously shortlisted neoantigen-labeled CD4 clones. In Oh bladder cancer, 88.5% of physically sorted CD4 cells had zero measured CD4 transcripts. Using the known sort lineage increased retention from 708 to 6,144 cells. A measured zero and an experimental lineage label carry different information.

[Blood, longitudinal and CD4 cohort results](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/benchmarks-blood-cd4.md)   ·   [Archived run](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/benchmarks/public_blood_cd4/results/summary.json)

## Resting blood and acute responses

*Cohort benchmarks     /     TCRsift v3.40.1*

Resting blood provides a check on what expression alone can distinguish. In two healthy donors, the Differentiated score separated viral memory cells from naive MART-1 cells with AUROCs of 0.84 and 0.94. Cells recognizing different viruses can nevertheless share the same memory state.

![Memory and naive reference populations from two 10x donors. The result measures a cell-state contrast with known labels.](assets/figures/benchmark_infectious_auroc_memory_vs_naive.svg)

*Figure 8.  Memory and naive reference populations from two 10x donors. The result measures a cell-state contrast with known labels.*

### Acute recall can resemble a tumor-associated state

In the Minervina longitudinal cohort, the TumorReactive score rose by 0.51 after a second vaccine dose and distinguished acute recall from convalescence with AUROC 0.74. Sampling time and recent exposure therefore matter when interpreting this score in blood.

### Count changes and transcription can disagree

In the Fischer paired 16-hour restimulation dataset, a count-based Fisher test found 0 of 73 clones at a false discovery rate below 0.05. Eleven of those 73 had an increase in the effector-cytokine expression score above 0.5. An abundance-only analysis would miss this measured response.

[Infectious disease and blood results](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/benchmarks-infectious.md)   ·   [Archived run](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/benchmarks/public_infectious/results/summary.json)

## The same receptor in different mouse tissues

*Cohort benchmarks     /     TCRsift v3.40.1*

The Kasmani diabetes dataset contains antigen-labeled cells from both pancreatic islets and spleen. This comparison holds antigen specificity constant while changing tissue. Among 51 paired receptor clonotypes observed in both compartments, 50 had a higher TumorReactive score in the islet.

![Mouse islet versus spleen comparisons in the Kasmani cohort. Changing the negative group from splenic antigen-positive clones to islet tetramer-negative clones changes the endpoint.](assets/figures/mouse_auroc_kasmani.svg)

*Figure 9.  Mouse islet versus spleen comparisons in the Kasmani cohort. Changing the negative group from splenic antigen-positive clones to islet tetramer-negative clones changes the endpoint.*

Across 59 islet and 75 splenic antigen-positive clones, the mouse TumorReactive score reached 0.97 AUROC. Within islets, the score reached 0.71 for the contrast between tetramer-positive and tetramer-negative clones. A negative result for one tetramer leaves other specificities unresolved.

### Species and sampling affect the baseline

In the MC38 tumor dataset, only 0.11% of CD8 tumor-infiltrating cells expressed Cxcl13. The mouse panel uses Ccl3 and Ccl4 in its place. Tumor-versus-lymphoid ranking reached 0.99 AUROC for the mouse panel and 0.78 for clone size. This endpoint measures the sampled compartment.

In Khatun’s sorted mouse CD4 cohort, using the documented sort lineage increased retained cells from 9,046 to 11,413. In Kasmani, removing the study’s own database records reduced beta-only exact recall for the labeled antigen from 91.4% to zero. Both the sort history and the reference database affect what the analysis can recover.

[Murine cohort results](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/benchmarks-mouse.md)   ·   [Archived run](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/benchmarks/public_mouse/results/summary.json)

## Comparison with external tools

*Head-to-head benchmarks     /     TCRsift v3.43.1*

The rankings and the final shortlist are different outputs. AUROC summarizes how a single signature orders labeled clones. A shortlist also depends on thresholds, donor and sample representation, and how competing signatures share a fixed budget.

| Study and budget | TCRsift | Scanpy | UCell |
| --- | --- | --- | --- |
| Meng pancreas, 200 slots | 58 / 12 | 56 / 2 | 57 / 2 |
| Chiffelle melanoma, 200 slots | 24 / 17 | 12 / 7 | 15 / 9 |
| Pulliam blood, 18 slots | 3 / 1 | 8 / 0 | 9 / 0 |

*Entries give labeled positives / labeled negatives on the shortlist. Scanpy and UCell rank one published NeoTCR panel. TCRsift allocates slots across panels. In melanoma the latter recovered more known positives at the cost of more tested negatives. In the small blood cohort the single-panel alternatives recovered more positives. Untested slots are outside both counts.*

### Independent database matching

With each query study held out of VDJdb, exact paired-chain matching agreed with scirpy. Among 4,212 verified Minervina clones, 35 of 38 matches identified the expected pathogen species. In a 246-clone 10x donor set, 56 of 56 matched the expected epitope. At the reported paired distance radius of 48, TCRsift recovered 567 cognate Minervina clones and tcrdist3 recovered 557. Precision among matched clones and recall over the entire query set have different denominators.

### Multimer calling and receptor sharing

Agreement across cells of the same clone reduced calls to a sticky reagent from 837 to 31 across two donors. Among called clones with independent paired database matches, 109/109 agreed on the epitope, versus 101/103 for muon DSB. Singleton clones cannot supply evidence of within-clone agreement.

For sharing across human donors, TCRsift’s beta-chain post-selection score reached AUROC 0.739, compared with 0.744 for OLGA and 0.740 for soNNia. The corresponding mouse comparison gave 0.613, 0.617 and 0.583. This test measures recurrence across individuals.

### Sequence output checks

Archived software checks reported complete sequence outputs for 46/46 intact human, 160/160 truncated human and 101/101 mouse inputs. The stitchr comparison produced 46/46, 135/160 and 78/101. Both TCRsift and DNAChisel passed the benchmark’s sequence-quality checks on the 46 human examples. These endpoints assess computational output. Receptor expression and biological activity require experimental measurements.

[Full comparison tables](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/benchmarks-overview.md)   ·   [Comparator versions](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/benchmarks/head_to_head/results/summary.json)

## Evidence and sources

*Interpretation     /     Archived results and primary studies*

### Read the denominator before the headline

AUROC estimates how often a randomly drawn positive outranks a comparison clone, with half credit for ties. In the cohort analyses, 95% percentile intervals use 2,000 clone-level bootstrap draws. They summarize uncertainty across the sampled clones. Generalization across patients or clinical settings is a separate question.

A tested nonreactive clone, an untested clone, and a clone labeled for a different antigen represent three different comparison groups. “Tested precision” counts positives only among shortlisted clones with evaluable labels. Signature scores and shortlist membership alone cannot establish an epitope or a patient outcome.

### Which version produced each result

| Material | Source version and interpretation |
| --- | --- |
| Guide and methods | Documentation reviewed against v3.44.13, commit 8af430e. The five teaching figures use simulated scores. |
| Four cohort suites | v3.40.1, VDJdb snapshot 2026-11-06. Thirteen distinct datasets contribute 15 evaluations because Pulliam and Chiffelle each appear in two contexts. |
| External comparisons | v3.43.1. The archived run records all nine external tool versions. |
| Later software changes | v3.44.10 updated selection and longitudinal handling. v3.44.11 corrected expression normalization and QC edge cases. The historical measurements have not been recomputed for v3.44.13. |

### Primary studies and data

[Meng · pancreas](https://doi.org/10.1126/scitranslmed.adh9562)   ·   [Chiffelle · melanoma](https://doi.org/10.1016/j.immuni.2024.08.014)   ·   [Caushi · lung](https://doi.org/10.1038/s41586-021-03752-4)   ·   [Eberhardt · head and neck](https://doi.org/10.1038/s41586-021-03862-z)

[Pulliam · Merkel cell](https://doi.org/10.1016/j.xcrm.2024.101412)   ·   [Veatch · melanoma CD4](https://doi.org/10.1016/j.ccell.2022.03.006)   ·   [Oh · bladder CD4](https://doi.org/10.1016/j.cell.2020.05.017)

[10x · healthy blood](https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-1-1-standard-3-0-2)   ·   [Minervina · recall](https://doi.org/10.1038/s41590-022-01184-4)   ·   [Fischer · restimulation](https://doi.org/10.1038/s41467-021-25548-w)

[MC38 · GSE168944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168944)   ·   [Kasmani · mouse islets](https://doi.org/10.26508/lsa.202201503)   ·   [Khatun · mouse CD4](https://doi.org/10.1084/jem.20200650)

[Figure sources](https://github.com/pirl-unc/tcrsift/tree/v3.44.13/docs/assets/figures)   ·   [Benchmark data and provenance](https://github.com/pirl-unc/tcrsift/tree/v3.44.13/benchmarks)   ·   [Release notes](https://github.com/pirl-unc/tcrsift/blob/v3.44.13/docs/release-notes.md)
