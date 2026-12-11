# Methods for clonotype selection

Choose the cell source, assay and features used in your analysis. The sections below describe TCRsift defaults. When adapting them for a manuscript, record the installed version, the actual thresholds and any overrides.

<form id="methods-controls" hidden>
<div class="methods-selectors">
<label>Cell source
<select name="origin"><option value="tumor">Solid tumor</option><option value="blood">Peripheral blood</option><option value="cancerblood">Blood from a cancer cohort</option><option value="effusion">Pleural effusion</option><option value="marrow">Marrow or hematologic sample</option><option value="generic">Other tissue</option></select></label>
<label>Assay
<select name="assay"><option value="fresh">Ex vivo RNA + V(D)J</option><option value="expansion">Expansion culture</option><option value="paired">Paired short restimulation</option><option value="unpaired">Unpaired short restimulation</option><option value="vdj">V(D)J only</option></select></label>
<label>Species
<select name="species"><option value="human">Human</option><option value="mouse">Mouse</option></select></label>
</div>
<fieldset><legend>Features used</legend>
<label><input type="checkbox" name="feature" value="sorted"> Presorted lineage</label>
<label><input type="checkbox" name="feature" value="database" checked> Public TCR databases</label>
<label><input type="checkbox" name="feature" value="publicness"> Sequence publicness</label>
<label><input type="checkbox" name="feature" value="treg"> FOXP3 audit</label>
<label><input type="checkbox" name="feature" value="multimer"> Barcoded pMHC multimers</label>
</fieldset>
<button type="button" class="md-button md-button--primary" id="methods-export">Download selected methods (.md)</button>
</form>

<noscript>All methods are shown below. Enable JavaScript to filter sections and download a selection.</noscript>

Read the living [Technical Report](technical-report.md) or download the complete edition in [PDF](assets/technical-report/tcrsift-technical-report.pdf) or [Word](assets/technical-report/tcrsift-technical-report.docx).

## Cells and clonotypes {#cell-quality-control-lineage-assignment-and-clonotype-definition}

### Pair the receptor chains

Within each donor, identical paired CDR3α and CDR3β amino acid sequences define a clonotype. Productive chains with the strongest UMI support provide the primary α and β calls. The same paired sequence observed in two donors counts as two candidate units.

### Match cells and filter the expression library {data-assay="fresh expansion paired unpaired"}

Match V(D)J and expression records by exact barcode within sample. If no barcodes match exactly, compare barcode prefixes and discard ambiguous matches.

Library quality control uses detected genes, total unique molecular identifiers (UMIs) and mitochondrial counts.

### Filter expression droplets {data-assay="fresh expansion paired unpaired"}

The documented default bounds are 250–15,000 detected genes, 500–100,000 total UMIs and at most 8% mitochondrial transcripts per cell.

### Apply culture mitochondrial floor {data-assay="expansion"}

In addition to the bounds above, the expansion culture workflow applies a 2% mitochondrial lower bound when mitochondrial genes are measured to discard low-mitochondrial ambient droplets. Record the bounds used for each library.

### Assign lineage {data-assay="fresh expansion paired unpaired"}

Require at least 3 summed raw CD3 UMIs. Compare CD4 with summed CD8A and CD8B counts, adding one to each side before taking the ratio. A ratio above 3 gives a confident lineage call. Expression of a single coreceptor below that threshold supports a likely call. Other cells remain unassigned.

### Define the scoring population {data-assay="fresh unpaired"}

Require paired canonical CDR3s and at least two supporting UMIs per primary chain. Compute clone count, frequency, scores and background on the same retained cells within donor, sample and lineage.

### Use the recorded sort lineage {data-feature="sorted" data-assay="fresh expansion paired unpaired"}

When a library was physically sorted for CD4 or CD8, cells that pass CD3 QC but lack both coreceptor transcripts can inherit the sorted lineage as a likely call. Cells with opposing coreceptor evidence retain their expression-based classification.

### Analyze a receptor-only library {data-assay="vdj"}

Summarize productive receptor pairs, their cell counts and their frequencies within each sample. Report any lineage information supplied by the experiment separately. Expression-based lineage calls, signature scores and FOXP3 fractions require a matched expression library.

## Expression scoring {#within-stratum-transcriptional-state-scoring data-assay="fresh unpaired"}

Normalize counts to 10,000 per cell and apply log1p. Score cells separately within each donor, sample and lineage. Preserve raw counts for marker-presence audits. Harmonize gene symbols and exclude receptor-segment genes from expression signatures.

### Select panels for solid tumor {data-origin="tumor" data-assay="fresh" data-species="human"}

Use the solid-tumor preset. TumorReactive, the three-gene MANAscore proxy, NeoTCR8 (CD8) and NeoTCR4 (CD4) have priority over general state panels. Apply lineage-specific panels only to the corresponding lineage.

### Select panels for mouse tumor {data-origin="tumor" data-assay="fresh" data-species="mouse"}

Use the mouse solid-tumor preset. The mouse TumorReactive panel uses Ccl3 and Ccl4 in place of the human CXCL13 marker and takes priority over the core state panels.

### Select panels for resting blood {data-origin="blood" data-assay="fresh"}

Use the blood preset to evaluate CirculatingMemory alongside differentiation, antigen experience, cytolysis, acute activation, proliferation and activation-induced markers. Recent exposure can change these states across many clones.

### Select panels for cancer blood {data-origin="cancerblood" data-assay="fresh" data-species="human"}

Use the blood-tumor preset. The circulating CD8 panel NeoTCR_PBL has priority, with CirculatingMemory and general state panels providing additional evidence.

### Select panels for effusion {data-origin="effusion" data-assay="fresh" data-species="human"}

The pleural effusion preset includes the MANAscore proxy, NeoTCR8, NeoTCR4, CirculatingMemory and the core panels. Public ground-truth benchmarking for this preset remains limited.

### Select panels for mouse blood or effusion {data-origin="cancerblood effusion" data-assay="fresh" data-species="mouse"}

The mouse preset uses CirculatingMemory and the core state panels. Human-specific NeoTCR panels are omitted.

### Select panels for marrow {data-origin="marrow" data-assay="fresh"}

The hematologic preset uses CirculatingMemory and the core state panels. These characterize transcriptional state. Leukemia-specific ranking has not been validated in the public benchmark suite.

### Select panels for other tissues {data-origin="generic" data-assay="fresh"}

The generic preset uses the six core panels for differentiation, antigen experience, cytolysis, acute activation, proliferation and activation-induced markers.

### Score unpaired short restimulation {data-assay="unpaired"}

The peptide-stim preset prioritizes AIM, AcuteActivation, Proliferation and Cytolytic. With no matched unstimulated well, the available comparison is activation among clones in the sample. A paired induction estimate requires a control.

### Compute a per-cell score

Compact panels use the mean within-stratum gene z-score for positive markers minus the mean for negative markers, when present. Constant genes contribute zero. [Signature definitions](api/signatures.md)

### Score published human gene panels {data-origin="tumor effusion cancerblood" data-assay="fresh" data-species="human"}

For an enabled NeoTCR panel, subtract the mean of expression-matched control genes from the mean of the panel genes. Sample up to 50 controls per signature gene from up to 25 expression bins.

### Score the three-gene proxy {data-origin="tumor effusion" data-assay="fresh" data-species="human"}

The MANAscore proxy sums standardized CXCL13 and ENTPD1, subtracts IL7R and divides by √3. Its three genes were selected on the Caushi lung cancer cohort, which limits interpretation on that cohort.

## Two ways a clone can qualify {#clone-level-competitive-qualification data-assay="fresh unpaired"}

### An unusually high clone mean

1. Compare the mean of a clone of size *n* with means of groups of *n* cells from its own stratum. Enumerate all groups if there are at most 2,000. Otherwise draw 2,000 groups, sampling without replacement within each draw.
2. Reuse the draws across signatures. Require the clone mean to exceed the 99th percentile of the size-matched means and its within-stratum clone percentile rank to reach 0.90. Constant-score strata cannot qualify on this route.

### An unusually large high-scoring subset

1. Count cells scoring strictly above the stratum’s 90th percentile. Let *K* be the total number of high cells among *N* retained cells and *k* the number among the clone’s *n* cells.
2. Compute the upper tail of the hypergeometric distribution, P(X ≥ k | N, K, n). Require at least five high cells, a tail probability ≤ 0.01 and a subset evidence rank at or above the 90th percentile.

Passing either route qualifies the clone for that signature. The tail probability measures enrichment against the stratum’s cell pool. [Illustrated examples](how-it-works.md)

## Eligibility and shortlist selection {#eligibility-filters-specificity-auditing-and-priority-tiered-round-robin-selection data-assay="fresh unpaired"}

### Check eligibility

- At least **two retained cells** across the donor’s samples.
- At least **0.1% frequency** in one sample.
- A qualifying mean or high-cell subset for **at least one enabled signature**.

### Fill the shortlist

1. **Build queues.** Each combination of signature, evidence route, donor, sample and lineage has a ranked queue. Mean-route queues order by mean score, frequency and cell count. Subset queues order by tail probability, high-cell fraction and cell count. Paired CDR3 breaks remaining ties.
2. **Allocate slots.** Within a priority tier, take one unused clone per active queue per round. Fill disease- or assay-specific priority queues first where defined. General state queues fill remaining slots.
3. **Finish a partial round.** Favor the signature with the fewest picks in the current round, then the donor/sample/lineage stratum with the fewest. Stop when the queues are exhausted or the budget is met (default 200).

### Keep the evidence for each pick

A donor’s clone occupies one slot even when it qualifies in several samples or queues. The candidate table records the selecting signature, evidence route, sample and lineage. Screened slots can fall below the budget when fewer clones clear the thresholds.

## Culture and paired control comparisons {#selection-in-antigen-stimulated-cultures-and-short-term-restimulation-assays data-assay="expansion paired"}

### Rank clones in expansion cultures {data-assay="expansion"}

Use the total cell count and peak within-culture frequency to assign nested tiers. From most to least stringent, the cutoffs are 10 cells and 1%, 5 and 0.5%, 3 and 0.1%, 2 and 0.05%, then 2 cells with no frequency floor. Report the selected tier and any condition-sharing or lineage restrictions.

The optional logistic method fits a ridge-regularized one-parameter model of single-culture, nonviral status against peak frequency. Report whether frequency thresholds were fitted within donor and the nominal false discovery rate target used. [Filtering strategies](user-guide/filtering.md)

### Compare stimulated and control wells {data-assay="paired"}

Pair stimulated and control wells from the same donor. Evaluate count enrichment using a one-sided Fisher exact test on clone and other-cell counts across both wells. Apply Benjamini–Hochberg adjustment to testable clones with at least two total cells. Compute log2 fold change with a 0.5 pseudocount.

Separately, normalize expression counts to 10,000 per cell, apply log1p and compute per-cell activation scores (such as AIM, AcuteActivation, Proliferation or effector cytokines) from within-stratum standardized gene expression, excluding receptor-segment genes. Subtract each clone’s control mean activation score from its stimulated mean. The documented default thresholds are adjusted P ≤ 0.1 and log2 fold change ≥ 1 for count enrichment, or paired expression change ≥ 0.5. Record which route and activation score supplied the evidence. [Signature definitions](api/signatures.md)

## Optional evidence {#optional-evidence}

### Annotate known specificities {data-feature="database"}

Restrict public database searches to the appropriate host species. Ex vivo prioritization defaults to exact paired-chain CDR3 matching. Report the database release, matching rule and any viral or MART-1 exclusions actually applied. A missing match leaves specificity unknown.

### Estimate sequence publicness {data-feature="publicness"}

The bundled sequence models estimate generation and post-selection probabilities. The more public of the two chain scores and its within-donor rank can flag recurrent receptors. Record the model and species. Mouse post-selection scores use a gene-agnostic fallback unless a trained model is supplied.

### Audit regulatory T cell state {data-feature="treg" data-assay="fresh unpaired"}

Compute the fraction of clone cells with detectable raw FOXP3 counts. The default flag threshold is 50%. A lower threshold such as 25% was evaluated in shallow CD4 libraries. Record the actual threshold and whether flagged clones were excluded.

### Evaluate multimer concordance {data-feature="multimer" data-assay="fresh unpaired paired expansion"}

For libraries with barcoded peptide–MHC and negative controls, compare each cell’s top multimer with control signal and the next strongest multimer. Documented defaults require at least 10 top-multimer UMIs, a fivefold ratio to the largest negative control and a twofold ratio to the runner-up, using a denominator floor of one. A confident clone call requires at least two cells and at least half of retained clone cells agreeing on the same multimer.

## Interpretation {#scope-and-limitations}

Record the software and reference-data versions, donor and sample definitions, enabled measurements and actual cutoffs. Expression, abundance and public-database matches can support a candidate’s selection. Functional measurements establish its antigen specificity. [Benchmarks and cohort limitations](benchmarks-overview.md)
