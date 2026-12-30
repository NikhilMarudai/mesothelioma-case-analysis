# Why does the reference change switch the classifier?

Research checkpoint, December 11, 2026. **The switch is mediated by gene selection, and a controlled gene-length normalization change reverses it with the same reference specimens. Cohort dependence and out-of-distribution extrapolation remain. There is some basal/squamous-associated expression, but this audit does not establish lung squamous carcinoma or prove that every discrepancy is technical batch.** Diagnosis remains inconclusive.

The requested work was to explain the reference switch, examine its genes, and improve comparison reliability. I added controlled model interventions, reference-source classification, gene-level attribution and external-cohort checks using existing matrices. All fitting/scoring was local and offline. No FASTQs, patient uploads, Yuga Bio or Modal. The prior classifier numerical artifacts are preserved.

## The decisive experiment: change the genes separately from the cohort

The original and replacement models select **only 175 genes in common out of 500**: 325 disappear and 325 enter. Selection uses four-class ANOVA, so a gene that strongly separates meningioma can displace one useful for the finer mesothelioma-versus-squamous distinction. The two meningioma sources change that competition.

| Controlled comparison | Logistic result | MESO minus LUSC decision margin |
|---|---|---:|
| Original UCSF cohort + original genes | MESO | +3.283 |
| UW replacement + reselected genes | LUSC | −1.837 |
| **UW replacement, keep original genes** | **MESO** | **+1.459** |
| **Original UCSF cohort, use replacement genes** | **LUSC** | **−4.717** |
| Use only the 175 shared genes, UCSF / UW | LUSC / LUSC | −1.898 / −1.212 |
| Remove meningioma: TCGA MESO / LUAD / LUSC | MESO | +6.214 |
| Direct TCGA MESO versus LUSC | MESO | +3.273 |
| Pool both meningioma sources | MESO | +6.149 |

Positive margins favor MESO over LUSC **within that model**. Their magnitudes are not calibrated confidence and should not be compared as probabilities. The reference-centroid model remains MESO in every listed comparison, including both shared-gene models. The algorithms therefore disagree in a feature-sensitive subset of comparisons.

This intervention isolates a feature-selection mechanism: the switch follows the gene set even when the meningioma training source is held fixed. It does not quantify what fraction of the underlying cohort difference is biological versus technical.

Matching UW to **183 meningiomas**, repeated with 20 deterministic random subsets, still gave **20/20 LUSC logistic calls and 20/20 MESO centroid calls**. Thus the larger replacement cohort's sample count alone does not explain the switch. These heavily overlapping subsets are sensitivity checks, not 20 independent experiments or a diagnostic confidence interval.

![Controlled comparisons and genes moving the margin](../results/lineage-sensitivity/reference_switch.png)

## A technical normalization change reverses the switch

The deposited UW matrix has a strong numeric signature of **genomic-span-based TPM**. Using the public GENCODE v39 transcript annotation, multiplying its linear TPM by gene spans produces an almost-integer count grid for approximately 99.6% of nonzero gene values. The same test using exon-union lengths fits poorly. The grid unit is inferred from the modal repeated positive span-weighted value per sample; small annotation-mismatch outliers are not used as the unit. This supports the length rule in the authors’ archived code. It does not distinguish raw from ComBat-seq-adjusted counts, since both may be integer-valued.

We then kept all **279 UW specimens and all other model inputs fixed**, and applied a reference-only perturbation:

`adjusted expression = log2((2^original_log_expression − 1) × genomic_span / exon_union + 1)`

Factors were available for **17,702 / 17,719** classifier genes; 17 unresolved genes retained factor 1. Exon unions merge all annotated exons on canonical chromosomes, requiring a unique chromosome per gene. This approximates an alternative gene-length convention; it does not recover transcript-specific effective lengths or establish the exact UCSF normalization. Renormalizing each sample to one million afterward would not change the ranks used here.

| Same UW specimens | Logistic result | MESO minus LUSC margin |
|---|---|---:|
| Original UW values, original selection | LUSC | −1.837 |
| Reweight lengths, rerun reference gene selection | **MESO** | **+2.067** |
| Reweight lengths, keep original UW-selected genes | LUSC | −0.913 |

The median absolute UW–UCSF rank difference falls from **0.0559 to 0.0138**, about **75%**. This is reduction in a descriptive between-cohort rank discrepancy, **not removal of 75% of batch effects**. The reversal with reselection is direct evidence that a plausible technical normalization choice can cause the classification change through gene selection and model fitting. It is stronger than simply observing that the studies cluster separately.

However, external MESOMICS logistic recognition falls from **102/109 to 98/109** after this perturbation. It is therefore a **mechanistic sensitivity experiment, not a validated repair**, and does not prove the alternative normalization is biologically correct. [Public GENCODE annotation](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV39.txt.gz), [archived TPM code](https://github.com/FredHutch/MeningiomaLandscape-HollandLab/blob/44d167de3f/code/Fig1_CombineDatasets_batchcorrection.R).

## Which genes move the answer?

We decomposed the same **MESO-minus-LUSC** decision contrast in both models, centered on one fixed TCGA median-rank profile. This avoids comparing the original MESO-versus-LUAD attribution with a different contrast. The decomposition exactly reconstructs the margin change.

| Source of change | Contribution to margin change |
|---|---:|
| Dropping 325 original genes | −5.549 |
| Adding 325 replacement genes | −2.272 |
| Reweighting the 175 shared genes | +1.646 |
| Change in the decision at the fixed reference anchor | +1.055 |
| **Total change** | **−5.120** |

Negative means toward LUSC. These are model associations relative to the chosen anchor, not causal gene effects; correlated genes can redistribute weight.

**Lost MESO-supporting evidence:** STX2, IRF6, RBBP8NL, SLC4A4, KLF2, CXCL17, TACSTD2, TMPRSS4 and CEACAM6 are among the dropped contributors. For example, low IRF6, TACSTD2 and CEACAM6 ranks help the original model separate this sample from its squamous references. Removing them erases that evidence; it does not create new tumor biology.

**New LUSC-directed contributions:** HNRNPA1L2, SNRPN, HNRNPA0, C6orf47, RBM43, PMF1 and EIF3CL enter the replacement model. Several concern RNA binding, processing or translation rather than a specific squamous lineage. SNRPN participates in pre-mRNA processing; HNRNPA1L2 has a predicted spliceosomal role. These annotations do not by themselves establish a technical artifact. [NCBI SNRPN](https://www.ncbi.nlm.nih.gov/gene/6638), [NCBI HNRNPA1L2](https://www.ncbi.nlm.nih.gov/gene/144983), [NCBI RBM43](https://www.ncbi.nlm.nih.gov/gene/375287).

**The important distribution check:** of the replacement model's 12 strongest individual contributions toward LUSC, **all 12 patient ranks are below every TCGA MESO reference; 11 are also below every TCGA LUSC reference**. SNRPN is the exception on the LUSC side, at its 1.25th percentile. UTP14C, HNRNPA1L2 and FAM187A have zero reported TPM. The model uses a small MESO–LUSC difference learned in the references and extrapolates it far outside both groups. This is poor evidence of ordinary squamous resemblance, although technical bias, unusual biology and tissue mixture are all possible causes of the outlying values. Zero TPM is not proof of deletion or gene loss.

CLDN4, FXYD3, LAD1, GRHL2, ESRP1 and RAB25 retain MESO-directed contributions in the replacement model. The flip is therefore not a uniform epithelial-marker shift.

## Is any squamous-like biology actually present?

There is a mixed pattern, separate from the algorithmic flip:

| Observation in patient RNA | Context in these references | Interpretation limit |
|---|---|---|
| KRT14 **832 TPM**, KRT17 **3,487 TPM** | Higher ranks than most MESO references; within the LUSC distribution | Supports a basal/keratin-associated program, not a lung-specific origin |
| KRT5 **379 TPM** | About the MESO median rank; below most LUSC references | Shared marker; cannot separate these cancers alone |
| TP63 **3.24**, SOX2 **2.05**, DSG3 **0.26 TPM** | TP63/SOX2 at LUSC 5.6th percentile; DSG3 below all selected LUSC | Does not form a typical coordinated squamous program in this comparison |
| CLDN4 **0.60**, TACSTD2 **0.28**, CEACAM6 **0.51 TPM** | Very low ranks, including below all selected LUSC | Evidence against the reference's usual epithelial pattern; assay bias and dedifferentiation remain possible |
| MSLN **253**, CALB2 **41.6**, WT1 **61.4 TPM** | Higher than most LUSC; variable positions within MESO | Mesothelial-compatible evidence, not specific proof |
| GFAP, MBP, PTPRC and COL1A1 are prominent | Brain, immune and stromal contributions are plausible | Bulk expression does not identify which cells express a gene |

Direct pathology studies find CK5/6 in both mesothelioma and lung squamous carcinoma, whereas claudin-4 and p40 provide more discriminatory protein evidence. Gene-level **TP63 is not an isoform-specific p40 assay**, and bulk RNA is not tumor-cell-localized immunohistochemistry. Claudin-4 is an epithelial marker rather than a lung-site marker. [Direct MESO–lung SCC study](https://doi.org/10.1111/his.13073), [claudin-4 specificity study](https://pubmed.ncbi.nlm.nih.gov/32333920/), [microdissected squamous RNA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4215031/).

![Patient and reference lineage-marker ranks](../results/lineage-sensitivity/marker_context.png)

The heatmap uses fractional ranks over the same 17,719 genes, with reference medians. It is not differential-expression significance, pathway activation or deconvolution. Brain admixture could affect ranks broadly; these results do not quantify a brain fraction or support subtracting one.

## How much looks like cohort or batch dependence?

A separate five-fold, training-only-feature-selection model distinguishes **UCSF versus UW meningioma source with 100% sample-held-out balanced accuracy**. The median absolute between-source rank shift is 0.056 across all genes, 0.103 in the original selected genes, and **0.185 in the replacement-selected genes**. The replacement gene list concentrates source differences.

That is clear **cohort dependence**, not an estimate of “100% batch effect.” The sources differ in both measurement and case selection:

- UCSF: TruSeq RNA v2, HiSeq4000 single-end 50-base reads, HISAT2/featureCounts, fresh-frozen specimens; discovery selection enriched higher-grade tumors and lower-grade tumors with long follow-up.
- UW/Fred Hutch: stranded mRNA, NovaSeq6000 paired-end 50-base reads, STAR/HTSeq with GENCODE v39, fresh-frozen specimens and RIN filtering. Different institutions, collection eras and biological composition can also matter. The supplemental cohort plot suggests more specimens taken at recurrence in UW than UCSF (approximately 30% versus 16%; visual estimates, not audited counts for our adult subset). Prior-treatment distributions for these columns remain unresolved. [Supplemental Figure S1C](https://pmc-oa-opendata.s3.amazonaws.com/PMC11228955.1/mmc1.pdf#page=2).

[UCSF primary methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9374001/), [UW landscape study](https://doi.org/10.1016/j.xgen.2024.100566).

**Correction to the prior report:** the downloaded UW/Fred Hutch file contains 279 samples and is consistent with log2(TPM+1). Its inverse-transformed columns sum to one million. The published combined 1,298-sample landscape used ComBat-seq followed by variance-stabilizing transformation, and included the UCSF cohort. That final combined landscape is not the same object as this GEO TPM file. The earlier preprint described corrected counts converted to TPM, making a corrected origin plausible, but the exact supplement-generation recipe was not located. **Whether this exact TPM matrix was made from corrected counts is unverified.** The older result identifier `UW_corrected_stress` is a historical label, not proof of correction. [Earlier preprint](https://www.biorxiv.org/content/10.1101/2024.02.23.581766v1), [published analysis code](https://github.com/FredHutch/MeningiomaLandscape-HollandLab/blob/main/code/fig1.batchcorrection_vst.Rmd), [GEO processing metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7998943).

The length-based experiment above now makes this a tested technical mechanism: the archived gene-span normalization rule has a strong numeric fingerprint in the exact UW file, and an approximate change of that rule reverses the result after feature reselection. Its exact upstream batch-correction status and the appropriate final harmonization remain unresolved.

Ranks over a common gene universe are invariant to a monotonic log transform or a uniform sample-wide TPM scaling factor. Thus different TPM denominators alone do not explain this result. Gene-specific quantification, annotations, zero patterns, sample biology and composition can still change ranks. Blind ComBat adjustment cannot identify which source-confounded differences are safe to remove.

## What improves reliability—and what does not yet?

Removing the top 20% or 50% of genes with the largest **reference-only** MEN source rank shifts makes both versions call MESO. This supports the sensitivity mechanism, but does **not** establish a better classifier. External performance exposes why:

| Model / intervention | External MESOMICS logistic correct / 109 |
|---|---:|
| Original | 89 |
| UW replacement | 102 |
| UW with original fixed genes | 40 |
| UCSF with replacement fixed genes | 41 |
| Pool both MEN sources | 98 |
| UW length reweighting + reselection | 98 |
| Remove top 20% source shifts: UCSF / UW | 80 / 98 |
| Remove top 50% source shifts: UCSF / UW | 62 / 75 |
| TCGA three-class, no MEN | 106 |
| TCGA MESO versus LUSC only | 107 |

**Restoring the original patient label is not validation.** Some changes that restore MESO perform worse on known mesotheliomas. Shared-gene models still call the patient LUSC despite recognizing 103/109 and 101/109 external mesotheliomas. This preserves the biological uncertainty rather than choosing a convenient model.

The direct binary model has 99.4% sample-held-out balanced accuracy within TCGA, but external sensitivity alone cannot establish specificity. The tiny external Treehouse set includes just one LUSC and one MESO; both binary calls are correct, an inadequate independent specificity sample. Six LUAD and two MEN examples are outside that binary model's scope and are flagged as such in the output. No confidence threshold has been externally calibrated. Neither a pooled model nor a filtered model is promoted to a clinical replacement.

A more reliable next stage should proceed in this order:

1. **Resolve exact reference provenance and donor/sample links.** Confirm the full UW TPM export recipe and exact UCSF length rule, prior treatment and grade/subtype metadata; use the demonstrated length sensitivity to guide harmonization. Prefer processed counts from both studies re-expressed with matched annotation/length handling where feasible; this need not involve FASTQs. Counts cannot undo every library/alignment difference.
2. **Build study-balanced reference contrasts.** Retain the same-processing TCGA MESO-versus-LUSC contrast as a transparent supporting analysis. Add substantial independent LUSC and LUAD cohorts, plus independent adult MEN and more competing diagnoses. Both disease and study need replication, so source effects are not synonymous with a label.
3. **Select and validate on studies, not on this case.** Use hierarchical or pairwise lineage contrasts, feature stability across studies, and leave-one-study-out validation. Fit transformations and feature selection within training partitions. Predefine performance/abstention criteria before looking at patient changes. Include breast, bladder, sarcoma and relevant CNS mimics as explicit outside-class challenges.
4. **Test mixture and assay sensitivity.** Use reference-driven brain/immune/stromal mixing experiments and compatible deconvolution references, without claiming inferred cell fractions as ground truth. Same-sample assay-bridge data would distinguish technical shifts more directly than another batch-correction algorithm.
5. **Reconcile RNA with tumor-localized pathology.** Review the actual epithelial/mesothelial and squamous markers and morphology with the pathology team; RNA percentages cannot substitute for stains. This audit alone does not resolve the Caris–Brigham disagreement or imply VT3989 sensitivity.

## Outputs and reproducibility

The public GENCODE v39 annotation is cached as `references/lineage/gencode_v39_transcripts.tsv.gz` (source URL above, SHA256 recorded and checked in the script).

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python analysis/lineage_sensitivity.py` from the project root. The follow-up is explicitly post-hoc: it diagnoses an observed instability. Patient values are never used to fit feature selection, coefficients or reference-source filters; the candidate comparisons are not independent confirmatory tests. The original model scores are reproduced before outputs are accepted.

- [Summary](../results/lineage-sensitivity/summary.json) · [controlled comparisons](../results/lineage-sensitivity/controlled_comparisons.tsv)
- [Every gene's contributions and reference context](../results/lineage-sensitivity/gene_switch_evidence.tsv) · [selected marker context](../results/lineage-sensitivity/lineage_marker_context.tsv)
- [Equal-size repeats](../results/lineage-sensitivity/equal_size_repeats.tsv) · [reference cross-validation](../results/lineage-sensitivity/reference_cv.tsv)
- [Derived gene lengths](../results/lineage-sensitivity/reference_gene_lengths.tsv) · [Per-sample length-rule check](../results/lineage-sensitivity/length_fingerprint.tsv)
- [External predictions, with represented-label flags](../results/lineage-sensitivity/external_predictions.tsv) · [input/output hashes](../results/lineage-sensitivity/manifest.json)

Sample-level cross-validation does not establish donor independence where recurrent-sample links are missing. The case's assay mismatch, brain site, cell mixture, outlying expression and limited competing labels remain unresolved.
