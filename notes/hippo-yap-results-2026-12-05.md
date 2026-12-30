# Hippo–YAP analysis: first computational results

> **Superseded in part (December 28, 2026).** The RNA library is hybrid capture with ~720 panel genes inflated about six-fold, and on this sample 38–44% of random gene sets reach an extreme percentile of a mesothelioma cohort. The TEAD score percentiles below cannot be distinguished from an arbitrary gene set, and the Wang22 "above all 87 TCGA tumours" statement does not survive assay-robust handling. Raw values for panel genes (YAP1, NF2, BAP1, CCND1 and others) are not interpretable. See [the case report](case-report-2026-12-28.md) and [drug pathways, section 0](drug-pathways-2026-12-28.md).

**Normal-reference update, December 6:** [Normal cerebellum results](normal-cerebellum-results-2026-12-06.md) now add 112 cerebellum and 96 cerebellar-hemisphere donor comparisons (143 unique donors overall). The case exceeds every selected normal TEAD score. This does not establish tumor-cell origin or resolve vendor/reference batch effects. Original numerical results below remain unchanged.

**December 6 interpretation update:** See [the gene-level audit](hippo-gene-mechanisms-2026-12-06.md). Original scores are reproduced unchanged. Wang22 is concentrated in RBMS3/DOCK5/AXL/PTPN14/ASAP1; the broad TEAD score is more distributed and partly reflects low negative effectors. The low averaged immune proxy below must not be read as low total immune content: PTPRC is high while T-cell markers are low. Fibroblast-marker averages also hide discordance. None of these proxies determines cell fractions or excludes a nonmalignant source.

Analyzed 2026-12-05. Specimen: July 13, 2026 brain metastasis, Caris CASE. Research analysis, not a diagnostic or drug-response assay.

**Conclusion:** The broad YAP/TAZ–TEAD effector signature is high relative to two independent mesothelioma cohorts. This supports investigating TEAD biology. It does not establish that tumor cells are the source, that Hippo kinases are functionally disabled, or that VT3989 will work. The smaller target signature and individual canonical targets are discordant; brain-associated expression and platform differences are material limitations.

## Input and compatibility

The supplied gene table contains 59,960 unique symbols, 28,662 nonzero TPMs, and total TPM 1,000,000.000007. File SHA256: `d79d9f534e22ed9ccbcbb734e243baba52dc38307a652b956767469fb67baa20`. It was obtained unchanged from the family's [pinned repository]([private link removed]). Fractional NumReads are not treated as raw integer counts. Vendor STAR log reports 23,209,264 input read units, 82.37% uniquely mapped, 10.72% multimapped and 0.27% mismatch rate. This supports mapped RNA availability, not expression comparability or FFPE quality certification.

**Compatibility outcome: usable for exploratory scores; not established for calibrated clinical outliers or a native CARE run.** Exact library selection/capture, strandedness, quantifier/version, annotation and UMI/deduplication rules remain unresolved for this export. TPM normalization and rank scoring do not remove capture or gene-length biases. No raw FASTQ re-quantification was performed. Known histologic tumor content (~65% nuclei) is not an RNA fraction and was not used to divide expression values.

## References and methods

1. **Treehouse Tumor Compendium 25.01 PolyA:** 87 adult TCGA mesotheliomas, one specimen per donor; RSEM log2(TPM+1), 58,581-gene reference. Excluded the additional pediatric mesothelioma. The ribodepleted release has no mesotheliomas. Downloaded a targeted panel across 9,806 TCGA specimens for additional context; pan-cancer rankings are not tissue-of-origin classification. [UCSC data documentation](https://public.gi.ucsc.edu/~ekephart/public-data/)
2. **Independent MESOMICS:** 109 selected RNA specimens, one per donor using the study's selected Sample field. Selected sample MESO_054_T was excluded if present, following the authors' preprocessing exclusion; it was not an eligible selected RNA column. Multiregional duplicates were excluded. Histology: 71 epithelioid, 25 biphasic, 13 sarcomatoid. Downloaded the three public gene-FPKM matrices and clinical/purity metadata at commit `f127e82ce0ff37a218890514c63b0af9713fa327`. Converted FPKM to TPM using the sum across all quantified genes before symbol restriction. Used HGNC stable Ensembl mappings and previous symbols; files and hashes are retained. This is another cross-platform primary-tumor comparison, not a matched brain-metastasis control. [Primary study](https://www.nature.com/articles/s41588-023-01321-1), [public data](https://github.com/IARCbioinfo/MESOMICS_data/tree/f127e82ce0ff37a218890514c63b0af9713fa327/phenotypic_map/MESOMICS)

The published Calvet “TEAD-500” list actually contains **482 effectors: 249 positive and 233 negative**. All were resolved in both cohorts and the case, including CCN1/CYR61, CCN2/CTGF and other renamed symbols. Score = mean fractional rank of positive effectors minus mean fractional rank of negative effectors, ranking within their union. Monotonic TPM/log transforms preserve this score. No normal-tissue activation threshold was imported. [Calvet paper and supplement](https://link.springer.com/article/10.1186/s12885-022-09686-y), [authors' subsequent scoring implementation](https://github.com/owkin/HE2TEAD/blob/4250cf1e00c9318387eacf6691e8d5e75e43d1f1/he2tead/preprocessing/signature_computation.py)

The Wang22 score uses all 22 published targets: mean gene-wise Z score of log2(TPM+1), with the mean/SD estimated separately in each reference cohort, excluding the case. This adapts the publication's RSEM-based normalization and is labeled exploratory. Four-target and cell-marker averages are investigator-selected sensitivity measures, not validated classifiers. [Wang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6326181/)

## Measured results

Percentiles are empirical reference ranks, not probabilities, significance levels or drug-response predictions. “Above all” means above these finite reference samples only.

| Measurement | Treehouse TCGA, n=87 | MESOMICS, n=109 |
|---|---:|---:|
| Broad TEAD score (case = 0.139812) | 94.3rd percentile | 96.3rd percentile |
| Wang22 target score | Above all 87; Z-average 1.287 | 88.1st percentile; Z-average 0.598 |
| Four classic targets: CTGF, CYR61, ANKRD1, AMOTL2 | 80.5th percentile | 39.4th percentile |
| Fibroblast/ECM proxy | 56.3rd percentile | 51.4th percentile |
| Immune proxy | 25.3rd percentile | 21.1st percentile |
| Proliferation proxy | 87.4th percentile | 78.0th percentile |
| Astroglial and neuronal proxies | Both above all references | Both above all references |
| Epithelial proxy | 3.4th percentile | 6.4th percentile |

Histology matters. Broad TEAD ranks at the 98.2nd percentile among 57 TCGA epithelioid tumors and above all 71 MESOMICS epithelioid tumors. It is less unusual among sarcomatoid tumors: 76.9th percentile in MESOMICS (n=13); TCGA has only two sarcomatoid cases, too few for a stable comparison. The patient's mesothelioma-NOS label does not justify assuming epithelioid histology or pleural origin.

Robustness checks:

- Removing all Hallmark E2F, G2M-checkpoint and EMT genes from the TEAD signature leaves 196 positive and 227 negative genes. Case percentile remains **95.4 / 97.2** in TCGA / MESOMICS. These exclusions are sensitivity analyses, not replacement validated signatures; removing EMT can also remove real tumor biology. [MSigDB source GMT](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/h.all.v2025.1.Hs.symbols.gmt)
- Exploratory regression on fibroblast, immune and proliferation proxies leaves TEAD residual percentiles **90.8 / 95.4**, and Wang22 residual percentiles **above all / 83.5**. Each model is trained on its reference only, with leave-one-out reference residuals. This is statistical association adjustment, not deconvolution. Brain proxies were deliberately not extrapolated through a pleural-reference regression because the case lies beyond their reference range.
- In TCGA, removing any one Wang22 gene still leaves the case above all references. Clipping per-gene Z scores to ±3 gives the 97.7th percentile. Thus a single extreme gene is not solely responsible, although cohort/platform effects remain.
- Same-donor TCGA TEAD scores correlate with the authors' released scores at **Spearman rho=0.9951, n=87**. This checks implementation/quantification consistency; it is not independent biological replication. The independent replication is MESOMICS.

## Genes beyond YAP1 and TAZ

All 482 effectors, Wang22 genes, 37 upstream/core/regulatory components and additional related outputs were inspected; the complete gene table contains both reference percentiles. Expression is not a functional assay or a mutation call.

| Gene | Case TPM | TCGA percentile | MESOMICS percentile | Interpretation |
|---|---:|---:|---:|---|
| YAP1 | 173.49 | Above all | Above all | High transcript; nuclear activity not established |
| WWTR1 / TAZ | 255.09 | Above all | 99.1 | Same caveat |
| ANKRD1 | 137.33 | 97.7 | 95.4 | Concordant downstream elevation |
| AXL | 564.97 | Above all | Above all | Target-associated, not YAP-specific |
| MYOF, DOCK5, RBMS3, PTPN14 | See gene table | Above all | Above all | Multiple elevated Wang22 members; not cell-type-specific |
| CCN2 / CTGF | 63.95 | 41.4 | 7.3 | Not elevated; discordant classic target |
| CCN1 / CYR61 | 51.39 | 19.5 | 2.8 | Not elevated; discordant classic target |
| AMOTL2 | 69.15 | 56.3 | 28.4 | Not elevated |
| SERPINE1 | 26.75 | 29.9 | 9.2 | Not elevated |
| CCND1 | 18,580.23 | Above all | Above all | Striking but not specific to TEAD |
| MYC | 1,638.61 | Above all | Above all | Likewise nonspecific |
| LATS1 | 7.64 | 94.3 | 41.3 | Highly cohort-dependent expression |
| LATS2 | 18.69 | 92.0 | 35.8 | Expression cannot resolve kinase function |
| NF2 | 619.79 | Above all | Above all | Does not prove intact Merlin protein/function |

The previously reported research LATS1 truncation and LATS2 G960R remain mechanistic leads. This analysis did not independently validate those variants, their somatic status, allelic phase or functional effect. High LATS/NF2 RNA does not override a potentially damaging variant or prove pathway suppression. Conversely, expression cannot establish that LATS2 G960R is damaging.

## Tumor versus cell mixture

The results argue against a simple explanation of “unusually large fibroblast or immune content”: those marker proxies are not high, and TEAD ranking survives marker/program exclusions. In MESOMICS, TEAD scores correlate positively with pathological purity (rho=0.353) and RNA-estimated purity (rho=0.252), so high TEAD is not generically a low-purity artifact in that cohort. These associations do not assign the patient's signal to tumor cells.

**Tumor-cell origin is unresolved.** Brain markers exceed all pleural references, compatible with sampled brain/reactive glia, tumor-associated neural programs or technical effects. Low epithelial-marker expression also makes a simple epithelial-tumor/fibroblast decomposition unsafe. A few-marker proxy is not a cell-fraction estimate. No healthy-brain reference, mesothelioma single-cell reference, validated deconvolution or spatial localization was run. Bulk RNA cannot distinguish a modest number of very active stromal cells from tumor-cell expression without further evidence.

## What would materially strengthen the finding

1. Confirm the RNA library/quantification details and re-quantify available FASTQs against a matching annotation/pipeline. Rank scores reduce normalization sensitivity but do not solve capture bias. Native CARE requires compatible RSEM inputs; this is Treehouse-referenced analysis, not a completed CARE pipeline run.
2. On the analyzed block, obtain pathologist-reviewed nuclear YAP/TAZ staining in morphologically identified tumor cells, with Merlin and appropriate controls if feasible. Spatial RNA or multiplex staining for selected targets plus tumor, astroglial and fibroblast markers would directly address localization.
3. Verify LATS1/LATS2 variants and allele-specific copy number, then assess functional consequences. RNA-level abundance alone cannot do this.
4. If viable tumor material exists, a controlled TEAD-inhibitor experiment should measure both target-program suppression and tumor-cell viability, with dose-response, vehicle and appropriate comparison controls. Target engagement without viability loss would distinguish activity from dependence.

The drug under discussion is **VT3989**. These data justify mechanistic follow-up; no validated signature cutoff here predicts VT3989 response, and no treatment recommendation or eligibility conclusion follows from this analysis. Prior trial-context research is separate from these RNA results.

## Reproduction and files

Run from the project directory with `.venv/bin/python`, in order: `analysis/run_hippo.py`, `analysis/check_scores.py`, `analysis/mesomics_scores.py`, `analysis/sensitivity.py`, `analysis/finalize_report.py`. `analysis/fetch_mesomics.py` obtains pinned public matrices. Reference files, downloaded signatures, sample-level outputs, coverage, correlations, author-score checks, software versions and SHA256 manifests are retained under `references/` and `results/hippo/`. No patient expression was uploaded to a public scoring service; Xena requests contained only public reference sample IDs and gene names. No classifier was run in this Hippo-focused pass.

Validation included full signature coverage, numeric input checks, donor uniqueness, identical case TEAD score under both reference mappings, an independent pairwise calculation of the rank-score formula, same-donor author-score concordance, and visual inspection of the plotted output. No Git repository exists in this folder, so no commit was made.

## Addendum: meeting transcript context

The full December 1 Wispr call was subsequently archived and reconciled in `notes/wispr-context-update-2026-12-05.md`. It does not change the computed scores. Family-reported treatment began in September, so the July brain RNA is a pretreatment snapshot, not a measurement of current disease. No pleural primary was reported identified; pleural reference cohorts therefore remain comparators rather than confirmation of origin. Preserved live cells in India could enable functional follow-up, but their site/date, tumor content, treatment exposure and viability require confirmation. Approximate Ki-67 60–65% was discussed but is not independently verified pathology.

## Superseding diagnostic-context addendum — December 5 latest email review

Original Brigham November 20 review now retrieved: July brain lesion classified as metastatic poorly differentiated carcinoma, with uncertain primary in clinical history. Caris favors mesothelioma; November Tata station-7 histology suggests atypical mesothelial proliferation and advises further diagnostic characterization. Thus MESO reference scores remain valid numerical comparisons but are not conditional on a unanimously settled mesothelioma diagnosis. See `catalog/README.md` for source reconciliation. November node MTAP protein loss is directly documented; it is a different specimen from the July RNA. No expression or variant computations were rerun in this inventory pass.
