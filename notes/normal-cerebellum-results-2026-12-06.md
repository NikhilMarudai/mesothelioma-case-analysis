# Normal cerebellum: does the TEAD signal remain unusual?

Research checkpoint, December 6, 2026. Existing July 13 pretreatment brain RNA, CASE. The specimen catalog records a left cerebellar resection; the exact anatomical layer and match between the sequenced aliquot and reviewed pathology sections remain unresolved. No FASTQs, Yuga Bio/Modal, patient uploads, batch correction or deconvolution were used.

## What this adds

**The case's broad TEAD482 score exceeds every selected normal reference in both cerebellar sampling categories.** It remains above all selected normals after removing its ten largest positive contributions and after excluding E2F, G2M-checkpoint and EMT genes. This makes the hypothesis that the measured profile simply resembles ordinary sampled normal bulk cerebellum less plausible. It does not identify the expressing cells, distinguish tumor from reactive tissue, establish a TEAD-specific disease mechanism, resolve the diagnosis or predict drug response.

The reference changes the meaning of individual genes: **CTGF and CYR61 are high versus normal cerebellum, despite being relatively low versus mesothelioma. GFAP and RBFOX3 show the reverse pattern.** Both comparisons can be true. The prior mesothelioma comparison remains unchanged; “low canonical targets” meant low against those tumor references, not low against every tissue.

## Compatibility assessment before scoring

Outcome: **usable for exploratory comparison; patient and normals are not demonstrated to be batch-harmonized.**

| Dimension | Checked / handled | Remaining limitation |
|---|---|---|
| Anatomical comparator | GTEx Brain – Cerebellum and Brain – Cerebellar Hemisphere, kept separate | No matched adjacent tissue; no exact patient layer, gray/white composition or aliquot mapping |
| Reference processing | UCSC Toil RSEM gene TPM, expression metadata version 2016-09-03; GENCODE v23 probemap | Historical release chosen for common public-reference processing, not the newest GTEx release; not assumed equivalent to the vendor assay |
| Units | Reference log2(TPM+0.001) inverted to linear TPM; log2(TPM+1) used for standardized targets | TPM and rank scoring do not remove capture, preservation, gene-length or composition bias |
| Numerical precision | Public zero encoded as −9.966 explicitly restored to zero; case log rounding to three decimals tested | Reference values have finite precision; tiny apparent differences must not be overinterpreted |
| Gene coverage | 249 positive + 233 negative TEAD effectors; all 22 Wang targets; all 570 panel genes | Cancer-derived signatures are not calibrated activation assays for normal brain cells |
| Duplicate mappings | 573 Ensembl features map to 570 symbols; PIK3R3, PIK3R2 and TUBB3 feature TPMs summed before logging | Alternate dominant-feature mapping tested; patient annotation details remain unknown |
| Donors | One lexicographically first sample per donor per category, selected before looking at scores | No sample-level RIN/age/ischemic-time quality selection; those fields are absent from the downloaded phenotype |
| Clinical specimen | July pretreatment vendor TPM export preserved unchanged | Library selection/capture, quantifier, annotation, preservation and RNA-quality matching remain unresolved |

The downloaded expression slice is a targeted 570-gene panel, not a whole-transcriptome reference. It cannot support global RNA-quality assessment, full-transcriptome batch diagnostics or deconvolution. No quality matching is claimed from the “Normal Tissue” label alone.

[UCSC dataset metadata](https://toil.xenahubs.net/download/TcgaTargetGtex_rsem_gene_tpm.json), [phenotype download](https://toil.xenahubs.net/download/TcgaTargetGTEX_phenotype.txt.gz), [GENCODE probemap](https://toil.xenahubs.net/download/probeMap/gencode.v23.annotation.gene.probemap), [UCSC reference documentation](https://ucsc-xena.gitbook.io/project/faq/advanced-data-and-datasets).

## Reference selection and independence

| Category | Candidate samples | Selected samples / distinct donors within category |
|---|---:|---:|
| GTEx Brain – Cerebellum | 119 | 112 |
| GTEx Brain – Cerebellar Hemisphere | 97 | 96 |
| Toil TCGA primary mesothelioma, processing comparison | 87 | 87 |

**65 normal donors occur in both brain categories; there are 143 distinct normal donors overall.** These are two related sampling categories within one project, not 208 independent donors or two independent replications. No pooled normal percentile is used. The public metadata do not establish an exact left-sided, layer-matched anatomical control.

The 87 TCGA mesotheliomas supply a processing comparison with our previous Treehouse analysis. These are the same donors, not another independent tumor cohort. Spearman correlation of TEAD scores is 1.000; median absolute score difference is 0.00000862. This supports implementation/mapping consistency between the public matrices. It does not establish patient-vendor comparability to either matrix.

## Broad TEAD results

The case score is **0.139812**, identical to the earlier analysis. The score is the mean fractional rank of 249 positive effectors minus the mean fractional rank of 233 negative effectors, ranking within their 482-gene union. The same fixed definition is used for patient and reference samples. A negative score is not a measurement of “negative pathway activity”; its biological baseline depends on tissue.

| Reference | Donors | Median | 5th–95th percentile score range | Highest reference score | Case position |
|---|---:|---:|---:|---:|---|
| Normal cerebellum | 112 | −0.07738 | −0.08598 to −0.05981 | −0.00204 | Above all 112 |
| Normal cerebellar hemisphere | 96 | −0.07411 | −0.08097 to −0.05638 | −0.02072 | Above all 96 |
| TCGA mesothelioma, Toil | 87 | 0.05829 | 0.00651 to 0.14328 | 0.18054 | 94.3rd percentile; 5 references higher |

![TEAD distributions: case versus normal cerebellar categories and Toil mesothelioma](../results/normal-cerebellum/tead_distributions.png)

“Above all” is a finite-reference observation, not a p-value, diagnostic probability, universal normal upper bound or drug-response estimate. Tissue lineage and neuronal differentiation can shift a cancer-derived signature even without disease-specific TEAD activation. The contrast with normal brain is larger than the contrast with mesothelioma and is not automatically more specific evidence for TEAD dependence.

## Sensitivity and gene-level context

| Broad-score sensitivity | Cerebellum case percentile | Cerebellar hemisphere case percentile |
|---|---:|---:|
| Original 482 genes | 100.0 | 100.0 |
| Remove five largest positive contributions | 100.0 | 100.0 |
| Remove ten largest positive contributions | 100.0 | 100.0 |
| Exclude E2F, G2M and EMT genes (196 positive / 227 negative retained) | 100.0 | 100.0 |
| Alternate dominant-Ensembl-feature mapping | 100.0 | 100.0 |
| Round patient log2(TPM+0.001) to three decimals | 100.0 | 100.0 |

Contributors are selected separately against each reference; both case and references are rescored after gene removal. These deliberately selected, shortened signatures are descriptive stress tests, not validated replacement biomarkers or simulations of treatment. The largest contribution against normal cerebellum is low expression of a negative-set gene, VSNL1; other leading terms include low PIK3R3 and MLLT11 and high CPA4. Thus the result is not simply “all TEAD target genes are high.” Gene membership is not proof of regulatory direction in this specimen.

Wang22 and the four-target average (CTGF, CYR61, ANKRD1, AMOTL2) also exceed every selected normal in both categories. Their mean gene-wise Z scores are respectively 7.31 / 7.55 and 6.20 / 7.83 (cerebellum / hemisphere). These are **averages of separately standardized genes, not standard-normal test statistics**, and can become large when normal-tissue variability is small or cell composition differs. Each reference is standardized separately with the patient excluded; these magnitudes are not directly comparable to a tumor-calibrated Z score.

| Gene | Case TPM | Normal cerebellum median TPM | Case percentile: cerebellum | Hemisphere | Toil MESO |
|---|---:|---:|---:|---:|---:|
| YAP1 | 173.49 | 4.71 | 100.0 | 100.0 | 100.0 |
| WWTR1 / TAZ | 255.09 | 3.97 | 99.1 | 100.0 | 100.0 |
| ANKRD1 | 137.33 | 0.32 | 100.0 | 100.0 | 97.7 |
| CTGF / CCN2 | 63.95 | 4.47 | 100.0 | 100.0 | 41.4 |
| CYR61 / CCN1 | 51.39 | 4.07 | 99.1 | 100.0 | 19.5 |
| GFAP | 98.24 | 802.86 | 0.9 | 0.0 | 100.0 |
| RBFOX3 | 7.56 | 373.90 | 0.9 | 0.0 | 100.0 |
| PTPRC | 95.92 | 0.49 | 100.0 | 100.0 | 100.0 |
| CD68 | 265.05 | 5.16 | 100.0 | 100.0 | 89.7 |

![Reference-specific gene percentiles](../results/normal-cerebellum/gene_context.png)

PTPRC/CD68 elevation against normal cerebellum motivates testing an immune/myeloid contribution, while low GFAP/RBFOX3 versus normal bulk brain is compatible with a tissue profile dominated by something other than ordinary brain. Neither establishes cell fractions. High RNA in a gene is not a mutation, protein localization measurement or dependency assay. NUAK2 remains near the bottom of both normal references (1.8 / 2.1 percentiles), so a uniform canonical-feedback model remains unsupported.

## What is resolved, and what remains open

- **Supported:** this bulk profile has a much higher TEAD signature score than the sampled normal cerebellar bulk profiles, using a fixed score and complete feature coverage. The finding survives the specified sensitivity analyses.
- **Not resolved:** whether the high score comes from malignant cells, reactive glia, immune/stromal/vascular cells, different tissue composition, assay effects, or a combination. Healthy bulk cerebellum is not a reference for reactive tumor-adjacent brain or every constituent cell type.
- **Not resolved:** how much of this is TEAD-specific activation rather than a broader tumor-versus-neural lineage contrast. The signature was not clinically calibrated for this use.
- **Not resolved:** the Caris/Brigham diagnostic disagreement, validated LATS1/LATS2 function, drug sensitivity, or December disease state. July RNA predates systemic treatment.

The next computational step is a donor-aware cerebellar cell-type/reference feasibility pilot, including astrocytes/Bergmann glia, neurons, oligodendroglial cells, microglia/macrophages and vascular cells, then reactive brain-metastasis references and plausible malignant alternatives. Validate mixtures on held-out donors, retain unexplained residuals, and repeat fitting without the TEAD assessment genes. A normal-only mixture model must not be forced to explain a tumor. Independent tumor-localized nuclear YAP/TAZ and target measurements remain the stronger source test.

Uniform public processing does not remove all technical differences, and one patient in a separate vendor assay does not provide an identifiable patient-batch correction. See [cross-study RNA-seq harmonization](https://www.nature.com/articles/sdata201861) and [confounded-design limitations](https://www.nature.com/articles/s41467-020-16905-2). No artificial batch correction or patient-derived calibration was applied.

## Reproduce and inspect

From the workspace: `.venv/bin/python analysis/fetch_normal_cerebellum.py` fetches/caches only public metadata and reference expression. `.venv/bin/python analysis/normal_cerebellum.py` runs offline on those caches and the existing patient TPM file. No patient values or identifiers are sent in reference queries.

The analysis checks finite values and complete signatures, donor uniqueness within category, exact agreement with the old case score, an independent pairwise implementation for all 296 profiles (295 references plus case), and TPM/log rank invariance. Maximum pairwise score discrepancy is below 1e-15. Duplicate-feature mapping changes no normal outlier conclusion. Code/input/output hashes are retained.

- [Score summary](../results/normal-cerebellum/score_summary.tsv) · [sample scores](../results/normal-cerebellum/sample_scores.tsv)
- [Gene measurements](../results/normal-cerebellum/gene_evidence.tsv) · [contributions](../results/normal-cerebellum/contributions.tsv) · [sensitivity tests](../results/normal-cerebellum/sensitivity.tsv)
- [Compatibility assessment](../results/normal-cerebellum/compatibility.json) · [validation](../results/normal-cerebellum/validation.json) · [provenance](../results/normal-cerebellum/manifest.json)
- [Same-donor processing comparison](../results/normal-cerebellum/tcga_processing_bridge.tsv) · [sample selection](../references/normal-cerebellum/sample_selection.tsv) · [gene mapping](../references/normal-cerebellum/gene_mapping.tsv) · [reference fetch manifest](../references/normal-cerebellum/fetch_manifest.json)

This addition leaves the original tumor-cohort calculations and input matrix unchanged.
