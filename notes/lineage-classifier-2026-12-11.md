# RNA lineage classifier: meningioma, mesothelioma or lung cancer?

Research checkpoint, December 11, 2026. Existing July pretreatment brain-specimen TPM export; no FASTQs, patient uploads or Yuga Bio/Modal. **Result: inconclusive, with a mesothelioma resemblance signal.** This is a newly built exploratory comparison, not a clinically validated tissue-of-origin assay.

**Follow-up:** [Reference-switch audit](lineage-reference-sensitivity.md) isolates feature selection as the main mechanism and examines out-of-distribution genes. Correction: the exact UW/Fred Hutch TPM file’s batch-correction status is unverified; the published combined landscape was corrected. Historical output labels containing `UW_corrected` do not establish correction of this file.

## What the patient result says

Both primary classifiers rank **mesothelioma first** among the four represented classes. The reference-centroid correlations are:

| Reference class | Patient correlation |
|---|---:|
| Mesothelioma (MESO) | 0.715 |
| Lung squamous carcinoma (LUSC) | 0.594 |
| Lung adenocarcinoma (LUAD) | 0.565 |
| Meningioma (MEN) | 0.027 |

These values are correlations, **not diagnosis probabilities**. The separate regularized logistic model also ranks MESO first; its runner-up is LUAD. Its decision scores are retained in the downloadable table, without converting them into misleading patient probabilities.

**A diagnosis is not assigned.** The patient fails the prespecified internal similarity/margin check, but the same check also rejects every sample in the two large external cohorts. That is evidence of failed cross-study calibration, not evidence that this patient necessarily has a different cancer. A reference-replacement stress test also changes the logistic model's answer to LUSC. Meningioma is less similar in the primary comparison, but cannot be excluded by this model.

![Held-out classification and patient reference resemblance](../results/lineage/classifier_summary.png)

## References and compatibility

| Role | Data | Samples used | Limitation |
|---|---|---:|---|
| Meningioma development | UCSF GSE183653, linear TPM | 183 adults from 185 samples | PolyA, frozen tissue, HISAT2/featureCounts; distinct from the vendor assay. Patient linkage for recurrent specimens is not available in the downloaded metadata. |
| Mesothelioma development | Treehouse TCGA MESO | 87 unique donors | Primary tumors; common public processing does not harmonize the patient's assay. |
| Lung development | Treehouse TCGA LUAD / LUSC | 160 / 160 unique donors | Deterministic seed-41 samples; not a pan-lung classifier. |
| Mesothelioma external test | MESOMICS | 109 unique selected donors | Independent study; FPKM converted using all genes before restriction. |
| Meningioma cross-study stress | UW/Fred Hutch GSE252291 | 279 samples | The exact TPM file’s correction status is unverified; the published combined landscape used batch correction. Treat as a cross-study stress test with unresolved processing provenance. |
| Small external Treehouse set | Non-TCGA lung, MEN and MESO | 10 samples | Only two MEN cases, one age six and one age unknown; repeats inferred from sample-ID stems when donor IDs are unavailable. |
| Outside-class challenge | TCGA breast / bladder cancers | 20 / 20 donors | Tests forced misclassification into the four available labels; not a comprehensive unknown-class benchmark. |

Sources: [GSE183653](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183653), [GSE252291](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252291), [meningioma landscape study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11228955/), [MESOMICS](https://www.nature.com/articles/s41588-023-01321-1). GEO series/sample metadata and processed expression files are cached locally. The prior meningioma risk-score repository was reviewed, but a prognosis-within-meningioma model is not a diagnosis classifier and was not used as one.

**Coverage:** 17,719 shared protein-coding genes after reference annotation harmonization and exclusion of 25 symbols absent from the patient export. Absence was never treated as zero. Feature availability was checked before fitting; patient expression values were not used for selecting discriminative genes, fitting models or thresholds. Duplicate symbols in the linear UCSF TPM matrix were summed before logging. The UW log-scale matrix was not treated as linear TPM.

The reference slice extends well beyond the old 570-gene Hippo panel. Full sample rankings reduce scale sensitivity, but cannot remove gene-specific assay bias, class/study confounding, preservation differences or brain admixture. The normal-cerebellum work was not used to subtract a presumed brain fraction.

## Models and held-out checks

The two primary models use within-sample fractional ranks across the shared gene universe. Each training fold selects its own 500 genes by reference-label ANOVA; validation samples and the patient's expression do not influence those choices. Model one compares Pearson correlations to class median rank profiles. Model two applies training-only standardization and balanced, regularized logistic regression (alpha 10). Five stratified folds use seed 41. Models share data and therefore are not independent biological confirmations.

Internal sample-held-out balanced accuracy was **95.8% for each model**. The centroid confusion matrix contains 148/160 correct LUAD, 148/160 correct LUSC, 182/183 correct MEN and 86/87 correct MESO. These are sample-level checks, not proven donor-held-out validation for the UCSF cohort, and they are optimistic because class is partly confounded with study/platform.

| External cohort | Centroid top-label agreement | Logistic top-label agreement | Passed internal acceptance check |
|---|---:|---:|---:|
| MESOMICS | 103/109 (94.5%) | 89/109 (81.7%) | 0/109 |
| UW meningioma stress set | 278/279 (99.6%) | 278/279 (99.6%) | 0/279 |
| Small external Treehouse set | 8/10 | 8/10 | 2/10 |
| Breast/bladder outside-class controls | No correct class exists in model | No correct class exists in model | **9/40 wrongly accepted** |

Both small external Treehouse meningiomas were called MESO by the centroid model. This is an additional reason not to rule out meningioma. The primary cohort is adult; these limited pediatric/age-unknown checks are not an adequate adult meningioma specificity assessment.

The internal acceptance rule requires model agreement and similarity plus margin at least the fifth percentile of correctly classified held-out examples of the predicted class. It was fixed before patient scoring. **It fails as a transferable confidence rule:** it rejects entire external true-class cohorts while accepting 22.5% of these outside-class examples. We do not relax it after seeing the patient. No clinically calibrated confidence, diagnostic specificity or general unknown-cancer detection is claimed.

## Sensitivity to modelling choices

| Check | Centroid top class | Logistic top class |
|---|---|---|
| Primary, 500 selected genes | MESO | MESO |
| 100 selected genes | MESO | MESO |
| 1,000 selected genes | MESO | MESO |
| Exclude all TEAD482 and Wang22 genes | MESO | MESO |
| Replace UCSF meningioma training with UW cohort | MESO | **LUSC** |

The result is not solely driven by the Hippo signature. The last row exposes meaningful reference sensitivity; it is not an extra vote to be averaged away. Gene exclusion operates on the rank features and refits selection/models; it is not removal of cell populations.

The logistic MESO-versus-LUAD margin receives positive contributions from low relative CLDN4, CLDN3, TACSTD2 and CEACAM6, and high KRT5, among other features. The saved contribution table includes all 500 selected genes and reproduces the decision-margin difference including its intercept. These are model-specific associations, not a validated IHC panel or proof of tissue origin.

## What follows from this result

**Use:** bring the reproducible mesothelioma resemblance and its reference sensitivity into the pathology discussion. It is broadly consistent with the Caris-favored interpretation but does not settle the Brigham carcinoma assessment. The clinical reports are independent evidence; this classifier was not trained on their patient diagnosis.

**Do not infer:** definitive mesothelioma; exclusion of meningioma or every lung cancer; NF2 functional status; TEAD dependence; or suitability for VT3989. Small-cell and large-cell lung cancers, numerous other carcinomas, sarcomas and CNS tumors are absent from the model. There is no validated “none of the above” class.

The next useful upgrade is a broader independently processed reference collection with reliable patient identifiers, more than one untreated meningioma source, more lung subtypes and explicit assay-bridge samples. Establish external calibration on that collection before interpreting patient confidence. Pathology-linked testing and, if available, an appropriate clinical CNS methylation classifier are orthogonal routes; neither was performed here. A methylation classifier requires suitable methylation data, not the RNA export.

## Files and reproduction

Run `.venv/bin/python analysis/fetch_lineage.py` to fetch/cache the public GEO matrices and reconstruct the public Treehouse slice; the script records its selected IDs and reference-only features. GEO matrices and family SOFT metadata were retrieved directly from their public accession download directories. Then run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python analysis/classify_lineage.py` for offline fitting, held-out tests and patient scoring. The existing local environment was reused; scikit-learn and its dependencies were added, and the version is recorded in the manifest.

- [Summary and limitations](../results/lineage/summary.json)
- [Patient scores](../results/lineage/case_scores.tsv) · [sensitivity](../results/lineage/case_sensitivity.tsv)
- [Held-out predictions](../results/lineage/heldout_predictions.tsv) · [external predictions](../results/lineage/external_predictions.tsv)
- [Model gene contributions](../results/lineage/feature_contributions.tsv) · [gene universe](../results/lineage/feature_universe.tsv)
- [Analysis hashes](../results/lineage/manifest.json) · [public reference manifest](../references/lineage/fetch_manifest.json) · [sample selection](../references/lineage/treehouse_selection.tsv)

All computation is local. Patient values were never included in public reference queries. Prior Hippo/normal-cerebellum results are unchanged.
