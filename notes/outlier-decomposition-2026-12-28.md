# Why is the patient so far from every reference, and does the mesothelioma label survive?

Research checkpoint, December 28, 2026. Follow-up to [the TCGA map](tcga-umap.md). Existing July pretreatment brain-specimen TPM export and public references only; no FASTQs, patient uploads, Yuga Bio or Modal.

**Brain admixture does not explain the distance. The patient's cerebellar RNA fraction is low (about 1–2%, plausible range 1–8% for whole-cerebellum tissue), and no simulated tumour-plus-cerebellum mixture, at any fraction up to 80%, reaches the patient's full-gene distance. The export carries strong assay signatures, and assay-like distortion of that kind is enough to produce the distance in simulation, but only about 31% of the patient's deviation can be attributed to measured covariates. The rest cannot be split between assay noise and biology.**

**The mesothelioma (MESO) neighbours survive most corrections, and brain does not manufacture them: 1 of 435 other non-neural TCGA tumours mixed with 5% or 10% cerebellum gets a MESO majority. But the label is not specific against tumours missing from the map. Meningiomas, which have no TCGA class, get a MESO majority in 42% and 82% of samples in two cohorts using all genes. "Nearest to mesothelioma" therefore argues against the other TCGA cancers more strongly than it argues for mesothelioma. The patient also remains an outlier after every correction.** This is resemblance, not diagnosis.

## 1. Where does the distance come from?

The patient's mean squared rank distance to its 15 nearest MESO tumours is 631, against 168 for a typical TCGA MESO tumour. The excess, 463, is spread widely: the top 100 genes hold 9% of it, and it takes 1,343 genes to reach half.

| Gene group (defined without patient values) | Genes | Share of genes | Share of excess |
|---|---:|---:|---:|
| (i) High in cerebellum versus tumours | 2,058 | 11.6% | **11.5%** |
| (ii) Assay-prone, not brain-high | 8,426 | 47.5% | **55.1%** |
| (iii) Everything else | 7,249 | 40.9% | **33.4%** |
| *Subset:* cancer-gene list | 1,170 | 6.6% | 12.1% |
| *Subset:* unstable between assays | 4,434 | 25.0% | 31.1% |
| *Subset:* extreme length or GC | 6,332 | 35.7% | 41.3% |

Rows (i)–(iii) partition the genes; the subsets overlap. Brain-high genes contribute no more than their share. Assay-prone genes are only modestly enriched (1.16-fold); the 55% mostly reflects how many genes the definition covers. Cancer-list genes are the most enriched group (1.84-fold).

![Distance decomposition](../results/outlier-decomposition/distance_decomposition.png)

A regression of the patient's signed deviation from the MESO centroid gives a stricter answer. Shares are averaged over the order in which blocks enter.

| Block | Patient (n=1) | TCGA MESO, leave-one-out (n=87) | GSE327166 MESO (n=79) | MESOMICS MESO (n=109) |
|---|---:|---:|---:|---:|
| Brain mixing | 2.7% | 0.5% | 1.2% | 0.5% |
| Gene length and GC | 7.9% | 1.4% | 12.8% | 4.8% |
| Cancer-gene list | 3.3% | 0.05% | 0.3% | 0.04% |
| Shift seen between other studies | 9.6% | 1.0% | 5.6% | 4.6% |
| Expression level (noise or compression) | 7.4% | 0.4% | 2.9% | 3.4% |
| **Unexplained** | **69.2%** | 96.2% | 77.5% | 84.8% |
| Total squared distance to the centroid | 593 | 110 | 272 | 273 |

Cohort columns are medians. Changing laboratory alone moves known mesotheliomas from 110 to about 272; the patient is about twice as far again.

### Direct signs of an assay difference

| Measurement | Patient | TCGA, 3,041 tumours | Other cohorts (4 cohorts, 652 samples) |
|---|---:|---:|---:|
| Share of measured TPM in cancer-list genes | **42.1%** | median 8.2%, maximum 22.2% | maximum 15.3% |
| Mean rank elevation of cancer-list genes, adjusted for expression level | **+0.166** | maximum +0.062 | maximum +0.067 |
| Same, tumour suppressors only (331 genes) | **+0.211** | maximum +0.095 | maximum +0.069 |
| Silent genes reported above 1 TPM (894 genes) | **30.3%** | median 0%, maximum 14.0% | maximum 2.3% |
| Genes with exactly zero TPM | 202 | median 2,132, minimum 258 | minimum 1,730 |

Oncogenes and tumour suppressors are raised together, which fits extra capture probes for a cancer panel better than a biological programme. Many genes silent in every TCGA project and in normal brain (for example USP17L11 at 75 TPM, against a TCGA maximum of 0.9) are reported as expressed, which fits background or misassigned reads. These are inferences from the numbers; the vendor's probe design has not been seen. The cancer-gene test was prompted by looking at the patient's top genes (CCND1, NPM1, GNAS, MAX), then run with an external list (OncoKB).

## 2. Mixture control: what does brain actually do to this map?

520 real TCGA tumours (40 MESO, 15 from each of 32 other projects) were mixed with real GTEx cerebellum in linear TPM. Both sides use the same Toil processing: 87 donors present in both matrices agree to within 0.01 log2 units over all 17,733 genes. Each source tumour was removed from its own neighbour search.

| Cerebellum fraction | MESO: median distance to 15th neighbour | MESO still labelled MESO (n=40) | Other non-neural tumours still correct (n=435) | Others given a MESO majority |
|---:|---:|---:|---:|---:|
| 0 | 13.1 | 100% | 89% | 1 |
| 0.10 | 15.1 | 100% | 86% | 1 |
| 0.20 | 16.7 | 90% | 82% | 0 |
| 0.30 | 18.0 | 88% | 71% | 0 |
| 0.40 | 18.8 | 65% | 51% | 0 |
| 0.50 | 19.4 | 20% | 26% | 0 |
| 0.80 | 19.3 | 0% | 0% | 0 |
| **Patient** | **25.3** | | | |

- **Full gene ranks:** distance rises, then plateaus near 20. **No mixture of any type at any fraction reaches 25.3.** MESO from GSE327166 or MESOMICS plus cerebellum also never reaches it (median at most 20.7; that mix crosses pipelines and is indicative only).
- **2,000 selected genes:** the median MESO mixture never reaches the patient's 10.9; some other types do, at fractions from about 0.2.
- **50 principal components:** the median MESO mixture reaches the patient's 5.76 at a fraction of **0.18**. That is a coincidence of one compressed statistic, well above the estimated fraction below.
- **Failure mode:** labels hold to roughly 20–30% cerebellum and fail by 50%. Failures go to glioma (LGG, GBM), not to MESO. A MESO label is therefore not a brain-contamination artefact.

![Brain mixture control](../results/outlier-decomposition/brain_mixture_control.png)

## 3. How much brain is in the specimen?

| Estimator | Patient estimate | Uncertainty |
|---|---:|---|
| Marker ratio, strict rule (11 genes) | **1.4%** | bootstrap 0.7–5.1%; middle 80% of genes 0.6–5.5% |
| Marker ratio, loose rule (73 genes; added later) | **2.1%** | bootstrap 1.5–2.9%; middle 80% of genes 0.6–7.9% |
| NNLS, 33 tumour centroids + cerebellum | 1.5% | see bias below |
| NNLS, same + cerebellum, cortex, spinal cord | 1.8% | see bias below |
| Best-fitting fraction in rank space, MESO centroid | 1% | grid point |

On simulated mixtures (n=475 non-neural tumours per fraction), the strict marker ratio reads slightly low: truth 5% gives a median 4.1% (5th–95th percentile 2.1–6.0%), and truth 10% gives 8.2% (4.2–11.7%). NNLS reads lower still near zero: truth 5% gives 1.1%, truth 10% gives 4.8%.

**The estimate depends on which brain tissue is present.** Neuronal genes sit near 2–3% of normal cerebellum, astrocyte genes near 27%, and myelin genes near 10% (medians). Mixtures made with spinal cord, a white-matter-rich tissue, are almost invisible to the cerebellar marker ratio: truth 30% reads 0.5%. The specimen could therefore hold more reactive or white-matter glia than the headline suggests, possibly 10–30% by marker level. That is not a validated fraction, since GJA1, CNP, SLC1A3 and S100B are also expressed by tumours. The conclusion that brain is a minor part of the distance does not rest on this number, because no cerebellar fraction reaches the patient's distance; high glial fractions were not run through the distance test.

![Brain fraction](../results/outlier-decomposition/brain_fraction.png)

Fractions are shares of RNA, not of cells.

## 4. Asking the neighbour question again

"Percentile" compares the patient's 15th-neighbour distance with the references in the same gene set. "Margin" is how much nearer the MESO average profile is than the next project's; negative means another project's average is nearer.

| Correction | Genes | 15 nearest, all genes in set | 15 nearest, 50 PCs | Percentile, all genes / PCs | Nearest average profile | MESO margin |
|---|---:|---|---|---:|---|---:|
| None | 17,733 | 13 MESO, 1 ESCA, 1 UCEC | 13 MESO | 100 / 96.5 | **ESCA** | −0.3% |
| Drop brain-high genes | 15,675 | 13 MESO, 1 ESCA, 1 UCEC | 13 MESO | 100 / 95.6 | ESCA | −0.9% |
| References mixed with 5% cerebellum | 17,733 | 12 MESO, 2 ESCA, 1 UCEC | 13 MESO | 100 / 94.1 | ESCA | −1.3% |
| References mixed with 10% cerebellum | 17,733 | 12 MESO, 2 ESCA, 1 UCEC | 13 MESO | 100 / 92.9 | ESCA | −1.5% |
| Drop cancer-list genes | 16,563 | 14 MESO, 1 ESCA | 13 MESO | 100 / 96.5 | MESO | +0.6% |
| Only genes stable between assays | 13,299 | 15 MESO | 14 MESO | 100 / 95.7 | MESO | +2.2% |
| All assay filters | 8,152 | 15 MESO | 13 MESO | 100 / 92.0 | MESO | +3.7% |
| All assay filters + 5% cerebellum | 8,152 | 15 MESO | 13 MESO | 100 / 91.1 | MESO | +2.8% |
| **Brain-negligible genes only** | 3,390 | **11 UVM, 2 ACC, 1 SKCM, 1 SARC** | 6 UVM, **0 MESO** | 100 / 99.9 | UVM | −1.9% |
| All assay filters + brain-negligible | 1,623 | 10 UVM, 2 MESO, 2 ACC, 1 SKCM | 8 UVM, 0 MESO | 100 / 99.9 | ACC | −1.5% |
| Brain-negligible *and* tumour-expressed (post hoc) | 719 | 14 MESO, 1 SARC | 8 MESO | 100 / 98.9 | SARC | −1.3% |

**The brain-negligible result undercuts the MESO reading and should not be hidden.** On those 3,390 genes, 97 of 109 MESOMICS and 72 of 79 GSE327166 tumours exceed the patient's MESO margin, so the test works for ordinary mesotheliomas from other laboratories. The likely reason it fails here is that many of these genes are silent in tumours too, and the patient export reports silent genes as expressed. Simulation supports this but does not prove it. A background with median 1 TPM, which lifts about half of silent genes above 1 TPM (the patient has 30%), sends 26 of 40 MESO and 106 of 480 other tumours to UVM on this gene set. Adding the cancer-gene boost and random noise sends **all 40 MESO** and 241 of 480 others there. A weaker background, median 0.3 TPM (about 12% of silent genes), sends only 2 of 40 and 23 of 480. The UVM neighbours are therefore plausibly a noise effect rather than evidence for uveal melanoma, but the test is uninformative for this specimen, not favourable to MESO. Keeping only genes expressed in at least one tumour type brings MESO neighbours back, but that filter was added after seeing the UVM result and its margin is still negative.

The assay filters also need care: "stable between assays" is defined partly from mesothelioma cohorts, which may favour MESO. Three random gene sets of the same size gave 12, 14 and 13 MESO neighbours and margins of −0.7%, +0.3% and 0.0%, so part of the improvement to 15/15 is within gene-sampling variation.

### Negative controls under the same procedure

| Sample set, uncorrected map | n | MESO majority, all genes | MESO majority, 50 PCs | At least as many MESO neighbours as the patient, all genes / PCs |
|---|---:|---:|---:|---:|
| TCGA MESO + 5% cerebellum | 40 | 37 (92%) | 37 (92%) | 35 / 35 |
| MESOMICS MESO | 109 | 97 (89%) | 94 (86%) | 87 / 89 |
| GSE327166 MESO | 79 | 67 (85%) | 65 (82%) | 58 / 61 |
| **Other non-neural TCGA tumours + 5% cerebellum** | 435 | **1 (0.2%)** | **0** | 0 / 0 |
| **Meningioma, GSE183653** | 185 | **78 (42%)** | 8 (4%) | 9 / 0 |
| **Meningioma, GSE252291** | 279 | **229 (82%)** | 46 (16%) | 82 / 2 |

![Neighbours and controls](../results/outlier-decomposition/neighbours_and_controls.png)

Two readings follow.

- **Against other TCGA cancers, the MESO label is specific.** It also survives simulated distortion. Non-MESO tumours given background, an eightfold cancer-gene boost and random noise reach the patient's distance (1.04 times its value) and still show a MESO majority in only 2 of 480.
- **Against an unrepresented tumour, it is weak.** Meningiomas sit almost as far out as the patient (median 22.3 and 24.2, against 25.3) and often land on MESO. The patient's profile is more MESO-like than most of them: 13/15 in PCA is matched by 2 of 464 meningiomas, and 15/15 on selected genes by 10 of 464. After the assay filters, the patient's MESO margin exceeds all 464, though those filters use a shift between these same meningioma cohorts. This leans away from meningioma but is not a validated test for it.

## Methods and choices

- **Conventions** follow `analysis/tcga_umap.py`: within-sample average fractional ranks, Euclidean distance, 15 neighbours, seed 41. The script reproduces the published distances and percentiles before continuing.
- **New public downloads** (`references/outlier/`): whole-transcriptome Toil TPM for GTEx cerebellum (112), cerebellar hemisphere (96), cortex (102), spinal cord (57) and TCGA MESO (87); Ensembl GC content; the OncoKB cancer-gene list. The earlier cerebellum file held only 570 genes. Requests contained public sample and gene identifiers only.
- **Donor split:** half of the GTEx donors define brain profiles and markers; the other half build mixtures. Simulated tumours are excluded from the estimator's marker rule and NNLS signatures. They are not excluded from the map's gene selection and PCA.
- **Brain-high:** cerebellum median at least 5 TPM and at least 2 log2 units above the median of non-neural project medians. **Brain-negligible:** 95th percentile below 1 TPM across cerebellum, cortex and spinal cord.
- **Assay-prone:** on the cancer-gene list, in the top quarter of rank shift between studies of the same disease, or in the outer tenths of exon length or GC.
- **Strict markers:** cerebellum median at least 20 TPM, and every non-neural project's 95th percentile at most 2% of it (10% for the loose rule).
- **External matrices:** 14 (MESOMICS) and 11 (GSE327166) absent genes were set to the TCGA median.
- **Patient values** were not used to select genes, fit models or set thresholds. Two exceptions of a different kind: the patient's gene availability defines the shared universe, as before, and the control fractions (5% and 10%) were set from its estimated brain fraction.
- **Added after the first run:** the loose marker rule, three-region NNLS, background-noise simulations, silent-gene count and the tumour-expressed filter. First-run results are all retained above.

## What this cannot establish

- **Whether the unexplained 69% is assay or biology.** One specimen on one assay confounds them completely. Simulated distortion shows that assay effects *could* suffice, not that they did.
- **That the tumour is mesothelioma, or that it is not meningioma** or another entity absent from TCGA.
- **An effect of metastasis.** The references are mostly primary tumours, and no brain metastases are included.
- **The true tissue composition.** Normal tissue does not represent reactive gliosis, and immune and stromal admixture was not modelled.
- **What the vendor's assay did.** The panel-enrichment and background explanations are inferred from the export.

The most informative next step is technical: ask the vendor for the library method, probe list and quantification pipeline, or obtain a few known tumours run on the same assay. Either would separate assay from biology more directly than further modelling. A map that includes meningioma and brain metastases processed the same way would address the specificity gap.

## Files and reproduction

`.venv/bin/python analysis/outlier_decomposition.py` from the project root. The fetch is skipped once `references/outlier/` is populated.

- [Excess by category](../results/outlier-decomposition/distance_excess_by_category.tsv) · [regression shares](../results/outlier-decomposition/deviation_regression_shares.tsv) · [top genes](../results/outlier-decomposition/top200_genes.tsv) · [cancer-gene elevation](../results/outlier-decomposition/cancer_gene_elevation.tsv) · [profile QC](../results/outlier-decomposition/profile_qc.tsv)
- [Mixture curves](../results/outlier-decomposition/mixture_curves.tsv) · [crossing by project](../results/outlier-decomposition/mixture_crossing_by_project.tsv) · [other-laboratory MESO mixtures](../results/outlier-decomposition/external_meso_mixture_curves.tsv)
- [Patient brain fraction](../results/outlier-decomposition/patient_brain_fraction.tsv) · [estimator validation](../results/outlier-decomposition/brain_estimator_validation.tsv) · [cell-class markers](../results/outlier-decomposition/cell_class_markers.tsv)
- [Neighbours by correction](../results/outlier-decomposition/patient_neighbours_by_scenario.tsv) · [nearest averages](../results/outlier-decomposition/nearest_centroids_by_scenario.tsv) · [controls](../results/outlier-decomposition/controls_by_scenario.tsv) · [external cohorts](../results/outlier-decomposition/external_cohorts_on_map.tsv) · [off-map stress test](../results/outlier-decomposition/off_map_stress_test.tsv)
- [Summary](../results/outlier-decomposition/summary.json) · [manifest](../results/outlier-decomposition/manifest.json)
