# Is the patient's distance from TCGA a capture effect?

Research checkpoint, December 28, 2026. Follow-up to [the outlier decomposition](outlier-decomposition-2026-12-28.md). Uses the vendor TPM table, the independent Salmon table and public references. No patient data left the machine.

**Cancer-gene enrichment alone: no. An ordinary capture assay as a whole: plausibly half to two-thirds of the distance. Multiplying cancer-list genes by the patient's own estimated factor reproduces 3–5% of the excess distance, and even a 64-fold boost reproduces 26%. Real shifts measured in other capture cohorts reproduce 51–65% in the two cohorts that needed no unit conversion. Restricting to capture-robust genes removes 37% of the patient's excess and leaves the patient level with the farthest TCGA tumour (1.01 times its distance).**

**"Far but correctly labelled" is normal for this kind of sample. Of 127 brain-metastasis profiles, 99 lie beyond every TCGA tumour even after adjusting for a known inflation (113 before), and 108 of the 121 with a TCGA class (89%) still get the right label. None of 219 capture or FFPE non-mesothelioma tumours from five cohorts gets a mesothelioma (MESO) majority on the full gene set. The patient's MESO neighbours strengthen on the capture-robust genes, from 10 to 15 of 15 with the Salmon table.**

**Three things count against leaning on that. The patient is still far even among these samples: only 8% of the 219 are as distant after adjustment. The Salmon table gives a weaker MESO signal than the vendor table before filtering. Meningiomas still often land on MESO. This is resemblance, not diagnosis.**

**The subtype placement is downgraded. The patient still scores below nearly all epithelioid mesotheliomas, but that is no longer good evidence of a sarcomatoid lean. Random gene sets put this sample as low about 10–14% of the time (joint p 0.10 to 0.14), and 37% of non-mesothelioma TCGA tumours and 49% of capture or FFPE tumours of other cancers score as low or lower. Read it as "lacks the epithelioid mesothelioma programme", not as a subtype call.**

## A. Filtering out assay-affected genes

Filters are cumulative and come from external lists or reference cohorts. "Excess" is how far the patient's mean squared distance to its 15 nearest MESO tumours exceeds that of a typical TCGA MESO tumour, as a multiple, so gene sets of different size can be compared.

| Genes kept | Genes | Distance / TCGA maximum, vendor / Salmon | Excess removed, vendor / Salmon | 15 nearest, all genes: vendor | Salmon | MESO in 50 PCs, vendor / Salmon |
|---|---:|---:|---:|---|---|---:|
| 0. All shared | 17,724 | 1.22 / 1.21 | 0 / 0 | 13 MESO, 1 ESCA, 1 UCEC | **10 MESO**, 2 ESCA, 1 UCEC, 1 COAD, 1 STAD | 13 / 11 |
| 1. Minus OncoKB cancer list | 16,554 | 1.21 / 1.20 | 2% / 2% | 14 MESO, 1 ESCA | 12 MESO, 1 UCEC, 1 ESCA, 1 COAD | 13 / 11 |
| 2. Minus other panel lists | 15,985 | 1.22 / 1.21 | 0% / 0% | 14 MESO, 1 ESCA | 12 MESO, 1 UCEC, 1 COAD, 1 ESCA | 13 / 11 |
| 3. Minus histone, mitochondrial, short | 15,088 | 1.18 / 1.16 | 6% / 7% | 14 MESO, 1 ESCA | 11 MESO, 2 ESCA, 1 UCEC, 1 COAD | 13 / 12 |
| 4. Minus silent in TCGA | 14,489 | 1.15 / 1.13 | 12% / 14% | 13 MESO, 1 ESCA, 1 UCEC | 11 MESO, 2 ESCA, 1 UCEC, 1 COAD | 13 / 11 |
| 5. Minus capture-shifted | 10,749 | **1.03 / 1.01** | **34% / 37%** | **15 MESO** | **15 MESO** | 14 / 14 |

- **The percentile stays at 100 in the all-gene space at every level.** No TCGA tumour is farther. The percentile is saturated, which is why the table shows the ratio to the maximum. With 2,000 selected genes it goes from 99.5 to 98.9 (Salmon), always 15 of 15 MESO. With 50 components it goes from 95.9 to 93.4.
- **Removing cancer-list genes does almost nothing.** The capture-shift filter does most of the work. Used alone it removes 19%; three random gene sets the size of level 5 remove −2% to +1%.
- **The nearest average profile changes.** With the Salmon table it is esophageal (ESCA) at levels 0–4, with MESO behind by 0.5–1.4%. At level 5 it is MESO, by 4.6%. Random sets of that size leave ESCA nearest.
- **Filters do not damage TCGA.** The nearest label is correct for 90–91% of 3,041 tumours at every level, and for 98% of 87 MESO.
- Renormalising TPM within a gene set cannot change within-sample ranks. Recomputing ranks within the set is what matters.

![Filters](../results/capture-robust-map/filters.png)

## B. Can cancer-gene enrichment alone explain it?

**No.** This part is a model. Each cancer-list gene is compared with 20 unlisted genes of similar expected expression, GC content and length. The expected level is the average over all 33 TCGA projects, so it assumes no lineage.

| Gene group | Genes | Patient elevation (Salmon) | Highest of 3,041 TCGA tumours |
|---|---:|---:|---:|
| All OncoKB | 1,055 | 2.8x | 1.3x |
| **Vendor's 2021 public test menu** | 238 | **17.4x** | 1.5x |
| Other MSK-IMPACT / Foundation genes | 285 | 2.5x | 1.4x |
| Other OncoKB | 543 | 1.6x | 1.4x |
| TruSight RNA panel only | 479 | 1.3x | 1.3x |

**It is not one factor for the whole cancer list.** One constant explains 41% of the elevation's sum of squares, and the spread is wide (interquartile range 2.9 log2, against 1.7 for unlisted genes). For the vendor's own published genes a constant fits better: 97% sit above the unlisted median, and the upper three quarters shift by 3.8–4.4 log2. The lowest tenth shifts by 2.9.

**The vendor's published method explains this.** The [validation paper for the successor test](https://pmc.ncbi.nlm.nih.gov/articles/PMC12581394/) says DNA and RNA from one extraction go through a single "hybrid" workflow, captured with one custom bait panel "customized to add additional coverage for clinically relevant and reportable genes", with TPM from Salmon. It says the predecessor, MI Tumor Seek Hybrid, has been in use since February 2023; the vendor's BED file is dated 2023-02-24 and named "Hybrid". **So the DNA BED may well describe the RNA probes too, contrary to our working assumption.** This is inferred from the paper and file name. The paper describes the later version, and the BED was not available locally to test.

| Added to real TCGA tumours (40 MESO, 480 others) | Median distance, MESO (patient 25.3) | Share of patient's excess, MESO / others | Tumours reaching the patient |
|---|---:|---:|---:|
| Nothing | 13.2 | 0 | 0 of 520 |
| One factor, patient's estimate (2.8x) | 13.8 | 3% / 3% | 0 of 520 |
| One factor per gene group (up to 17x) | 14.2 | 5% / 5% | 0 of 520 |
| Uneven factor, probe SD 2 log2 | 14.5 | 8% / 8% | 0 of 520 |
| 64x on every cancer gene | 17.1 | 26% / 26% | 0 of 520 |
| Measured shift, Treehouse capture | 20.3 | 51% / 51% | 0 of 520 |
| Measured shift, GSE345865 | 21.8 | 65% / 66% | 9 of 520 |
| Measured shift, Vareslija (inflated, see C) | 23.6 | 83% / 84% | 66 of 520 |

- **The correction works on simulated tumours.** Dividing the estimated factor back out returns the median MESO distance to 13.2, and labels are kept.
- **On the patient it barely matters.** Distance goes from 25.25 to 25.21 with one factor and to 25.01 with one per group; neighbours go from 10 to 11 MESO. No fixed divisor from 2 to 64 takes it below 25.1.
- **Enrichment does not manufacture a MESO label.** At the patient's factor, 0 of 480 other tumours gain a MESO majority; at 8x to 64x, 1 of 480.
- "Measured shift" adds a real cohort's average rank shift against the same tumour type in TCGA. It mixes assay, pipeline and cohort biology.

![Enrichment](../results/capture-robust-map/enrichment.png)

## C. Samples whose identity is known

All were fetched today as open processed expression.

| Cohort | n | Preparation | Median distance | Beyond every TCGA tumour | At or beyond patient | Correct label | MESO majority |
|---|---:|---|---:|---:|---:|---:|---:|
| MET500, capture | 484 | exome capture, harmonised by authors | 18.2 | 14% | 5 | 68% of 425 | 13 |
| MET500, polyA | 384 | polyA | 18.3 | 16% | 4 | 68% of 340 | 8 |
| Treehouse gliomas | 45 | hybrid capture, same pipeline as TCGA map | 19.7 | 22% | 0 | 100% | 0 |
| GSE345865 breast | 42 | FFPE, capture | 22.6 | 86% | 9 | 88% | 0 |
| Vareslija breast, primary + brain | 44 | exome capture | 24.5* | 100% | 15* | 100% | 0 |
| GSE271259 lung, brain | 34 | FFPE, exome capture | 23.9* | 100% | 7* | 85% | 0 |
| GSE245467, brain | 54 | FFPE, ribosomal depletion | 24.7* | 100% | 17* | 89% | 0 |
| **Patient** | 1 | FFPE, boosted capture | **25.3** | yes | | | 10 of 15 |

*Only counts or count-scale values were posted, so I converted them with exon lengths. In GSE345865, where both forms exist, that conversion alone raises the median from 22.6 to 25.0. Removing the same amount leaves 164 of the 219 non-MET500 samples beyond every TCGA tumour, but only 18 (8%) at or beyond the patient.

**Brain metastases by origin, all cohorts:** breast 45 of 45 correct, kidney 6 of 6, melanoma 12 of 14, lung 44 of 53. The other 3 scored profiles are cholangiocarcinoma (0 of 2) and prostate (1 of 1); 6 more have no TCGA class.

- **Being far does not mean the label is wrong here.** Outside MET500, label accuracy is 85–100% although most samples lie outside the TCGA range.
- **MET500 is weaker, at 68%.** Accuracy is lowest in esophageal, stomach, bladder, head-and-neck and bile-duct cancers, and in samples with tumour content of 40% or less (57–62%). Its capture values had already been adjusted by the authors to resemble polyA, so it cannot show raw capture bias.
- **False MESO labels exist but are uncommon.** MET500 has 21 MESO-majority profiles from 15 patients, since many tumours were run both ways. On level-5 genes one melanoma brain metastasis also gets one. Three profiles from two tumours filed as lung reach 15 of 15; whether those are misfiled mesotheliomas cannot be told from the public metadata.
- **On level-5 genes,** 3 of 1,087 non-MESO profiles match the patient's 15 of 15, all from those two tumours. So do 1 of 185 and 19 of 279 meningiomas. None of the 464 meningiomas matches its 14 of 15 in 50 components. This filter was built from glioma and breast cohorts, without mesothelioma or meningioma, which removes a circularity in the earlier version.
- **Meningioma remains the main gap:** at level 5, 42% and 81% still get a MESO majority with all genes.

![Calibration](../results/capture-robust-map/calibration.png)

**Not found:** any open tumour cohort run on a cancer-gene-boosted RNA capture, which would be the proper match. Cohorts checked and not used, with reasons, are in [the candidate list](../results/capture-robust-map/calibration_candidates.tsv).

## D. Mesothelioma subtype

**Revised down after a random-gene-set test. The position is reproducible, but it does not separate this sample from an arbitrary gene set, and other cancers land there too.** The first version of this section said "the result holds". That was true of the filters and the tables, which is all it had tested.

### Where the patient lands

| Patient percentile | TCGA epithelioid (57) | MESOMICS epithelioid (71) | GSE327166 epithelioid, held out (40) | Biphasic (23 / 25 / 23) | Sarcomatoid (2 / 13 / 16) |
|---|---:|---:|---:|---:|---:|
| Before: vendor table, all genes | 0.0 | 1.4 | 0.0 | 22 / 20 / 22 | 100 / 92 / 88 |
| Salmon, all genes | 1.8 | 2.8 | 0.0 | 22 / 20 / 22 | 100 / 92 / 88 |
| **Salmon, capture-robust genes** | **1.8** | **2.8** | **0.0** | 39 / 28 / 26 | 100 / 92 / 88 |

- With the robust genes, 1 of 57, 2 of 71 and 0 of 40 epithelioid tumours score below the patient. The patient's score (−0.07) lies between the biphasic (about 0) and sarcomatoid (about −0.2) medians.
- The average capture shift is not aligned with this axis (correlation −0.03) and moves the score by −0.02 to +0.01, against a gap of 0.33. That rules out a consistent push from ordinary capture. It does not rule out the wide scatter tested next.

![Subtype](../results/capture-robust-map/subtype.png)

### Would any gene set do this?

5,000 draws per null, 100 + 100 genes, scored exactly like the real score, with the conventions of [the drug-pathway note](drug-pathways-2026-12-28.md). Joint p compares the patient's weakest cohort with each draw's weakest cohort. The rule, set before the first run, was p ≤ 0.05 under A, B1 and B2.

| Joint p (capture-robust genes) | A. Size | B1. + expression | B2. + capture shift | C. Poles shuffled |
|---|---:|---:|---:|---:|
| **Patient, Salmon** | **0.10** | **0.12** | **0.14** | **0.14** |
| Patient, vendor | 0.08 | 0.09 | 0.09 | 0.12 |
| Lowest p possible, Salmon | 0.06 | 0.07 | 0.08 | 0.08 |
| Patient, uncapped z version | 0.07 | 0.10 | 0.11 | 0.12 |
| Other Caris patient (pancreatic) | 0.28 | 0.48 | 0.45 | 0.27 |

- **It fails the rule.** Per cohort (TCGA / MESOMICS / GSE327166), the p-values are 0.16 / 0.18 / 0.17 under A and 0.26 / 0.21 / 0.22 under B2.
- **The rule could not have been passed.** Even below every epithelioid tumour in all three cohorts, p would be 0.06–0.08. The z version has no such floor and also fails. This is absence of evidence, not evidence against a sarcomatoid lean.
- **The reason is scatter.** 39 / 42 / 50% of random sets put the patient beyond the 95th or 5th percentile, against about 9–10% for an ordinary epithelioid tumour.
- On all genes the matched nulls are weaker still (Salmon 0.12, 0.29, 0.50, and 0.15 for C).

### Is there a real lean toward sarcomatoid?

The subtype genes were chosen to discriminate, so random sets are not a like-for-like comparison. In the held-out cohort the real score separates epithelioid from sarcomatoid with AUC 0.99 (0.92 against biphasic plus sarcomatoid). Size-matched random axes reach a median of 0.62, and none of 5,000 matches the real score. Two versions of the question follow. Every axis is oriented on TCGA and MESOMICS only.

| Share of axes, TCGA / MESOMICS / GSE327166 | Patient, sarcomatoid end | Patient, epithelioid end | Other Caris patient, sarcomatoid / epithelioid end (GSE327166) |
|---|---:|---:|---:|
| Random axes | 24 / 25 / 30% | 15 / 17 / 20% | 32% / 30% |
| Equally accurate axes from other subtype genes | 49 / 27 / 69% | 0 / 0 / 0% | 3% / 0.1% |

"End" means at or beyond the 5th or 95th percentile of epithelioid tumours. The equally accurate axes use genes ranked 101–1,000 on each side, none shared with the real score; their median held-out AUC is above 0.99.

- **On random axes it is mostly scatter, with a small lean.** The patient is extreme at both ends. The excess at the sarcomatoid end (10 / 7 / 10 points) is above the 95th percentile of epithelioid tumours in all three cohorts, which meets the second pre-set rule, though narrowly in MESOMICS (7.5 against 6.7).
- **That lean is not specific to mesothelioma.** 115 of 219 capture or FFPE tumours of other cancers meet the same rule.
- **On accurate axes the direction is consistent.** The patient never lands at the epithelioid end. The real score is not a lucky draw: 24 / 12 / 30% of these axes place the patient at least as low. But they all measure nearly the same contrast, so this is closer to one observation than to 5,000.

### Controls

- **The test works on real mesotheliomas.** Treated as the patient, 10 of 168 epithelioid tumours (6%) reach joint p ≤ 0.05 under A, against 34 of 71 biphasic and 30 of 31 sarcomatoid. Under B1 and B2 the epithelioid rate is 9% and 8%. TCGA and MESOMICS tumours helped choose the genes, so GSE327166 is the clean cohort: 2 of 40 epithelioid and 16 of 16 sarcomatoid under A.
- **The other Caris patient does not land below the epithelioid tumours.** This pancreatic adenocarcinoma sits at the 12th, 18th and 15th percentile. The assay therefore does not force every sample to the bottom, but n = 1, and pancreatic tumours rarely score this low anyway (5 of 100 in TCGA).
- **Other cancers often do.** At or below the patient's score are 37% of 2,954 non-mesothelioma TCGA tumours (LUAD 15%, BRCA 27%, HNSC 65%, SARC 100%), 49% of 219 capture or FFPE tumours of other cancers, and 70% and 77% of two meningioma cohorts.

![Random gene sets](../results/capture-robust-map/subtype_null.png)

### What survives

- **Survives:** the sample lacks the epithelioid mesothelioma expression programme. This holds with both tables, all filters and a separate set of subtype genes.
- **Does not survive:** using the percentile as independent evidence of a biphasic or sarcomatoid tumour, or as support for mesothelioma at all.
- **If mesothelioma is established by pathology,** the RNA leans away from pure epithelioid: 3% of epithelioid, 32% of biphasic and 90% of sarcomatoid tumours sit as low as the patient in all three cohorts. That comparison assumes the patient's extra scatter is harmless, which the nulls do not support, so treat it as weak.

## Methods and choices

- **Conventions** follow the earlier analysis: fractional ranks within sample, Euclidean distance, 15 neighbours, seed 41. The script reproduces the published distances (within 0.05) and the December 18 subtype percentiles exactly. Nine genes absent from the Salmon table were dropped.
- **Filters.** OncoKB (1,170 genes); TruSight RNA Pan-Cancer (1,319) and the vendor's 2021 menu (251); mitochondrial (13) and the shortest 5% by exon length (904); genes whose 95th percentile is below 1 TPM in every TCGA project (921). The gene universe was already protein-coding, and only 1 histone gene remained in it.
- **Capture-shifted** means the top quarter by median rank shift across three cohorts (Treehouse gliomas, Vareslija primaries, GSE345865) against the same TCGA type. The shifts correlate at 0.45–0.50. When one of those cohorts is scored at level 5, it is left out of its own filter.
- **Patient values** choose no genes or thresholds. The enrichment factor is measured on the patient, by a rule fixed on references and applied identically to every TCGA tumour. The simulations use that factor, plus a fixed grid.
- **Subtype null test.** Added after the first report. The two rules, the four nulls, 5,000 draws and the seed were set before its first run. Matching uses reference cohorts only; 3 of 200 genes needed a wider matching bin. The other-cancer comparison was planned with it. Running the 219 capture and FFPE tumours through the nulls and oriented axes, and the pooled counts, were added after seeing the first results. No rule was changed.
- **Same-assay reference.** One public Caris case (pancreatic), Salmon with GENCODE v23, analysed locally only. If its scratch copy is missing, the script reads the gene table saved by the drug-pathway analysis.
- **Added after the first run:** single-filter rows, the count-conversion check and its adjustment, and the exclusion of gliomas from "brain metastases". The enrichment figure's first panel was redrawn to show gene groups. No filter or threshold was changed.

## What this cannot establish

- **How much of the remaining distance is biology.** Capture-robust genes leave about 63% of the excess. FFPE damage, pipeline, metastatic site and an unusual tumour are not separable with one specimen.
- **That the assay reproduces these cohorts' shifts.** Boosted capture co-processed with DNA may behave differently from ordinary exome capture. The patient reports 35% of TCGA-silent genes above 1 TPM; cohort medians here are 0–11%, although single samples reach far higher. Genomic DNA carried into the RNA reads is one candidate cause, untested.
- **That the tumour is mesothelioma,** or that it is not meningioma or another class missing from TCGA. Calibration covers mainly breast, lung, melanoma, kidney and glioma.
- **A pathology subtype, or a sarcomatoid lean.** The score cannot separate a non-epithelioid mesothelioma from another cancer or from this sample's own scatter. One brain metastasis is also being compared with pleural tumours.
- **Why the sample scatters so widely.** Two Caris samples both do. Assay, FFPE, metastatic site and tumour biology are not separable with two.

**Most useful next step:** open the vendor's BED file and test whether its 720 boosted genes are the ones raised in the RNA. If so, the probe list is known and enrichment can be modelled directly.

## Files and reproduction

`.venv/bin/python analysis/capture_robust_map.py` from the project root, about 4 minutes. Downloads (91 MB) are cached in `references/capture-calibration/` with URL, size, SHA-256 and date in [its manifest](../references/capture-calibration/manifest.json). The first run needs `pdftotext`.

- A: [patient by filter](../results/capture-robust-map/patient_by_filter_level.tsv) · [TCGA control](../results/capture-robust-map/tcga_label_control.tsv) · [filter sizes](../results/capture-robust-map/filter_sizes.tsv) · [genes](../results/capture-robust-map/gene_filters.tsv.gz)
- B: [elevation](../results/capture-robust-map/cancer_list_elevation.tsv) · [constancy](../results/capture-robust-map/elevation_constancy.tsv) · [by expression](../results/capture-robust-map/elevation_by_expression.tsv) · [patient corrected](../results/capture-robust-map/patient_enrichment_corrected.tsv) · [simulation](../results/capture-robust-map/enrichment_simulation.tsv) · [recovery](../results/capture-robust-map/enrichment_recovery.tsv)
- C: [summary](../results/capture-robust-map/calibration_summary.tsv) · [by type](../results/capture-robust-map/calibration_by_type.tsv) · [conversion adjustment](../results/capture-robust-map/calibration_conversion_adjusted.tsv) · [per sample](../results/capture-robust-map/calibration_samples.tsv.gz) · [assay signatures](../results/capture-robust-map/assay_signatures.tsv) · [gene coverage](../results/capture-robust-map/calibration_gene_coverage.tsv)
- D: [percentiles](../results/capture-robust-map/subtype_percentiles.tsv) · [score check](../results/capture-robust-map/subtype_score_info.tsv) · [assay displacement](../results/capture-robust-map/subtype_assay_displacement.tsv)
- D, null test: [patient](../results/capture-robust-map/subtype_null_patient.tsv) · [control summary](../results/capture-robust-map/subtype_null_control_summary.tsv) · [every control tumour](../results/capture-robust-map/subtype_null_controls.tsv.gz) · [oriented axes](../results/capture-robust-map/subtype_oriented_axes.tsv) · [oriented axes, per sample](../results/capture-robust-map/subtype_oriented_samples.tsv.gz) · [axis accuracy](../results/capture-robust-map/subtype_axis_auc.tsv) · [other cancers](../results/capture-robust-map/subtype_axis_other_tumours.tsv) · [matching](../results/capture-robust-map/subtype_null_matching.tsv)
- [Summary](../results/capture-robust-map/summary.json) · [manifest](../results/capture-robust-map/manifest.json)
