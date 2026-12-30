# Can this RNA sample be normalised against samples of known behaviour? — December 28, 2026

**Not with the public data available today.** I learned corrections from 12 public datasets (929 capture or FFPE samples of known type) and tested each on datasets it had not seen. The best one removed only a small part of the distortion (random gene sets landing at an extreme: 37% before, 32% after, against about 10% for ordinary tumours in their own cohort). It also failed on both known tumours from the same Caris assay. Under the rule written beforehand, no corrected patient score was computed.

**Correction, December 29: there are two same-assay controls, not three.** The lung sample was made on Caris's older RNA-only assay. It has been removed from every estimate of the Caris bias, and section 1d lists what changed. The conclusions hold, but the map result is less robust than I first reported.

**Correcting with the two known Caris tumours also fails, but it is the more promising route** (section 1b). The bias is real and largely shared between them. Each removes about half to two-thirds of it from the other, which is still not enough to trust a patient score.

**The mesothelioma neighbours survive most of these imperfect corrections** (section 1c, a sensitivity analysis under unvalidated corrections). They are lost when the correction comes from the pancreatic control alone, so the pre-written verdict is *ambiguous*, not *holds*. They are also lost when the two-control Caris bias is over-applied.

**A mesothelioma cohort on capture RNA supports the map itself** (section 1e). Of 100 NCI mesotheliomas, 92 land on TCGA mesothelioma. The patient is no farther from TCGA than many of them, so being an outlier there is not unusual for capture RNA. That cohort is not a Caris reference and does not settle TEAD.

**The TEAD score is therefore still unresolved: neither shown to be high nor shown to be an error.** A second method, which compares TEAD target genes with matched genes inside the same sample, does detect Hippo-pathway loss in real mesotheliomas. The patient scores high on it, at about the 91st to 94th percentile of three mesothelioma cohorts. But it failed two pre-stated checks, so it is a lead and not a finding.

**The way past this is same-assay references:** about 20 mesotheliomas run on the Caris assay as a minimum and about 60 as a target, or one non-capture RNA library or a YAP/TAZ stain on this patient's own tissue.

Research analysis of one specimen. Not a treatment recommendation, an eligibility determination or a predicted response.

## 1. The correction does not work well enough

The measure is the *extreme rate*: the share of 5,000 random gene sets, the same size as the TEAD set, that put a sample beyond the 95th or 5th percentile of ordinary tumours of its own type. If the assay were neutral it would be about 10%.

Five versions were tested: no correction, and four corrections learned without the test dataset's vendor. The patient was never used to learn or choose. The selected version (C4) subtracts an average per-gene shift and removes ten directions of assay difference.

| Pre-stated condition | Result | Met? |
|---|---|---|
| Held-out median at or below 15%, with half the excess removed in 80% of datasets | 36.8% → 31.8%; half the excess removed in 0 of 12 | no |
| Same-assay known tumours look ordinary for their type | pancreatic 49 → 46% (limit 31%); rectal 41 → 37% (limit 19%) | no |
| Tumour type still recognisable | label accuracy 84 → 89%; both same-assay controls keep 15 of 15 neighbours in their family | yes |
| Same tumour on two libraries gets closer | Tempus error 38 → 21 percentile points; SU2C error 9 → 17 (worse) | no |

![Held-out extreme rates](../results/assay-normalisation/fig1_heldout.png)

**The patient's extreme rate is 40% uncorrected and 33–41% after correction** (Salmon table, three cohorts). That is reported as a quality measure only. It is similar to other capture and FFPE samples (25–54% by dataset), so the distortion is not peculiar to this patient.

**Part of the excess is not capture.** Ordinary mesotheliomas judged against a *different* laboratory's cohort reach 18–34%, not 10%. The 10% figure used in the earlier notes compares tumours with their own cohort, which flatters them. The patient is still higher than nearly all of them: at most 9% of ordinary tumours reach the patient's rate in any comparison.

**What capture can do to the TEAD score.** Seventy-nine pancreatic tumours were sequenced by a commercial capture assay (Tempus) and by whole-transcriptome RNA. The TEAD percentile differed by 38 points on average (rank correlation 0.54), and capture mostly pushed it *down*. In 146 prostate tumours (SU2C) the difference was 9 points, but those values look pre-harmonised, so that is probably optimistic. Neither kit is the Caris kit.

![Same tumour, two assays](../results/assay-normalisation/fig2_same_tumour_two_assays.png)

## 1b. Testing on the known Caris tumours first (added December 29)

**Neither version passed its rule, so no patient score was computed.** The idea came from the project owner: anchor on housekeeping genes, work in relative expression, and prove it on other samples before touching the patient. The rules were written before running. An exploratory version on December 28 had already hinted at failure, and the limits were not relaxed.

**A. Housekeeping anchor alone: fails, because the problem is gene by gene.** Anchoring subtracts one number from every gene in a sample. It can fix a sample-wide shift. It cannot fix capture that favours some genes over others, and it cannot change a within-sample rank, so the TEAD score is identical before and after.

| | Pancreatic | Rectal |
|---|---|---|
| Deviation from own type explained by the anchor | 1% | −21% (worse) |
| Explained by the best possible single number | 17% | 12% |
| Explained by expression level, GC content and gene length together | 50% | 45% |
| Left over as gene-specific | 50% | 55% |
| One-direction extreme rate after anchoring (limit) | 99% (68) | 100% (62) |
| Neighbours in own tumour family, of 15 | 14 → 7 | 15 → 13 |

The anchors are not steady on this assay either. The 100 anchor genes scatter about two-fold around their expected levels. A published housekeeping list (9 of 11 genes usable) gives an anchor 0.5 to 1.1 log2 units away from the first.

**B. Removing a Caris per-gene bias, each control corrected by the other: fails both, with real improvement.**

| Held-out tumour | Extreme rate (limit) | Deviation removed | Own-family neighbours | Passed? |
|---|---|---|---|---|
| Pancreatic, corrected by rectal | 48 → 31.5% (31.0) | 64% | 15 → 15 | no, narrowly |
| Rectal, corrected by pancreatic | 41 → 27% (20) | 52% | 15 → 15 | no |

- **This is a weaker test than the three-control version it replaces.** Each correction rests on one tumour, so assay and tumour biology cannot be separated. Both controls are digestive cancers, which makes the correction look better than it would for another tumour type.
- **The bias is shared.** Residuals correlate 0.74 between the two. Pairs of ordinary TCGA tumours of the same types give about 0 (95th percentile 0.21). With no Caris bias at all, the same subtraction makes tumours worse.
- **Part of it is not specific to the hybrid assay.** Residuals of older-assay Caris tumours correlate 0.37 to 0.53 with the hybrid ones on the same genes. The older assay cannot stand in for the hybrid one, though: subtracting its bias barely lowers the extreme rate (48 → 47.5% and 41 → 39%).

**Patient, quality measure only.** With the two-control bias the extreme rate falls from 38–40% to 24–33% (Salmon) and from 38–41% to 27–36% (vendor). It stays above the limit of 20–22% in every cohort.

**More controls would help, with a ceiling.** On two other kits with mixed tumour types, the share of held-out tumours passing the extreme-rate limit rose from 5% and 14% with one control and 11% and 31% with two, to 30% and 43% with ten, then levelled off (33% and 47% with thirty). So one or two controls had little chance of passing even where the method works, and this failure does not rule the idea out. Controls of the same tumour type do better (section 4).

![Caris controls](../results/assay-normalisation/fig6_caris_controls.png)

## 1c. Sensitivity analysis under unvalidated corrections: does the mesothelioma result survive? (December 29)

**Verdict under the pre-written rule: AMBIGUOUS, on all four maps.** The patient keeps a mesothelioma majority under 7 of the 8 corrections, including every one that carries no tumour biology. (One of the seven, the housekeeping anchor, cannot change the map and was included as a check.) It loses the majority under the pancreatic control used alone. That correction drags many tumours towards pancreas, but most known mesotheliomas resist it and the patient does not, so it counts.

This section tests how stable the map is. **None of these corrections passed validation, and nothing here is a corrected measurement.** The project owner asked for it, on the reasoning that a real signal should come through a messy correction. The reading rule was written first (`protocol.txt`, addendum 3).

**The patient's 15 nearest tumours** (primary map: TCGA, assay-robust genes)

| Correction | Salmon table | Vendor table |
|---|---|---|
| None, or housekeeping anchor (no effect on ranks) | 15 mesothelioma | 15 mesothelioma |
| Caris bias, two controls | 13 mesothelioma, 1 pancreas, 1 bladder | 13 mesothelioma, 1 pancreas, 1 bladder |
| **Pancreatic control alone** | **7 mesothelioma, 7 pancreas, 1 bladder** | **4 mesothelioma, 11 pancreas** |
| Rectal control alone | 13 mesothelioma, 1 rectum, 1 bladder | 13 mesothelioma, 1 colon, 1 bladder |
| Generic capture correction | 15 mesothelioma | 15 mesothelioma |
| Expression level, GC and length | 15 mesothelioma | 15 mesothelioma |
| The same, applied to every tumour | 10 mesothelioma, 5 others | 12 mesothelioma, 3 others |
| The same, curve learned on the two controls | 15 mesothelioma | 15 mesothelioma |
| *Not used for the verdict:* | | |
| Caris bias over-applied, x1.5 | 10 mesothelioma, 4 pancreas, 1 bladder | 7 mesothelioma, 7 pancreas, 1 bladder |
| **Caris bias over-applied, x2** | **4 mesothelioma, 10 pancreas, 1 bladder** | **1 mesothelioma, 12 pancreas, 2 others** |
| Level, GC, length over-applied, x1.5 / x2 | 15 / 15 mesothelioma | 15 / 15 mesothelioma |
| Older Caris assay bias | 15 mesothelioma | 15 mesothelioma |
| Caris bias shuffled between genes, three times | 15 mesothelioma | 15 mesothelioma |

![Sensitivity analysis](../results/assay-normalisation/fig7_sensitivity_remap.png)

**What the same corrections do to tumours of known type**
- **They do not create mesothelioma.** On the primary map, none of 929 other cancers on capture or FFPE RNA, none of 320 ordinary TCGA tumours of 32 other types, and none of the 14 known Caris tumours was moved onto mesothelioma. On all genes, 1 of 929 was, and up to 4 when over-applied.
- **They do pull towards the tumour they were learned from.** The two-control Caris bias moved 28% of eligible other cancers onto pancreas, the pancreatic control alone 42%, and the x2 version 49%. The rectal control alone moved 20% onto bowel.
- **Known mesotheliomas mostly keep their label.** The table shows the share keeping their majority.

| Correction | MESOMICS and GSE327166 (169 tumours) | NCI, capture RNA (92 tumours) | Patient |
|---|---|---|---|
| Caris bias, two controls | 97% | 98% | kept |
| Pancreatic control alone | 85% | 95% | lost |
| Caris bias x1.5 | 86% | 97% | kept (Salmon), lost (vendor) |
| Caris bias x2 | 69% | 79% | lost |

So the patient gives way to a pancreatic-type push sooner than most mesotheliomas do. Two readings fit: the sample is a less typical mesothelioma or a mixed one, or its Caris distortion overlaps with the pancreatic control's. These data cannot tell them apart.

**Reverse test (added after the verdict was known, and it cannot change it).** Could a bias like this manufacture the patient's result? The estimated two-control bias was *added* to all 2,954 non-mesothelioma TCGA tumours. One (a stomach cancer) acquired a mesothelioma majority. None did with either control's bias alone or with the x2 version. This is good evidence that the assay did not create the neighbours, but it only covers bias of the kind estimated.

**The outlier gap shrinks but does not close.** With the two-control bias, the patient's distance to its 15th neighbour falls from equal to the largest seen in TCGA to about 0.8 of it. It is still farther out than 95 to 98% of TCGA tumours. Section 1e shows that this is common for capture RNA.

**Other maps**
- **With all genes**, the verdict is the same. The uncorrected majority is weaker (10 and 13 of 15) and becomes 14 with the two-control bias. Only the vendor table loses it (5 of 15) under the pancreatic control.
- **With 493 meningiomas and 29 cancers of unknown primary added**, the verdict is the same. At most one meningioma appears among the patient's neighbours, and no unknown-primary case does.
- **Two other distances** agree: 12 to 15 of 15 with the two-control bias, 2 to 8 under the pancreatic control alone.

**Average distances (primary map).** The mesothelioma average is the patient's nearest class under every correction except the pancreatic control alone in the vendor table, and the x2 Caris bias in both.

### Exploratory only: how far the scores move

These are lowest-to-highest percentiles across no correction and the eight corrections, in three mesothelioma cohorts and both patient tables. **They are not corrected scores, and no version is preferred.**

| Score | Patient, range | Two same-assay controls, range | Typical spread for one ordinary mesothelioma |
|---|---|---|---|
| TEAD, full | 80–100 | 0–40 | 16–27 points |
| TEAD, raised genes | 85–99 | 0–64 | 16–29 points |
| TEAD, lowered genes | 1–91 | 46–100 | 43–66 points |
| 18-gene immune (14 off-panel genes) | 2–44 | 0–52 | 19–29 points |
| Epithelioid minus sarcomatoid | 10–27 | 14–48 | 9–15 points |

- **TEAD stays high in every version.** That fits the project owner's point, and it is a consistent lead. It is not proof: the sample still lands at an extreme for far too many random gene sets, and a percentile near 100 has little room to move. The controls are other cancer types, so their low values do not calibrate a mesothelioma.
- **The TEAD-lowered genes and the immune score are not readable.**
- **The epithelioid–sarcomatoid score stays low to middling**, as before.

**What this does not show.** It does not prove mesothelioma. A tumour type missing from the map, or a bias unlike these, is not tested.

## 1d. What changed because the lung sample is not a same-assay control

**Checked here: confirmed.** The patient's assay sequences about 720 panel genes more deeply. Those genes carry 38–39% of the protein-coding signal in the patient, 35% in the pancreatic control and 39% in the rectal one, but only 7.6% in the lung sample. Ordinary TCGA tumours are at 4–8%. (The separate Caris data search measured 34.8, 32.8, 37.3 and 7.3% with a slightly different gene list.)

| Statement | Before | Now |
|---|---|---|
| Known tumours from the patient's assay | 3 | 2, both digestive |
| Caris correction, held-out pancreatic | 39% (limit 31), fails | 31.5% (limit 31.0), fails |
| Caris correction, held-out rectal | 28% (limit 20), fails | 27% (limit 20), fails |
| "Tumour type still recognisable" (section 1) | not met, because of lung | met; three other conditions still fail |
| Patient's neighbours, pooled Caris bias | 15 mesothelioma | 13 mesothelioma |
| **Patient's neighbours, Caris bias x2** | **12 and 13 mesothelioma** | **4 and 1 mesothelioma** |
| "The lung control loses its own label more easily than the patient" | used as reassurance | withdrawn as a same-assay comparison |
| Reverse test, pooled bias | 0 of 2,954 | 1 of 2,954 |
| Lung control alone (9 and 8 mesothelioma) | counted as a correction | removed |
| Verdicts in 1, 1b and 1c | not valid, fails, ambiguous | the same |

**The important change is the x2 row.** The lung sample had been diluting the pancreatic part of the correction, which made the patient's result look sturdier than it is.

Unchanged: the public-correction tests on 12 datasets, the paired-library comparison, the within-sample score and the reference-number estimates.

## 1e. A mesothelioma cohort on capture RNA (NCI, added December 29)

**What it is.** One hundred mesotheliomas from the National Cancer Institute (PMC9975319): 49 pleural, 48 peritoneal, 2 of the tunica vaginalis and 1 not recorded. Ninety are recorded as epithelioid, 7 biphasic and 1 sarcomatoid. The published gene counts were used.

**What it is not.** It is not Caris RNA and has no panel boost (panel genes 6.4%).
- **It behaves like capture RNA.** Its gene-by-gene shift from TCGA mesothelioma correlates 0.64 with the known capture shift, against 0.15 for MESOMICS and 0.32 for GSE327166. Mitochondrial genes are almost absent (0.1%, against 7% in frozen polyA samples).
- **It is a different kind of capture.** Its shift matches the Exceptional Responders set (0.85) far better than the patient (0.46) or the two Caris controls (0.41 and 0.47).
- **Whether the RNA was FFPE is not stated.** The paper says so only for the DNA.

**The map recognises capture mesotheliomas.** The pre-stated bar was 80%.

| Group | On assay-robust genes | On all genes |
|---|---|---|
| All | 92 of 100 | 86 of 100 |
| Pleural epithelioid | 38 of 41 | 35 of 41 |
| Peritoneal epithelioid | 46 of 48 | 43 of 48 |
| Pleural biphasic | 6 of 7 | 6 of 7 |
| Pleural sarcomatoid | 0 of 1 (sarcoma) | 0 of 1 (sarcoma) |
| Tunica vaginalis | 1 of 2 | 1 of 2 |

Five of the 8 misses landed on lymphoma, which would fit samples rich in immune cells. The table gives the site of the disease, not of the biopsy, so it says nothing about brain metastases.

**The patient against this cohort**

| Question | Patient | NCI mesotheliomas | Inside their range? |
|---|---|---|---|
| Distance to TCGA | 17.9 and 18.3 | patient at the 86th and 89th percentile | **yes** |
| Distance to other NCI tumours | 1.35 and 1.41 times their 95th percentile | farther out than all 100 | no |
| Random gene sets at an extreme | 40 and 42% | median 8%, 95th percentile 20% | no |

- **The distance from TCGA is no longer a warning by itself.** It is what many capture mesotheliomas show.
- **The other two rows mostly reflect a change of laboratory.** Mesotheliomas from the other three cohorts have median rates of 29 to 37% against NCI. The patient is still at the high end: 0, 2 and 21% of them reach its rate.
- **Neighbours when NCI is added to the map are not evidence.** On all genes, 12 and 9 of the patient's 15 neighbours become NCI mesotheliomas. But so do most neighbours of other cancers on similar kits: all 53 CMI breast cancers and all 34 lung cancers in one set get an NCI majority. The cohort attracts samples by chemistry. On assay-robust genes the patient stays with TCGA mesothelioma (13 and 15 of 15).

**Exploratory: scores within this cohort, uncorrected**

| Score | Patient percentile | Matched random sets do as well (p, three kinds of match) |
|---|---|---|
| TEAD, full | 96 and 97 | 0.06 to 0.11 |
| TEAD, raised genes | 99 and 99 | 0.10 (size only); 0.001 to 0.012 (matched for expression, or expression and capture shift) |
| TEAD, lowered genes (low expected) | 48 and 36 | 0.45 to 0.86 |
| 18-gene immune (low tested) | 3 and 3 | 0.18 to 0.45 |
| Epithelioid minus sarcomatoid (low tested) | 4 and 3 | 0.13 to 0.40 |

**TEAD is high here too, but not distinguishable from chance under the project's rule**, which needs all three kinds of match at 0.05 or below. The raised genes pass two of three. This is a further hint in the same direction, not a confirmation, and the lowered genes do not support it.

## 2. Known Caris tumours on the same map

The question was whether Caris RNA by itself pushes a sample towards mesothelioma. Known Caris tumours were placed on the 33-type map exactly as the patient was. **Only the first two controls are from the patient's assay.**

| Sample (assay-robust genes, all-gene distance) | 15 nearest tumours | Mesothelioma | Distance vs patient |
|---|---|---|---|
| Patient | 15 mesothelioma | 15 | 1.00 |
| **Same assay:** pancreatic | 6 pancreatic, 5 bile duct, 3 stomach, 1 colon | 0 (nearest is rank 657) | 1.20 |
| **Same assay:** rectal | 8 rectal, 7 colon | 0 (rank 755) | 0.93 |
| Older assay: lung (choriocarcinoma features, vendor table) | 5 lung adeno, 3 stomach, 3 oesophagus, 2 pancreatic, 1 lung squamous, 1 colon | 0 (rank 143) | 0.96 |
| Older assay: 8 thyroid tumours | 15 thyroid in all 8 | 0 (rank 116–426) | 0.77–1.02 |
| Older assay: prostate, primary and dural metastasis | 15 prostate in both | 0 (rank 275, 345) | 0.85, 0.98 |
| Older assay: prostate, brain neuroendocrine metastasis | 8 breast, 2 lung adeno, 2 uterine, 1 prostate, 2 other | 0 (rank 103) | 1.09 |

**None of the 14 gained a mesothelioma neighbour, in any gene set or distance.** That supports the patient's placement being about the tumour and not the vendor's process.
- **For the patient's own assay the evidence is two tumours**, both digestive.
- **The brain metastasis matters in two ways.** Brain tissue and an FFPE Caris library did not create a mesothelioma result. But the map did not recognise that tumour either: a changed (neuroendocrine) tumour can get a confident-looking wrong neighbourhood.
- **The pancreatic control is a weak success.** On all genes its neighbours are 7 stomach, 4 oesophagus, 3 colon and 1 pancreatic, and in all-gene distance it sits farther out than any TCGA tumour.

Across the public held-out sets, 4 of 929 non-mesothelioma tumours had a mesothelioma majority among their neighbours.

## 3. The within-sample comparison: real power, unsupported in this patient

The score asks whether genes that TEAD switches on are higher than genes matched for expression, variability, GC content, length and capture shift, in the same sample.

**It has power.**
- It separates NF2-lost from wild-type mesotheliomas with AUC 0.76 (95% interval 0.64–0.87; 27 vs 52 tumours), and NF2-or-LATS-lost ones with 0.74 (0.62–0.84). This is no better than the ordinary cohort score.
- TEAD inhibitors lowered it in all 18 cell-line comparisons, by 0.8 to 3.8 units. MAPK inhibitors, used as a control, moved it by −1.2 to +0.4.
- It is not a clean test for one tumour: 55% of altered and 17% of wild-type tumours reach p ≤ 0.05.

**The patient scores high.** z is 5.2 (Salmon) and 6.0 (vendor table). That is the 91st / 92nd / 92nd percentile of TCGA, MESOMICS and GSE327166, above all 52 wild-type TCGA tumours, and at the 77th percentile of the 31 with NF2 or LATS loss. The patient has a LATS1 truncation, so this direction is plausible.

![Patient against genotyped mesotheliomas](../results/assay-normalisation/fig5_patient_within_sample.png)

**It is not supported, for these reasons:**

1. **The score did not meet its pre-stated usability rule on this kind of RNA.** Known tumours should reach p ≤ 0.05 at most 10% of the time, or no more often than their standard-library pairs. Three unpaired datasets exceed that: Exceptional Responders 30%, brain metastases 17%, one breast set 12%. Tumour type may explain it, since 46–47% of ordinary colorectal tumours also pass, but that was not shown. The version that also subtracts TEAD-lowered genes stays at 0–4%; it was a secondary measure.
2. **A second, independent TEAD gene list does not confirm it.** With shared genes removed, z is 0.7 (Salmon) and 1.4 (vendor), at the 69th / 62nd / 84th percentile with Salmon. The list has only 18 genes and weaker power (AUC 0.70), so this is a failure to confirm, not a contradiction.
3. **The gene-set p-value (0.0002) should not be quoted.** About 30% of ordinary mesotheliomas also pass that test at 0.05. Compared tumour against tumour, the patient's p is 0.11 to 0.14.
4. **Assay error could account for part of it.** Subtracting the largest upward error seen in any pair (2.1 units) leaves the patient at the 73rd to 80th percentile. For the secondary version one outlying pair gives 4.6 units, which would leave the 36th to 50th.

In its favour, dropping the most extreme genes does not change the result (z 5.3), and capture or FFPE lowered the score in two of the three paired sets. The patient is above 95–100% of epithelioid tumours and near the middle of sarcomatoid ones in TCGA and MESOMICS (50th and 62nd; 88th in GSE327166), so the score may be tracking tumour state as well as Hippo loss.

![Power of the within-sample score](../results/assay-normalisation/fig4_within_sample.png)

## 4. How many same-assay references are needed

- **Same tumour type helps most.** With 10 to 20 references of the same type and assay, the extreme rate falls to 8–11% in three cohorts, but stays at 16–26% in the other five.
- **Other tumour types help less.** Twenty to thirty mixed references took it from 33–38% to 21–23%.
- **The two known same-assay tumours are not enough.** See section 1b.
- **For a percentile inside a same-assay cohort:** the 95% margin near the 95th percentile is about ±10 points with 20 tumours, ±5.5 with 60 and ±4 with 100. If the patient topped every reference, 59 would be needed to exclude a true position below the 95th.
- **More samples do not remove all error.** Against the standard library, error fell to 5 points in SU2C but stayed near 20 in Tempus however many references were used.

![References needed](../results/assay-normalisation/fig3_references_needed.png)

**Where they could come from** (nobody was contacted):

| Route | What it gives | Obstacle |
|---|---|---|
| One total-RNA or polyA library, or YAP/TAZ staining, on this patient's tissue | Avoids the capture problem; probably the fastest | Needs tissue; staining needs a pathologist |
| Caris, de-identified mesothelioma RNA | The exact reference needed | Needs a data agreement or research request |
| Known tumour blocks run on the Caris assay | A direct per-gene correction | Cost and access |
| NCI-MATCH (dbGaP) | 472 FFPE capture profiles, 3 labelled mesothelioma, one arm chosen for NF2 loss | Controlled access; different kit |
| EGAS00001005255 | FFPE on three capture kits with matched frozen RNA | Controlled access |

## 5. What this cannot establish

- Whether TEAD output is truly raised in this tumour, or whether a TEAD inhibitor would work.
- That normalisation is impossible. Four public corrections, a housekeeping anchor and a Caris correction from one or two tumours failed on this data. A Caris-specific reference set could succeed.
- How large the Caris kit's own shift is. Two single tumours, both digestive, cannot separate the kit from the tumour.
- Anything new about the immune or epithelioid–sarcomatoid scores. They were not recomputed, because the correction failed.

## 6. Method notes, changes and errors

**Changes after the protocol** (`protocol.txt`):
- The stress tests in section 3 were written *after* the patient's high within-sample score was seen, and before any of them was run. The pass rule is in the same file. **The verdict turns on one choice I made.** I removed the genes shared with the first list from the second, so that the check was independent. This was fixed in the code before the run but not spelled out in the protocol. With them left in (43 genes), z is 2.8 and 3.8 and the stress-test rule would pass. The usability rule in point 1 would still fail.
- Added without being in the protocol: the cross-laboratory baseline, the same-vendor correction, the accuracy test of offsets, and the rectal and lung neighbour controls.

- Section 1c has its own rules (addendum 3). The reverse test was my addition after the verdict was known. The meningioma and unknown-primary classes were rebuilt from the same files as `analysis/cup_meningioma_controls.py`, because that script builds them internally.
- Section 1b has its own rules (addendum 2, revised in addendum 4). The one-control test that now is section 1b was first run as an extra after the three-control version failed, so its result was known before it became the main test.
- Sections 1d and 1e follow addendum 4, written before those runs. The checks on whether the NCI cohort attracts samples by chemistry were added after a first look.
- The published housekeeping genes were typed from memory of Eisenberg and Levanon 2013, because no list is held locally. They are a cross-check only.

**Errors made along the way:**
- **I called the Caris lung sample a same-assay control without checking.** One look at its panel genes would have shown it was not (section 1d). The older assay was found in the separate search for Caris data, not by me.
- I wrote that no open mesothelioma cohort on capture RNA existed. The NCI cohort does (section 1e).
- One step that writes the verdict crashed on its first run, and one figure panel had to be redrawn. No numbers were affected.
- The first version did not feature a Caris-specific correction. It was only a brief exploratory check, when it deserved its own test and rules.
- I suspected the pancreatic reference had been processed without bias correction. It had not; re-running it gave an identical file.
- An early trial run without the GDC datasets selected a different correction (C2). Its numbers were discarded.
- The first GDC download method stalled and was replaced.

**Not obtained:** the two controlled-access sets above; raw MET500 capture values; any mesothelioma on the Caris hybrid assay; any other open Caris hybrid-assay RNA beyond the pancreatic and rectal cases. The SU2C bulk files returned errors (404 and 403), so the same study was read through cBioPortal's public API.

**Data cautions:** Tempus values look vendor-normalised. The older-assay lung sample has only the vendor's table and unusual histology. The NCI tables are licensed CC BY-NC-ND and the thyroid and prostate reads state no licence: local analysis only. The rectal sample was quantified here from public reads.

**Rerun:** `.venv/bin/python analysis/assay_normalisation.py` (seed 41; the last run took an hour on a busy laptop). Sources and checksums: `references/assay-normalisation/manifest.json`; inputs and outputs: `results/assay-normalisation/manifest.json`.

Tables: [held-out validation](../results/assay-normalisation/heldout_validation.tsv) · [same-vendor validation](../results/assay-normalisation/same_vendor_validation.tsv) · [paired truth](../results/assay-normalisation/paired_truth.tsv) · [neighbour control](../results/assay-normalisation/same_assay_neighbour_control.tsv) · [patient quality](../results/assay-normalisation/patient_and_same_vendor_quality.tsv) · [cross-laboratory baseline](../results/assay-normalisation/cross_cohort_baseline.tsv) · [within-sample power](../results/assay-normalisation/within_sample_power_genotype.tsv) · [TEAD inhibitors](../results/assay-normalisation/within_sample_tead_inhibitors.tsv) · [stress tests](../results/assay-normalisation/within_sample_stress_tests.tsv) · [housekeeping anchor](../results/assay-normalisation/vendor_A_housekeeping_anchor.tsv) · [Caris leave-one-out](../results/assay-normalisation/vendor_B_leave_one_out.tsv) · [residual correlations](../results/assay-normalisation/vendor_B_residual_correlation.tsv) · [controls needed](../results/assay-normalisation/vendor_X2_controls_needed.tsv) · [remap: neighbours](../results/assay-normalisation/sensitivity_neighbours.tsv) · [remap: control rates](../results/assay-normalisation/sensitivity_control_rates.tsv) · [NCI: tumours on the map](../results/assay-normalisation/nci_true_positive_rate.tsv) · [NCI: patient position](../results/assay-normalisation/nci_patient_position.tsv) · [NCI: chemistry](../results/assay-normalisation/nci_capture_shift.tsv) · [NCI: exploratory scores](../results/assay-normalisation/nci_exploratory_scores.tsv) · [remap: reverse test](../results/assay-normalisation/sensitivity_reverse_test.tsv) · [remap: score ranges](../results/assay-normalisation/sensitivity_exploratory_ranges.tsv) · [references needed](../results/assay-normalisation/references_needed_for_offset.tsv) · [not obtained](../results/assay-normalisation/not_obtained.tsv)

Builds on: [drug pathways](drug-pathways-2026-12-28.md) · [capture-panel bias](capture-panel-bias-2026-12-28.md) · [capture-robust map](capture-robust-map-2026-12-28.md)
