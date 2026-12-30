# Which kind of mesothelioma does the RNA look like?

> **Superseded in part (December 28, 2026).** The placement below nearly all epithelioid tumours holds numerically but fails a random-gene-set test on this capture assay, and many non-mesothelioma tumours score as low. It shows the tumour lacks the epithelioid mesothelioma programme; it is not a subtype call. The "poorly differentiated rather than sarcomatoid" interpretation rested on single-gene z-scores and is withdrawn. See [the case report](case-report-2026-12-28.md) and [capture-robust map, section D](capture-robust-map-2026-12-28.md).

Research checkpoint, December 18, 2026; written up December 28. Existing July pretreatment
brain-specimen TPM export and public pleural mesothelioma cohorts only. No FASTQs, no patient
uploads, no Yuga Bio or Modal. **Result: the transcriptome sits outside the epithelioid range in
all three cohorts, at the sarcomatoid end of the score — but the marker detail reads more like
loss of epithelioid differentiation than frank sarcomatoid conversion.** This is resemblance in
one specimen, not a histological subtype assignment.

This report documents analysis outputs produced on December 18 (`results/meso-subtype/`) by
`analysis/meso_atlas.py` and `analysis/meso_subtype_map.py`, which had no written report and no
Casebook entry until now. The numbers are unchanged; nothing was refitted.

## Why this question matters

The existing work established a mesothelioma *resemblance* signal without settling the
diagnosis. Subtype is a separate question with separate consequences. The VT3989 phase 3
[NCT07824986](https://clinicaltrials.gov/study/NCT07824986) requires advanced **epithelioid**
pleural mesothelioma. And subtype changes how the earlier Hippo result should be read: the broad
TEAD score ranks at the 98.2nd percentile among TCGA epithelioid tumors but only the 76.9th
among MESOMICS sarcomatoid tumors. If the tumor is not epithelioid-like, the TEAD elevation is
less exceptional than the headline percentile suggests.

## Cohorts

| Role | Data | Samples | Subtype labels |
|---|---|---:|---|
| Gene selection + map | Treehouse TCGA MESO | 87 | 57 epithelioid, 23 biphasic, 2 sarcomatoid, 5 unspecified |
| Gene selection + map | MESOMICS | 109 | 71 epithelioid, 25 biphasic, 13 sarcomatoid |
| **Held-out test** | GSE327166 | 79 | 40 epithelioid, 23 biphasic, 16 sarcomatoid |

GSE327166 was **not used to choose genes**, which makes its agreement the only non-circular
check here. Its per-specimen labels come from slide histology.
[GSE327166](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327166);
[MESOMICS](https://www.nature.com/articles/s41588-023-01321-1).

## Method

Within-sample fractional ranks across genes shared by all cohorts and the patient export. Each
cohort's average profile is removed before the maps are fitted, so cohort batch is not the
leading axis. 100 epithelioid-direction and 100 sarcomatoid-direction genes were selected from
TCGA and MESOMICS only; score = mean rank of epithelioid genes minus mean rank of sarcomatoid
genes, so **high = epithelioid**. Maps were fitted on the 271 reference tumors and the patient
projected afterward — the patient's values never influenced gene selection, the embedding or the
score definition.

## The result

Patient percentile within each pathology subtype group:

| Cohort | Within epithelioid | Within biphasic | Within sarcomatoid |
|---|---:|---:|---:|
| TCGA (n=57 / 23 / 2) | **0.0** | 21.7 | 100.0 |
| MESOMICS (n=71 / 25 / 13) | **1.4** | 20.0 | 92.3 |
| GSE327166, held out (n=40 / 23 / 16) | **0.0** | 21.7 | 87.5 |

The patient scores below essentially every epithelioid tumor in all three cohorts, including the
held-out one, and at or near the top of the sarcomatoid range. Group medians run +0.30 / +0.25 /
+0.22 for epithelioid and −0.18 / −0.19 / −0.18 for sarcomatoid, so the three cohorts place the
epithelioid and sarcomatoid poles in the same positions — the patient falls at the sarcomatoid
pole. TCGA's sarcomatoid group has only two tumors; its 100th percentile means "above both" and
carries almost no information. MESOMICS and GSE327166 carry that comparison.

![Mesothelioma-only atlas](../results/meso-subtype/meso_atlas.png)

## Where it gets more interesting than the score

The marker-level picture is not a clean sarcomatoid profile. Z-scores against the pooled
reference:

- **Epithelioid differentiation markers are strongly down:** PDZK1IP1 −3.45, CLDN15 −3.21,
  PRR15 −2.87, ELMO3 −2.10, RERG −2.17, SGPP2 −2.03, LRRN4 −1.83, ITLN1 −1.70, UPK3B −1.65.
- **Core epithelial and mesothelial identity is retained:** CDH1 +1.08, WT1 +0.89, KRT5 +0.53,
  MSLN +0.34, KRT19 +0.13, EPCAM −0.01.
- **EMT transcription factors are partly up, myofibroblastic conversion is not:** ZEB1 +1.93,
  SNAI2 +1.17, LOXL2 +0.87, COL5A1 +0.77 — but TWIST1 −2.06, ACTA2 −2.40, TGFBI −2.53,
  VIM −0.07, PRRX1 −0.07.

A frank sarcomatoid tumor would generally lose CDH1/EPCAM/keratins and gain VIM and ACTA2. This
sample keeps the epithelial core while losing the fine-grained mesothelial differentiation
program — which is what the score's epithelioid pole is largely built from. **Interpretation, not
established fact: this reads as poorly differentiated rather than sarcomatoid.** That is notably
consistent with the wording of the two signed pathology reports — Brigham's "metastatic poorly
differentiated carcinoma" and Tata's historical "epithelioid poorly differentiated metastatic
epithelial tumor" — reached from expression rather than morphology.

![Subtype marker heatmap](../results/meso-subtype/subtype_gene_heatmap.png)

## What this cannot establish

- **One specimen, wrong compartment.** The patient RNA is a July brain metastasis; all 271
  reference tumors are pleural primaries. Metastatic and primary sites differ in expression
  independently of subtype.
- **Admixture is a live alternative explanation.** The earlier work already put the epithelial
  proxy at the 3.4th / 6.4th percentile and astroglial and neuronal proxies above every
  reference. Brain and stromal content can depress a mesothelial differentiation score without
  the tumor cells being any less epithelioid. Nothing here deconvolves cell fractions.
- **Assay mismatch persists.** Vendor capture/FFPE chemistry versus polyA reference libraries;
  within-sample ranks reduce but do not remove gene-specific bias.
- **No histology was reviewed here.** Pathology subtype is assigned on morphology by a
  pathologist. Caris reported "Mesothelioma, NOS" and never assigned a subtype; this analysis
  does not substitute for that.
- **No eligibility conclusion.** Whether the NCT07824986 epithelioid requirement is met is a
  pathology and trial-team determination. This result is a reason to raise the question, not an
  answer to it.

## What would resolve it

Expert subtype assignment on the existing blocks is the direct route, and the material exists at
Tata and DFCI. Spatial profiling on the brain block — a CosMx run has been offered — would
separate tumor-cell expression from brain and stromal admixture, which is the single confound
doing the most work against every interpretation above. Matched RNA from the November station-7
node would test whether the profile holds at a second site after treatment; no such sequencing
exists yet.
