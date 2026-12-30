# Case analysis report — December 28, 2026

Research support for a family preparing for a case meeting and an oncology appointment. It is not a diagnosis, a treatment recommendation, a response prediction or a trial-eligibility determination. One pretreatment specimen (July 2026 cerebellar metastasis) underlies almost all of it.

## Bottom line

1. **Lineage is unsettled.** On RNA the tumour's nearest neighbours are mesotheliomas, and the DNA profile fits mesothelioma. Against that, the stains fit mesothelioma poorly, two of three pathology laboratories read it as an epithelial tumour or carcinoma, and the first outside diagnosis was metastatic urothelial carcinoma. The sample is also farther from its neighbours than almost any reference tumour, has only two same-assay controls, and has not been compared with a BAP1-lost carcinoma. This needs pathology (section 8). The lineage evidence is set out for outside readers in `evidence-report-2026-12-29.md`.
2. **Subtype.** The RNA cannot call a subtype. It shows the tumour lacks the epithelioid mesothelioma programme, which many non-mesothelioma tumours also lack.
3. **Best-established biomarker.** MTAP loss: deleted on the Caris exome, and MTAP protein lost on two separate pathology reports. The cell-line rationale for MTA-cooperative PRMT5 inhibitors is solid; clinical evidence in mesothelioma is preliminary.
4. **TEAD inhibitors: not resolvable from these data.** The DNA shows LATS1 with no intact copy, but NF2 is intact, the RNA pathway scores are uninformative on this assay, and cell-line data do not show extra YAP/TEAD dependence for LATS-altered, NF2-intact tumours, at low power. No validated biomarker for this class exists, and the reported clinical activity is in mesothelioma unselected for these lesions.
5. **The RNA assay limits everything.** This is a capture library with about 720 panel genes inflated six-fold. Percentile claims about single genes or gene sets from this sample are unreliable unless they pass a random-gene-set test; most did not.

The grades in this report describe how well a biomarker is shown to be present. They do not rank drugs or trials. Several statements in earlier notes are withdrawn; see section 9.

## 1. What data exists

| Data | State |
|---|---|
| Caris tumour exome and whole-transcriptome raw files (9 files, 33.6 GB) | On the DGX Spark, SHA-256 verified |
| Caris October release (copy-number segments, all-genes VCF, fusion outputs, capture BED) | On Spark, verified, first analysed today |
| Brigham OncoScan SNP array report (Dec 3) | Located and read today; raw array files not held |
| Brigham pathology review and NGS panel (Nov 20) | Report only |
| Tata pathology, node biopsies, germline panel, imaging reports, labs | Reports in the family's Drive; about 130 PDFs listed, most not read |
| Family's living clinical timeline | Re-exported today, records to Dec 21 |
| Same-assay reference: an openly released Caris RNA sample from an unrelated pancreatic-cancer patient | On Spark, verified |

RNA library facts recovered from the raw data: hybrid capture, reverse-stranded, 23.2 million read pairs, 80% mapped. An independent re-quantification agrees with the vendor table (Spearman 0.96).

Germline testing (Tata, 84 genes) found the BAP1 and APC variants absent in blood, so they are somatic.

Not searched: the case mailbox after Dec 5 (connector needs re-authorising). Not held: any patient-level response data from the trials.

## 2. The assay problem, and the test now applied to every RNA claim

- **Panel inflation.** The 707 measurable genes on Caris's 720-gene panel take 38% of the expression signal (TCGA tumours: median 4.8%, maximum 9.7%) and sit about six-fold high. Cancer genes not on the panel are not inflated. A second Caris patient shows the same (35%). Raw values for panel genes (CCND1, YAP1, NF2, BAP1, WT1, GATA3, ALK, EPCAM, CDK4, CDK6, RB1 and others) cannot be compared with public cohorts.
- **Scatter beyond the panel.** Even on assay-robust, off-panel genes, 38–50% of random gene sets place this sample beyond the 95th or 5th percentile of a mesothelioma cohort. For ordinary mesotheliomas the figure is about 10%. Among single robust genes, 18% sit at or above the 95th percentile in all three cohorts.
- **Caris-specific correction, tested on known Caris tumours first (Dec 29): promising but failed.** Housekeeping-gene anchoring explains 1–2% of the deviation; the distortion is gene by gene. A per-gene bias learned from two Caris tumours and applied to a third removes 46–55% of its deviation for the two digestive-tract tumours (ordinary TCGA tumours: about 0%), so the bias is real and shared. It still failed its pre-set rule on all rotations, and it carried the training tumours' biology into the lung sample (13 of 15 neighbours became pancreatic). The lung sample later proved to be from Caris's older assay; rerun with only the two same-assay controls, each still failed when held out (extreme rate 31.5% against a limit of 31.0% for pancreatic, 27% against 20% for rectal). Two digestive controls are too few.
- **Consequence.** A gene-set percentile from this sample counts as evidence only if it beats size-matched and expression-matched random sets. The test is roughly calibrated (about 5% of ordinary tumours trip it) but has little power here, so a failure means "uninformative", not "absent".
- **Not affected.** DNA findings, protein stains and cell-line data.
- **Less affected, not unaffected.** Nearest-neighbour analyses average over about 10,000 genes and have partial controls. The scatter is not symmetric (more genes sit high than low), and mesothelioma is the default landing class for some tumours missing from the reference (most meningiomas, before meningiomas were added). A same-assay control now exists, and it is small: two Caris tumours run on the same hybrid assay (pancreatic, rectal) have no mesothelioma among their 15 neighbours and land on the right organ group. A third Caris tumour (lung) was run on Caris's older RNA-only assay (panel genes 7.6% of signal against 35–39% here), so it is not a same-assay control; it and 12 other older-assay Caris tumours (thyroid, prostate) also have no mesothelioma neighbours. Both same-assay controls are digestive tumours.
- **Sensitivity to imperfect corrections (Dec 29; not a corrected measurement).** No correction passed validation, so each was applied anyway to see whether the mesothelioma neighbours survive. They hold at 15 of 15 under no correction, a generic capture correction, and an expression-level/GC/length correction; 13 of 15 under the bias measured from the two Caris controls; 10–12 when level/GC/length is also applied to the reference. They break when the correction comes from the pancreatic control alone (7 and 4 of 15 on the two tables, the rest pancreatic) or when the Caris bias is applied at double strength (4 and 1). The pre-written verdict was "ambiguous", not "holds". Controls: the same corrections moved 0 of 929 other capture/FFPE cancers and 1 of 2,954 TCGA tumours onto mesothelioma, so they do not manufacture the result; but the pancreatic-alone correction pushes 42% of unrelated tumours onto pancreatic cancer, and 85–95% of known mesotheliomas keep their majority under it where the patient does not. The patient gives way sooner than most mesotheliomas; a less typical tumour and a distortion overlapping the pancreatic control's are both possible. In an open NCI cohort of 100 capture-sequenced mesotheliomas, 92% map to mesothelioma, and the patient's distance from TCGA is at the 86–89th percentile of theirs, so being far from TCGA is not by itself a warning. Detail: `notes/assay-normalisation-2026-12-28.md` sections 1c–1e.
- **Normalisation was attempted and failed validation.** A per-gene correction learned from 12 public capture or FFPE datasets (929 samples) removed little of the scatter in held-out samples (extreme rate 36.8% to 31.8%) and met none of four pre-set conditions, so no corrected scores were computed for the patient. The "about 10%" baseline is also optimistic: ordinary mesotheliomas judged against another laboratory's cohort reach 18–34%, though at most 9% of them reach the patient's rate.

Detail: `capture-panel-bias-2026-12-28.md`, `outlier-decomposition-2026-12-28.md`, `capture-robust-map-2026-12-28.md`, `drug-pathways-2026-12-28.md` (section 0).

## 3. Is it mesothelioma?

### Evidence for
- **DNA.** BAP1 frameshift with the other copy lost; deletion at 9p21 covering CDKN2A, CDKN2B and MTAP (zygosity in section 5); no TP53 mutation, though 17p has lost one copy; low mutation burden. In TCGA, BAP1 mutation with loss of the other copy and CDKN2A homozygous deletion co-occur in 14 tumours: 5 of 86 mesotheliomas and 9 of roughly 9,900 others (3 clear-cell kidney). TCGA over-represents mesothelioma, so this raises the odds without settling them.
- **Nearest neighbours.** Among 3,041 TCGA tumours of 33 types, on assay-robust genes, all 15 nearest neighbours are mesothelioma. This holds when 493 meningiomas (13 BAP1-altered) and 29 unknown-primary carcinomas are added as possible answers; the nearest meningioma ranks 423rd. Two qualifications: on one gene subset (genes with negligible brain expression) the neighbours become uveal melanoma with no mesothelioma, and the mesothelioma centroid is only 4–5% nearer than the sarcoma centroid.
- **Controls on that result.** Cerebellar-type RNA is about 1–8% and does not create mesothelioma neighbours (1 of 435 other tumours mixed with cerebellum); glial content could be higher and was not tested. Brain metastases of known origin are labelled correctly in 108 of 121 cases. On the same gene set, 20 of 1,087 non-mesothelioma capture or FFPE profiles are falsely labelled mesothelioma (1 of 219 outside the largest cohort), and 3 reach 15 of 15.
- **Marker pattern.** High keratins with CLDN4 near zero (both off-panel; met on one RNA table and narrowly missed on the other). The pattern occurs in 97 of 168 epithelioid, 36 of 71 biphasic and 9 of 31 sarcomatoid mesotheliomas, 0 of 29 unknown-primary carcinomas and 9 of 2,071 TCGA carcinomas (6 of them thymic).
- **Later tissue.** A November node biopsy, taken after two treatment cycles and with few cells, was read as "suggestive of an atypical mesothelial proliferation" with MTAP lost; the report advised a further biopsy.
- **Caris's own classifier, on its own assay.** Caris's GPSai compares the tumour's DNA and RNA with other tumours in the Caris database and reported a mesothelial origin at 99% probability, on a specimen submitted as unknown primary. Because it is trained on Caris-assayed tumours, the cross-assay bias that limits every comparison in this report does not apply to it. It is not independent of the BAP1 and 9p21 findings, its probability is not a calibrated chance of being right for an atypical presentation, and how many mesotheliomas it was trained on is not known here. Caris also reports mesothelin RNA at the 99th percentile of its unknown-primary cohort and describes the histology as consistent with mesothelioma.

### Evidence against, or unexplained
- **No pleural or other primary** on imaging; presentation in brain and thoracic nodes; no known asbestos exposure.
- **Stains fit mesothelioma poorly.** WT1 and D2-40 negative; calretinin and GATA3 listed positive in the stain list the Caris report quotes (partly performed elsewhere, extent not given) but scattered or focal at Tata; CK7 positive, CK20 focal; PAX8, TTF1, NKX3.1 negative. The published GATA3-positive, WT1-negative pattern is in sarcomatoid mesothelioma with diffuse GATA3; the recorded morphology here is epithelioid and GATA3 is scattered, so that literature does not clearly apply.
- **Urothelial origin was the first outside diagnosis**, and a CK7-positive, GATA3-positive, CK20-focal, 9p21-deleted tumour is compatible with it. On RNA, bladder cancer is not among the neighbours and 1 of 100 bladder cancers shows the keratin/CLDN4 pattern; Caris reports uroplakin negative. This alternative has not been tested with a dedicated contrast.
- **Institutions disagree.**

  | Read | Specimen | Conclusion |
  |---|---|---|
  | First outside report | Brain | Metastatic urothelial carcinoma, poorly differentiated |
  | Tata, Sep 18 | Brain and first node block | "Epithelial tumor, metastatic"; epithelioid morphology; p16 and MTAP lost; asked for review of lung, pleura, peritoneum and paratesticular region |
  | Caris | Brain | Label changed from unknown primary to mesothelioma at the ordering physician's request, citing BAP1, 9p21, mesothelin RNA, calretinin and a classifier match (the classifier shares the DNA inputs) |
  | Tata, Nov 18 | Subcarinal node, post-treatment | "Suggestive of an atypical mesothelial proliferation"; MTAP lost |
  | Brigham, Nov 20 | Brain | Metastatic poorly differentiated carcinoma, uncertain primary; no mesothelial marker, BAP1, MTAP or claudin-4 stain in the panel as extracted |

  The Brigham array laboratory reads the copy-number pattern as consistent with poorly differentiated carcinoma and non-specific.
- **The sample remains an expression outlier** after every correction, at the far end even of capture, FFPE and brain-metastasis samples of known type (about 8% are as far out).
- **Unexplained genes.** FOXC1, FOXC2 and FOXD1, associated with the meninges, are higher than in nearly all 275 mesotheliomas though below typical meningioma levels. UPK3B and ITLN1 are low for a mesothelioma. Given section 2, single-gene observations like these are descriptive only.
- **Untested alternative.** No labelled BAP1-lost, poorly differentiated carcinoma was available. The unknown-primary cohort is 29 cases from one source.
- **Genome-wide loss of heterozygosity (about 82% by whole chromosomes and arms)** is rare in every tumour type (18 of 10,674 TCGA tumours at or above it) and does not point to a lineage. None of 51 comparably high-LOH TCGA tumours carries a BAP1 mutation, and the nearest arm-level patterns include an excess of lung squamous tumours (platform caveats apply). Caris's own LOH figure of 19% uses a different metric that excludes whole-chromosome events; the two do not conflict. The published near-haploid mesothelioma subgroup has SETDB1 mutation and intact BAP1, which does not match; its survival figures should not be applied here.

### Graded alternatives (RNA evidence only; judgement)

| Alternative | RNA evidence against it | Main caveat |
|---|---|---|
| Ordinary meningioma | Strong | No meningioma run on this assay; FOX genes raised |
| BAP1-altered meningioma | Moderate | One cohort, n=13 |
| Common carcinoma types | Strong | Contrast genes chosen on TCGA |
| Poorly differentiated carcinoma of unknown primary | Moderate to weak | Small cohort, BAP1 status unknown |
| Ordinary lung adenocarcinoma or squamous | Strong | On a stricter multi-laboratory contrast the patient sits in the low tail of mesothelioma |
| Poorly differentiated lung carcinoma (TTF1/napsin-low by RNA) | Moderate | Defined by RNA, not pathology |
| Sarcomatoid or pleomorphic lung carcinoma | Weak to moderate | 15 profiles on other platforms; BAP1 status unknown |

**Lung cancer, tested directly (Dec 29).** No lung tumour reaches the patient's mesothelioma-versus-lung score: 0 of 774 ordinary TCGA lung tumours, 0 of 52 lung brain metastases, 0 of 64 capture or FFPE lung profiles, 0 of 15 sarcomatoid lung profiles; 0 of 2,000 random gene sets reproduce the separation, and three Caris tumours (two same-assay, one older-assay lung) score on the lung side. Two points undercut it as support for mesothelioma. The score reflects lung genes being absent more than mesothelioma genes being present: the mesothelioma half is only at the midpoint, below 171 of 188 external mesotheliomas. And sarcomatoid change moves lung tumours toward mesothelioma on this score (7 of 7 paired samples). What still separates the patient from sarcomatoid lung cancer is high keratin with CLDN4 absent. Raw WT1 and NKX2-1 RNA values are not usable as evidence; same-vendor rectal and pancreatic tumours read similarly.

No probability is offered. An earlier advisory estimate favouring mesothelioma predates the null tests and did not take account of the Tata September read, CK20 or the urothelial history; it should not be quoted.

Detail: `cup-meningioma-controls-2026-12-28.md`, `loh-lineage-2026-12-28.md`, `copy-number-loh-2026-12-28.md`.

## 4. Which subtype?

- The patient scores below nearly all epithelioid mesotheliomas on a validated epithelioid–sarcomatoid axis (percentile 1.8, 2.8 and 0.0 in three cohorts; the axis separates held-out epithelioid from sarcomatoid tumours with AUC 0.99).
- **That placement fails the random-set test** (joint p about 0.10–0.14, with a floor near 0.06). And 37% of 2,954 TCGA tumours of other types, and 49% of 219 capture or FFPE tumours, score as low. Low score means "lacks the epithelioid mesothelioma programme".
- The other Caris patient does not land at the bottom (12th–18th percentile), so the assay does not force this result.
- **Conditional reading.** If pathology establishes mesothelioma, the RNA leans weakly away from pure epithelioid: 3% of epithelioid, 32% of biphasic and 90% of sarcomatoid tumours sit this low in all three cohorts.
- Subtype is a morphology call, and every recorded morphology read is epithelioid (Tata, both blocks). The weak RNA lean conflicts with that and should not be carried into any trial question about histology. The earlier wording "poorly differentiated rather than sarcomatoid" rested on single-gene z-scores and is withdrawn.

## 5. The trial drugs

Grades describe how well the data show the target or biomarker is present in this tumour. They are not predictions of benefit.

| Class and trials | Biomarker in this tumour | Tumour evidence | Outside evidence |
|---|---|---|---|
| MTA-cooperative PRMT5 inhibitors: TNG462 (NCT05732831), BAY 3713372 (NCT06914128), BMS-986504/MRTX1719 (NCT05245500) | **Established** | MTAP deleted on the Caris exome; MTAP protein lost on two pathology reports (p16 also lost on the first); MTAP RNA 11-fold below the same-assay reference | Cell-line rationale solid; mesothelioma clinical data preliminary (below) |
| TNG456 ± abemaciclib (NCT06810544) | Present (CDKN2A loss); CDK4/6 axis unreadable on RNA | CDKN2A deleted; RB1 one copy lost; CCND1 copy-neutral; the RNA axis sits on the panel | Combination benefit reported in MTAP-deleted lines |
| TEAD inhibitors: VT3989 (NCT04665206; phase 3 NCT07824986), ISM6331 (NCT06566079) | **Not resolvable** | LATS1 frameshift with no intact copy (low depth); LATS2 missense of unknown significance on the only remaining copy; NF2 intact; RNA scores uninformative | No validated biomarker; clinical activity reported in unselected mesothelioma (below) |

### PRMT5 / MTAP
- **Zygosity.** The Caris exome segment covering MTAP and CDKN2A (chr9:21.4–29.5 Mb, 465 probes) sits at the caller's floor (log2 −9.97, called zero copies). The Brigham array reports an 8.3 Mb 9p21 loss over CDKN2A/CDKN2B in single-copy notation (x1–2) and does not name MTAP; it neither confirms nor excludes a smaller homozygous deletion. Protein loss on two reports indicates no functional copy. A direct check of the raw exome reads (Dec 29) confirms homozygous deletion of the segment: ordinary genes inside it sit at about 20% of two-copy depth with balanced alleles, which is what normal-cell DNA alone gives at about 80% tumour; MTAP is at about 17%. CDKN2A itself has balanced alleles, ruling out single-copy loss, but its depth cannot be judged without a normal baseline. The Brigham Genexus panel, validated for CDKN2A copy number, reported no copy-number variant; that and the array notation are unexplained. Homozygous deletion of MTAP is well supported by one DNA assay, checked in its raw reads, plus protein. Trials differ on whether they accept a stain or require sequencing, so which document is submitted matters.
- **Cell lines.** Across 1,178 DepMap lines, MTAP-deleted lines depend more on PRMT5 (effect size −0.67, n=193 vs 985) and WDR77 (−0.92); unchanged in the newest release. In the MRTX1719 panel (111 lines), MTAP-deleted lines needed about 17-fold less drug. Published work reports regression in 4 of 5 MTAP-deleted mesothelioma patient-derived xenografts.
- **Clinic.** Reported response rates for the class across MTAP-deleted tumours are about 21–27%. One review reports 4 responses in 11 mesothelioma patients on BMS-986504; this figure was not verified against a primary source. No mesothelioma result was found for TNG462, and no clinical or preclinical data for BAY 3713372.
- **Caveats.** The deletion shifts potency, not maximum effect. One of two mesothelioma lines in the MRTX1719 panel barely responded despite the deletion. A glioblastoma study found MTAP-deleted tumours may not accumulate the metabolite the class depends on, because neighbouring normal cells clear it. In a randomised niraparib trial, 9p21 deletion was associated with less PARP-inhibitor benefit (subgroup finding).

### TEAD
- **DNA.** LATS1 loss is new today and is the only Hippo-pathway lesion with a clear allele state. NF2, the best-established sensitising lesion, is intact.
- **RNA.** The 482-gene TEAD score sits at the 93rd–99th percentile of mesothelioma cohorts but cannot be distinguished from an arbitrary gene set (joint p 0.08–0.14). Part of it comes from absent epithelial genes, overlapping the subtype result. One post hoc observation runs the other way: the positive target genes alone beat expression-matched random sets (p 0.006) though not size-matched ones.
- **Within-sample lead, not supported.** A score comparing TEAD targets with matched control genes inside the same sample has real power (it separates NF2-lost from wild-type mesothelioma, AUC 0.76, and falls with TEAD inhibitors in 18 of 18 cell-line comparisons). The patient reads high on it (about the 91st–92nd percentile of three cohorts). It failed two pre-stated checks: too many tumours of known type score positive on capture data (12–30% against a 10% limit), and an independent 18-gene TEAD list did not confirm it. Tumour against tumour, p is 0.11–0.14. In 79 pancreatic tumours sequenced both ways elsewhere, capture moved the TEAD percentile by 38 points on average. The classic targets CCN1 and CCN2 are not raised. The December 5 statement that a 22-gene score was "above all 87 TCGA tumours" does not survive.
- **Cell lines.** NF2 loss raises YAP1 and TEAD1 dependence (n=36; YAP1 effect −0.59, interval −1.02 to −0.22). LATS1/2 loss with NF2 intact shows no such effect (n=24; −0.15, interval −0.50 to +0.18). The intervals overlap, so this is a low-powered null, and the group is heterogeneous. In 58 patient-derived mesothelioma lines, LATS2-mutant, NF2-intact lines show no raised pathway output (n=3). The published case for LATS1 loss with intact NF2 rests largely on one cell line. No line of 1,178 carries the patient's full combination. One 2024 study found mesothelioma lines sensitive to a TEAD inhibitor irrespective of pathway alterations, which suggests lineage may matter more than genotype.
- **Clinic.** VT3989 is reported at a 26% response rate in 47 mesothelioma patients at optimised doses (abstract only). Among six reported responders, two were NF2-mutant and three were not, so NF2 status did not separate responders. No response data exist by LATS status or for non-epithelioid disease.
- **Reading.** The laboratory predictor best supported across compounds is baseline pathway activity, which this assay cannot measure. Protein-level assessment (nuclear YAP/TAZ staining) would address it directly.

### Trial records as written (ClinicalTrials.gov, read Dec 28; observations only)
- **VT3989 phase 1/2:** recruiting, but the mesothelioma combination cohorts specify no prior systemic therapy, and one requires pleural disease. **Phase 3:** not yet recruiting; epithelioid pleural mesothelioma after platinum and immunotherapy.
- **ISM6331:** recruiting; mesothelioma must have had platinum and a checkpoint inhibitor; no subtype rule; no Boston site.
- **TNG462:** recruiting at Dana-Farber, with a dedicated MTAP-deleted mesothelioma arm and other solid-tumour arms.
- **TNG456:** recruiting; lists lung cancer, glioblastoma and unnamed "specific solid tumor types"; mesothelioma is not named.
- **BAY 3713372:** "selected" MTAP-deleted tumours; its Dana-Farber site was not yet recruiting.
- **BMS-986504:** recruiting; requires mandatory biopsies.
- No drug in either class has shown activity in mesothelioma brain metastases.
- Points that may matter: the diagnosis label on the referral; how "active" brain metastasis is defined for a resected, irradiated lesion; the lung process under evaluation (a verified bronchoscopy report reads tuberculosis complex detected at trace level, a positive fungal marker is reported but unverified, and an antifungal was dispensed; the treating team's interpretation is not on record); kidney function and urine protein (TEAD inhibitors are associated with proteinuria; no record gives a numeric kidney limit); biopsy and measurable-disease requirements.

Detail: `clinical-evidence-2026-12-28.md`, `preclinical-response-2026-12-28.md`, `drug-pathways-2026-12-28.md`.

## 6. The current regimen

**These data cannot assess whether the current drugs are working or will work.** Response is judged clinically and on imaging. The last recorded prescription (Nov 30) is pembrolizumab alone; whether pemetrexed and carboplatin continue is not on record.

| Drug | What these data can say |
|---|---|
| Pembrolizumab | Cannot assess. Clinical PD-L1 is 3% (above the 1% cut-off mesothelioma trials have used), mutation burden 3/Mb, microsatellite stable. The RNA immune signature is low but fails the random-set test. Published trials report larger immunotherapy benefit in non-epithelioid mesothelioma |
| Pemetrexed | Cannot assess. Signals point both ways: one gene ratio and a cell-line association with BAP1 mutation (21 drugs, uncorrected) lean unfavourable; published work links MTAP loss to antifolate sensitivity. A large study found such expression markers not predictive |
| Platinum | Cannot assess; the two RNA tables disagree |

## 7. Drug repurposing and other leads

Only mechanism-anchored leads, all hypothesis grade:
- **CDK4/6 inhibition** on CDKN2A loss: a phase 2 of abemaciclib in p16-deficient mesothelioma reported 54% disease control at 12 weeks; MTAP-deleted lines were modestly more sensitive to palbociclib.
- **BAP1-directed strategies** (EZH2, PARP, HDAC inhibitors) have been tried in mesothelioma; results are summarised in the clinical evidence note.
- **No reliable broad pathway signal.** In a 50-pathway scan one set (hedgehog) survived all checks; the chance rate for that was not tested, and neural admixture is a likely cause. Connectivity-style drug matching was not attempted, for the same reason.

## 8. What would resolve the open questions

**On existing tissue (highest value per effort)**
- BAP1 immunostain (not found in any report read); claudin-4 with BerEP4 or MOC31; HEG1; SSTR2; urothelial markers (uroplakin II, p63) if not already done. MTAP and p16 are already done (lost).
- Nuclear YAP/TAZ staining, the direct readout the RNA could not give.
- A methylation array for tumour classification.
- An RNA library that is not capture-based, or the offered spatial (CosMx) run, to escape the assay bias. Computational normalisation did not work; this or the YAP/TAZ stain is probably the fastest route.
- Alternatively, same-assay references: about 20 Caris mesotheliomas as a minimum and about 60 as a target would make a same-assay percentile meaningful. Only Caris holds such data.

**Records**
- Caris's full classifier output and RNA library method; current kidney function and urine albumin/creatinine; the treating team's reading of the lung work-up.

**Questions for the treating team**
1. Did the Brigham review include mesothelial markers, BAP1, MTAP or claudin-4, and would adding them change the signed diagnosis?
2. Which diagnosis will appear on trial referrals, and does that affect which arms are open?
3. The October PET showed no pleural or pericardial lesion, and Tata pathology asked for peritoneal and paratesticular review. Has that been done, and has the urinary tract been evaluated given the first diagnosis?
4. Which trials is he realistically eligible for given the diagnosis label, prior therapy and how MTAP loss is documented, and how does the team weigh them?
5. For VT3989, which cohort is under consideration, and does it accept prior chemotherapy with immunotherapy?
6. Who assigns histological subtype for trials that require epithelioid disease, and on which specimen?
7. How is "active" brain metastasis defined for a resected and irradiated lesion in each trial?
8. Do the reported kidney history and current urine protein affect candidacy for TEAD inhibitors?
9. Is nuclear YAP/TAZ staining or a non-capture RNA assay feasible on the remaining block?
10. Is BAP1 immunostaining available on any block?
11. How does the lung work-up (tuberculosis trace result, fungal marker) affect immunotherapy and trial timing?
12. An ALK p.T1151M variant of uncertain significance appears on both panels (Brigham 45%, Caris 35% allele fraction). Brigham describes it as not predictive for ALK therapy. Does the team attach any meaning to it? (Dec 29: in the Caris raw reads, inherited variable positions on chromosome 2 cluster near 35% and 65%, so this fraction fits an inherited variant as well as an acquired one; the array summary lists chromosome 2 as copy-neutral LOH, which the reads do not show. Unreconciled.)

## 9. Statements withdrawn or revised today

| Earlier statement | Status |
|---|---|
| TEAD score at the 94th–98th percentile as support for TEAD inhibition | Uninformative on this assay |
| 22-gene score "above all 87 TCGA tumours" | Does not survive robust handling |
| "Poorly differentiated rather than sarcomatoid" | Withdrawn; subtype is not callable from this RNA |
| "Below essentially every epithelioid tumour" as a subtype finding | Revised to "lacks the epithelioid programme" |
| Raw high CCND1, YAP1, NF2, BAP1, ALK, GATA3 values | Panel artefacts |
| Brain admixture as the main cause of the outlier distance | Not supported; cerebellar RNA is small, glial content untested |
| OncoScan report "pending" | Located and read |
| LATS1 truncation "of unknown zygosity" | No intact copy, on low depth |
| Lung findings "indeterminate"; appointment "tentative Dec 16" | Under evaluation (tuberculosis trace result verified; fungal reading unverified); appointment Dec 30 |
| "Homozygous deletion confirmed by two DNA assays" | One DNA assay plus protein loss on two reports |
| p16 and MTAP loss attributed to the November biopsy | p16 and MTAP loss are on the September report; November shows MTAP loss only |

## 10. Limits

- One specimen, one site, before treatment; tumour-only sequencing (a separate germline panel covers 84 genes).
- Reference cohorts are primary tumours on other assays; no cohort of mesothelioma brain metastases exists publicly.
- Clinical figures come largely from abstracts, a review and company releases; several were not verified against full papers.
- Cell-line dependency is not patient response.
- Much of this was produced by AI agents in one day and has had one internal review pass (which found the errors now listed in section 9), not expert review.

## Source notes

`capture-panel-bias`, `copy-number-loh`, `outlier-decomposition`, `capture-robust-map`, `cup-meningioma-controls`, `loh-lineage`, `drug-pathways`, `assay-normalisation`, `preclinical-response`, `clinical-evidence` (all dated 2026-12-28, in this folder), with scripts in `analysis/` and tables and figures in `results/`.
