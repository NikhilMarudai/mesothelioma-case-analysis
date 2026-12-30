# Molecular classification of a brain metastasis of contested lineage

*Research report, December 29, 2026. Tumour-only exome and RNA sequencing of one specimen, re-analysed from raw reads against public reference cohorts.*

*Research support for the family and for clinicians and researchers reviewing the case. Not a diagnosis, a treatment recommendation, a prediction of response or a statement about trial eligibility. Produced with AI agents; not yet reviewed by an expert.*

> **Update, December 30, 2026.** Two things changed after this report was written. (1) CDKN2A: reads that fall outside the capture probes, which do not depend on probe behaviour, are at the same low level at CDKN2A as across the rest of the deleted segment (0.99 and 1.07 reads per kb against a flank median of 4.12). Together with low CDKN2A RNA and Caris's own segment call, this supports deletion of both copies; the two Brigham results remain unexplained. See [addenda 3 and 4](copy-number-loh-2026-12-28.md). Statements below that the reads at CDKN2A are unresolved predate this. (2) A shorter brief on tumour type, with narrated explanations, is at [`report/brief/tumour-type-brief.pdf`](../report/brief/tumour-type-brief.pdf).

## Summary

**Question 1. What type of tumour is it?**
- The molecular data point to mesothelioma more than to any other named lineage. The signed pathology has not called it mesothelioma.
- DNA: BAP1 frameshift with no intact copy apparent; deletion of both copies at 9p21 covering MTAP, seen directly in the raw reads; no TP53 mutation; 3 mutations per megabase.
- RNA: on genes least affected by the assay, all 15 nearest neighbours among 3,041 TCGA tumours of 33 types are mesotheliomas. The result holds under most corrections tried and changes under two.
- Caris's own classifier (GPSai): mesothelial origin, probability 99%.
- Stains: WT1 and D2-40 negative; calretinin and GATA3 positive in one record and scattered in another; MTAP and p16 lost. No BAP1 or claudin-4 stain is on record. These two stains would test the molecular reading against the pathology reading.

**Question 2. If mesothelioma, which subtype?**
- Recorded morphology is epithelioid. On an RNA axis that separates epithelioid from sarcomatoid mesothelioma, the tumour sits below nearly all epithelioid tumours (percentile 0–3 in three cohorts), where 3% of epithelioid, 32% of biphasic and 90% of sarcomatoid tumours sit. An arbitrary gene set scores this extreme in this sample 10–14% of the time.

**Question 3. Which alterations and pathways bear on treatment research?**
- MTAP deletion (target of MTA-cooperative PRMT5 inhibitors): present in DNA and protein.
- Hippo pathway (target of TEAD inhibitors): LATS1 frameshift with no intact copy apparent; no NF2 alteration; TEAD target-gene score at the 93rd–99th percentile of mesotheliomas, random-set p 0.08–0.14.
- BAP1 loss, CDKN2A region loss, low mutation burden, microsatellite stable.

**The specimen.** A cerebellar metastasis resected in July 2026, before treatment, sequenced by Caris: tumour exome (about 170× on ordinary exons, about 1,100× on 720 deep-sequenced genes) and whole-transcriptome RNA. The raw reads (33.6 GB) are held and were re-analysed. [Data inventory](case-report-2026-12-28.md#1-what-data-exists)

**How to read this report.** The text is short. Each claim links to the figure, result table, analysis script and longer note behind it; links open in a side panel. Each measurement is given with its controls. The RNA assay differs from the public references; section 7 measures that difference.

## 1. What type of tumour is it?

### 1.1 DNA

| Finding | Measurement | Evidence |
|---|---|---|
| BAP1 p.R57fs | Allele fraction 0.54 on a background of 3p loss; absent in blood on the germline panel | [note](copy-number-loh-2026-12-28.md#allele-state) |
| 9p21 deletion, MTAP | Genes inside the Caris segment at 22% of flanking depth with evenly split alleles (27 of 28 positions); MTAP at 16% of the typical deep-sequenced gene | [figure](../results/cdkn2a-check/chr9p_region_tracks.png) · [note](copy-number-loh-2026-12-28.md#addendum-2) · [code](../analysis/plot_chr9p_igv.py) · [depth table](../results/cdkn2a-check/panel9.cov) |
| MTAP and p16 protein | MTAP lost on two reports, p16 on one | [note](case-report-2026-12-28.md#prmt5) |
| TP53 | No mutation; 17p has lost one copy | [note](copy-number-loh-2026-12-28.md#what-the-microarray) |
| LATS1 frameshift | No intact copy apparent (depth 87); no NF2 alteration found | [note](copy-number-loh-2026-12-28.md#allele-state) |
| Loss of heterozygosity | About 82% of the genome; 18 of 10,674 TCGA tumours are at or above it | [figure](../results/loh-lineage/fig1_loh_fraction_by_type.png) · [note](loh-lineage-2026-12-28.md) · [code](../analysis/loh_lineage.py) |
| Mutation burden, MSI | 3 per megabase; microsatellite stable | Caris report |

![Chromosome 9p in the tumour exome, drawn as genome-browser tracks. Top track: read depth of each captured exon as a share of the depth where both copies are kept (grey bars; black line, running median of 21 exons). Second track: at each position where the two parental copies differ, the share of reads carrying the more common version (blue) and the other (orange). Third track: median depth of each deep-sequenced panel gene against the typical such gene on 9q (log scale; grey band, range of 19 such genes). Shaded: the segment Caris calls deleted. Inside it ordinary exons sit at 22% of the flank and 27 of 28 positions split evenly, the pattern left when only normal-cell DNA remains. Numbered flags mark the read windows of the next figure.](../results/cdkn2a-check/chr9p_region_tracks.png)

![The reads themselves at three exons, same scale: left of the deletion (266 reads, split 140/126), right of it (198 reads, split 165/33) and inside it (86 reads, split 54/32). Each grey bar is one read; colour marks which parental version it carries.](../results/cdkn2a-check/chr9p_read_windows.png)

Interactive versions: the chromosome 9p read view (https://claude.ai/artifact/Wct8VdA4sXAXypJ1vcdnwN) and a whole-genome view of depth and allele fractions (https://claude.ai/artifact/DipBMArDAKaeo7eBDd9wX3).

**How often the combination occurs.** In TCGA, BAP1 loss of both copies with CDKN2A homozygous deletion occurs in 14 tumours: 5 of 86 mesotheliomas and 9 of about 9,900 others, 3 of them clear-cell kidney. [table](../results/loh-lineage/focal_events_by_type.tsv) · [note](loh-lineage-2026-12-28.md#4-focal-events)

### 1.2 RNA: position among known tumours

![Where this tumour falls among 33 cancer types. Each point is one of 3,041 TCGA tumours (36 to 100 per type); mesothelioma (n = 87) is red, nine other types relevant to this case have their own colour and shape, and the rest are grey and named on the map. The map (UMAP on within-tumour gene ranks, 10,749 assay-robust genes) was fitted to the TCGA tumours only; this tumour (star) was placed afterwards with the map's own projection step. Rings mark its 15 nearest TCGA tumours measured across all 10,749 genes, not on the map; all 15 are mesotheliomas. Panel B enlarges the boxed area. A two-dimensional map is an illustration: across three random seeds, 14, 15 and 14 of the 15 points closest to the star on the map are mesotheliomas. The evidence is the neighbour count across all genes. TCGA contains no meningiomas; that comparison is in Figure 5.](../results/report-figures/fig_map_pancancer.png)

[full legend and limits](../results/report-figures/captions.md) · [code](../analysis/report_figures.py) · [inputs](../results/report-figures/manifest.json)

**Method.** Each tumour is a vector of gene ranks. The patient is compared with every reference tumour and the 15 nearest are counted by type. Genes most affected by the Caris assay are removed first. [note](capture-robust-map-2026-12-28.md#a-filtering) · [code](../analysis/capture_robust_map.py)

**Result.** 15 of 15 nearest neighbours are mesotheliomas. With no assay filter (all 17,710 genes) the count is 11 of 15. With 493 meningiomas and 29 unknown-primary carcinomas added as possible answers, still 15 of 15; the nearest meningioma ranks 423rd. [table](../results/cup-meningioma-controls/patient_neighbours.tsv) · [note](cup-meningioma-controls-2026-12-28.md#1-neighbours) · [code](../analysis/cup_meningioma_controls.py)

![Cancer types of the 15 most similar TCGA tumours, for this tumour and for two public tumours of known origin (pancreatic, rectal) run on the same assay. Panel A: assay-robust genes. Panel B: all 17,710 genes with no assay filter. On assay-robust genes this tumour has 15 mesothelioma neighbours of 15 and neither control has any; the rectal control has only rectal and colon neighbours, the pancreatic control 6 pancreatic and 5 bile duct. With no filter, this tumour has 11 of 15 and the pancreatic control has 1 pancreatic neighbour of 15.](../results/report-figures/fig_neighbours.png)

![The patient's neighbours with meningiomas and unknown-primary carcinomas available, and how often the method recovers tumours of known type.](../results/cup-meningioma-controls/neighbours_and_recovery.png)

**Controls on the method.**

| Control | Result | Evidence |
|---|---|---|
| Brain metastases of known origin | 108 of 121 labelled correctly | [note](capture-robust-map-2026-12-28.md#c-samples) · [table](../results/capture-robust-map/calibration_summary.tsv) |
| Other tumours mixed with cerebellum | 1 of 435 gains mesothelioma neighbours | [figure](../results/outlier-decomposition/brain_mixture_control.png) · [note](outlier-decomposition-2026-12-28.md) |
| Two known tumours on the same Caris assay (pancreatic, rectal) | Land among digestive-tract tumours; no mesothelioma neighbours | [table](../results/assay-normalisation/same_assay_neighbour_control.tsv) · [note](assay-normalisation-2026-12-28.md#2-known-caris) |
| Twelve tumours on Caris's older assay | No mesothelioma neighbours; one prostate brain metastasis lands on breast | [note](assay-normalisation-2026-12-28.md#1c-sensitivity) |
| Non-mesothelioma capture or FFPE tumours | 20 of 1,087 labelled mesothelioma; 3 reach 15 of 15 | [figure](../results/capture-robust-map/calibration.png) · [table](../results/capture-robust-map/calibration_by_type.tsv) |
| 100 capture-sequenced mesotheliomas (NCI) | 92 map to mesothelioma; the patient's distance from TCGA is at the 86–89th percentile of theirs | [table](../results/assay-normalisation/nci_true_positive_rate.tsv) · [note](assay-normalisation-2026-12-28.md#1e-a-mesothelioma) |

**Applying imperfect corrections and remapping.** No correction for the assay met its pre-written validation rule. Each was applied anyway.

| Correction | Mesothelioma among 15 neighbours (two RNA tables) |
|---|---|
| None | 15, 15 |
| No assay filter at all (all genes) | 11 |
| Generic capture correction | 15, 15 |
| Expression level, GC, length | 15, 15 |
| Bias measured from the two same-assay controls | 13, 13 |
| Level, GC and length applied to the reference too | 10, 12 |
| Bias from the pancreatic control alone | 7, 4 (rest pancreatic) |
| Caris bias at double strength | 4, 1 (rest pancreatic) |

![Neighbours of the patient and of the control tumours under each correction.](../results/assay-normalisation/fig7_sensitivity_remap.png)

The same corrections moved 0 of 929 other capture or FFPE cancers and 1 of 2,954 TCGA tumours onto mesothelioma. Under the pancreatic-alone correction, 42% of unrelated tumours move onto pancreatic cancer, and 85–95% of known mesotheliomas keep their mesothelioma majority. [full table](../results/assay-normalisation/sensitivity_neighbours.tsv) · [control rates](../results/assay-normalisation/sensitivity_control_rates.tsv) · [rules written first](../results/assay-normalisation/protocol.txt) · [note](assay-normalisation-2026-12-28.md#1c-sensitivity) · [code](../analysis/assay_normalisation.py)

**Other observations on the map.**
- The patient is farther from its neighbours than nearly all reference tumours. [figure](../results/outlier-decomposition/distance_decomposition.png) · [note](outlier-decomposition-2026-12-28.md)
- On one gene subset (genes with negligible brain expression) the neighbours are uveal melanomas. The mesothelioma centroid is 4–5% nearer than the sarcoma centroid. [note](outlier-decomposition-2026-12-28.md) · [table](../results/outlier-decomposition/patient_neighbours_by_scenario.tsv)

### 1.3 RNA: specific contrasts

**Keratin high, claudin-4 near zero.** Present in 97 of 168 epithelioid, 36 of 71 biphasic and 9 of 31 sarcomatoid mesotheliomas; 0 of 29 unknown-primary carcinomas; 9 of 2,071 TCGA carcinomas (6 thymic); 1 of 100 bladder cancers. The patient meets it on the re-quantified table (CLDN4 0.43 TPM) and is just outside on the vendor table (1.23). [table](../results/cup-meningioma-controls/keratin_high_CLDN4_absent.tsv) · [note](cup-meningioma-controls-2026-12-28.md#high-keratin)

![Keratin level against CLDN4 across mesotheliomas, carcinomas and unknown-primary cases, with the patient marked.](../results/cup-meningioma-controls/keratin_cldn4.png)

**Mesothelioma versus lung cancer.** No lung tumour reaches the patient's score: 0 of 774 TCGA lung, 0 of 52 lung brain metastases, 0 of 64 capture or FFPE lung, 0 of 15 sarcomatoid lung; 0 of 2,000 random gene sets reproduce the separation. On a stricter contrast built across laboratories, 16 of 1,011 lung tumours score at least as high and 178 of 188 mesotheliomas score higher. The score reflects lung genes being absent more than mesothelioma genes being present. [tables](../results/cup-meningioma-controls/nsclc_groups.tsv) · [random sets](../results/cup-meningioma-controls/nsclc_random_set_null.tsv) · [note](cup-meningioma-controls-2026-12-28.md#4-non-small)

![The patient against lung cancers of several kinds on the mesothelioma-versus-lung contrast.](../results/cup-meningioma-controls/nsclc_candidate.png)

**Mesothelioma versus meningioma.** 13 of 13 BAP1-altered meningiomas are recognised as meningioma; the patient scores on the mesothelioma side. FOXC1, FOXC2 and FOXD1 are higher than in nearly all 275 mesotheliomas and below typical meningioma levels. [figure](../results/cup-meningioma-controls/meso_vs_meningioma.png) · [note](cup-meningioma-controls-2026-12-28.md#2-mesothelioma-versus-meningioma) · [table](../results/cup-meningioma-controls/meningeal_gene_check.tsv)

### 1.4 Caris's classifier

GPSai compares the tumour's DNA and RNA with Caris's own database of 90 cancer categories. Result: mesothelial origin, probability 99%, on a specimen submitted as carcinoma of unknown primary. Caris also reports mesothelin RNA at the 99th percentile of its unknown-primary cohort. It works inside Caris's own data, so the public-reference mismatch does not enter. It has access to the same BAP1 and 9p21 findings and the same RNA as the analyses above. Not known to us: its training numbers for mesothelioma and for BAP1-lost carcinoma, the assay version it was trained on, and its other ranked candidates. [note](case-report-2026-12-28.md#3-is-it)

### 1.5 Pathology on record

| Read | Specimen | Conclusion as written |
|---|---|---|
| Early outside pathology, quoted in Tata's reports | Brain | "Metastatic urothelial cancer; poorly differentiated adenocarcinoma" |
| Tata, Sep 18 | Brain and first node block | "Epithelial tumor, metastatic"; epithelioid morphology; p16 and MTAP lost |
| Caris | Brain | Unknown primary, relabelled mesothelioma at the ordering physician's request; "histology is consistent with mesothelioma" |
| Tata, Oct (germline report header) | — | "Metastatic Mesothelioma" |
| Tata, Nov 18 | Subcarinal node, after two cycles | "Suggestive of an atypical mesothelial proliferation"; MTAP lost; diagnostic biopsy advised |
| Brigham, Nov 20 | Brain | "Metastatic poorly differentiated carcinoma" |
| Brigham array laboratory, Dec 3 | Brain | "Consistent with a poorly differentiated carcinoma but none of the individual clonal aberrations are diagnostically specific" |

**Stains on record.**
- Negative: WT1, D2-40, TTF1, PAX8, NKX3.1, SOX10, p40, CDX2, SATB2, desmin, CD34, uroplakin (reportedly the less sensitive type), OLIG2, GFAP.
- Positive: CK7, MNF116; CK20 focal. Calretinin and GATA3: listed positive in the Caris report's stain list (partly performed at another laboratory, extent not given); scattered cells at Tata in September; focal calretinin at Tata in November.
- Lost: MTAP (two reports), p16 (one).
- Not found in any report read: BAP1, claudin-4, BerEP4, MOC31, uroplakin II, p63.

**Clinical picture.** No pleural, peritoneal or other primary on imaging; brain and thoracic nodes; no known asbestos exposure. [timeline and sources](case-report-2026-12-28.md#3-is-it)

### 1.6 The alternatives

| Alternative | Observations for | Observations against | How it was tested |
|---|---|---|---|
| BAP1-lost poorly differentiated carcinoma, primary unknown | Brigham and Tata September reads; WT1 and D2-40 negative | 0 of 29 unknown-primary carcinomas show the marker pattern or map near the patient | 29 cases, one source, BAP1 status unknown. No labelled BAP1-lost carcinoma cohort was available |
| Urothelial carcinoma | Early outside diagnosis; CK7, GATA3 positive, CK20 focal; 9p21 deletion common | No bladder neighbours; marker pattern in 1 of 100; uroplakin, p40 negative | Neighbour map only. Urine cytology and CT reports exist, not read here |
| Pancreatobiliary or cholangiocarcinoma | A BAP1-mutant carcinoma; neighbours turn pancreatic under the pancreatic-control correction | CDX2 negative; no liver or pancreatic lesion on PET; no such neighbours uncorrected | Neighbour map only; it missed 2 of 2 cholangiocarcinoma brain metastases |
| Lung, sarcomatoid or pleomorphic | Poor differentiation; thoracic nodes | 0 of 15 bulk and 0 of 9 spatial profiles reach the patient's score | Dedicated contrast; sarcomatoid change moves lung tumours toward mesothelioma on it (7 of 7) |
| Lung, adenocarcinoma or squamous | Thoracic nodes | 0 of 774; TTF1, p40 negative | Dedicated contrast |
| Thymic carcinoma | 6 of the 9 carcinomas with the marker pattern are thymic; prevascular nodes | p40 negative; no thymic neighbours | Not tested directly |
| Sarcoma | Sarcoma centroid nearly as close | Keratin positive; desmin, CD34 negative | Neighbour map only |
| Clear-cell kidney | Shares BAP1 plus 9p21 (3 of 391 in TCGA) | PAX8 negative; CK7 positive; kidneys normal on imaging | Neighbour map only |
| Meningioma, incl. BAP1-altered | Site; FOX genes raised | Thoracic nodes with the same MTAP loss; 13 of 13 BAP1 meningiomas recognised | Dedicated contrast; none on this assay |
| Uveal or other melanoma | Neighbours on one gene subset | SOX10 negative; keratin positive | Neighbour map only |

[alternatives note](cup-meningioma-controls-2026-12-28.md) · [unknown-primary cases](../results/cup-meningioma-controls/cup_cases.tsv) · [class recovery](../results/cup-meningioma-controls/class_recovery.tsv)

## 2. If mesothelioma, which subtype?

![Position on the epithelioid–sarcomatoid axis. Each point is one mesothelioma from TCGA, MESOMICS or GSE327166, grouped by recorded histology; black bars are medians; the star and dashed line mark this tumour. The score is the mean rank of 100 genes higher in epithelioid tumours minus the mean rank of 100 genes lower in them. Tumours scoring below this one (TCGA, MESOMICS, GSE327166): epithelioid 1 of 57, 2 of 71, 0 of 40; biphasic 9 of 23, 7 of 25, 6 of 23; sarcomatoid 2 of 2, 12 of 13, 14 of 16. Random gene sets of the same size place this tumour as low with p 0.10–0.14; the smallest p the test could return here is 0.06–0.08. 37% of 2,954 TCGA tumours of other types score as low, including every sarcoma.](../results/report-figures/fig_subtype.png)

[full legend and limits](../results/report-figures/captions.md) · [code](../analysis/report_figures.py) · [inputs](../results/report-figures/manifest.json)

- **Morphology.** Both Tata reads describe epithelioid morphology. Subtype is formally a morphology call.
- **RNA axis.** The tumour is at percentile 1.8, 2.8 and 0.0 among epithelioid mesotheliomas in three cohorts. The axis separates held-out epithelioid from sarcomatoid tumours with AUC 0.99.
- **Who else sits this low.** Among mesotheliomas: 3% of epithelioid, 32% of biphasic and 90% of sarcomatoid tumours, in all three cohorts. Among 2,954 TCGA tumours of other types: 37%. A low score reads as "the epithelioid mesothelioma programme is not expressed"; it does not by itself show a sarcomatoid programme.
- **Random-gene-set test.** An arbitrary gene set of the same size and expression level scores this extreme in this sample with p 0.10–0.14.
- **Assay check.** The other tumour run on this Caris assay does not fall to the bottom of the axis (12th–18th percentile).
- **Under every correction tried:** percentile 10–27.
- **Related observations.** Keratin is high and claudin-4 near zero (section 1.3), a pattern in 97 of 168 epithelioid, 36 of 71 biphasic and 9 of 31 sarcomatoid mesotheliomas. The sarcoma centroid is nearly as close as the mesothelioma centroid on the map.

[figure: random sets](../results/capture-robust-map/subtype_null.png) · [figure: axis](../results/capture-robust-map/subtype.png) · [table](../results/capture-robust-map/subtype_percentiles.tsv) · [ranges under corrections](../results/assay-normalisation/sensitivity_exploratory_ranges.tsv) · [note](capture-robust-map-2026-12-28.md#d-mesothelioma-subtype) · [code](../analysis/capture_robust_map.py)

## 3. Alterations and pathways that bear on treatment research

Each row states what was measured in this tumour and what outside data report. None is a prediction of benefit.

| Alteration or pathway | In this tumour | Drug class under study | Outside data |
|---|---|---|---|
| MTAP deletion | Both copies deleted on the exome, checked in raw reads; protein lost on two reports; RNA 11-fold below a same-assay reference | MTA-cooperative PRMT5 inhibitors | MTAP-deleted cell lines depend more on PRMT5 (effect −0.67; 193 against 985 lines). Reported class response rates in MTAP-deleted tumours about 21–27% |
| Hippo pathway: LATS1 frameshift | No intact copy apparent (depth 87); LATS2 missense of unknown significance; no NF2 alteration | TEAD inhibitors | NF2-lost lines depend more on YAP1/TEAD1 (−0.59, n=36); LATS1/2-lost, NF2-intact lines −0.15 (n=24, interval −0.50 to +0.18). VT3989: 26% response in 47 mesothelioma patients, abstract only; NF2 status did not separate responders |
| TEAD target-gene output (RNA) | 93rd–99th percentile of mesotheliomas; random-set p 0.08–0.14; activated genes alone p 0.006; details below | TEAD inhibitors | Baseline pathway activity is the laboratory predictor best supported across compounds |
| CDKN2A region loss | p16 protein lost; Caris calls zero copies; raw reads at CDKN2A itself unresolved (section 5) | CDK4/6 inhibitors, alone or with PRMT5 inhibitors | Abemaciclib in p16-negative mesothelioma: disease control at 12 weeks in 14 of 26 |
| BAP1 frameshift | No intact copy apparent; absent in blood | EZH2 and PARP inhibitors | Tazemetostat: 2 responses in 74; rucaparib: disease control 58% at 12 weeks (n=26). In one randomised PARP trial, 9p21 deletion was associated with less benefit (subgroup) |
| Immune markers | 3 mutations per megabase; microsatellite stable; PD-L1 3%; T-cell inflammation score at percentile 2–3 of mesotheliomas, random-set p 0.09–0.17, percentile 2–44 across corrections | Checkpoint inhibitors | — |
| ALK p.T1151M | Allele fraction 35–45%; fits an inherited or an acquired variant (section 5) | — | Not on the germline panel |
| Hedgehog signalling (RNA) | The one of 50 Hallmark sets that passed every pre-set check; 36 genes, small margin; the set also reads as neural tissue | — | Treated as a lead to look at |

[trial drugs](case-report-2026-12-28.md#5-the-trial-drugs) · [clinical evidence and sources](clinical-evidence-2026-12-28.md) · [pathway note](drug-pathways-2026-12-28.md) · [evidence table](../results/drug-pathways/evidence_table.tsv) · [cell-line note](preclinical-response-2026-12-28.md) · [code](../analysis/drug_pathways.py) · [code](../analysis/preclinical_response.py)

Trial response figures were taken from abstracts and reviews and have not all been checked against primary papers.

Each RNA score below is given with the test that asks whether an arbitrary gene set of the same size and expression level would score as extreme in this sample.

**TEAD / Hippo pathway output.**
- A 482-gene TEAD score sits at the 93rd–99th percentile of three mesothelioma cohorts. Random-set p: 0.08–0.14.
- The TEAD-activated genes alone: p 0.006 against expression-matched random sets (chosen after seeing the data).
- A within-sample score, TEAD targets against matched control genes in the same sample: 91st–92nd percentile. That score separates NF2-lost from NF2-intact mesothelioma (AUC 0.76) and falls with TEAD inhibitors in 18 of 18 cell-line comparisons. On capture data 12–30% of tumours of known type score positive on it.
- Across every correction tried: 80th–100th percentile. Against 100 capture-sequenced mesotheliomas: 96th–97th, p 0.06–0.11.
- CCN1 and CCN2 are not raised.

[figure: random sets](../results/drug-pathways/fig5_random_set_nulls.png) · [figure: activated and repressed halves](../results/drug-pathways/fig1_tead_halves.png) · [figure: within-sample score](../results/assay-normalisation/fig5_patient_within_sample.png) · [table](../results/drug-pathways/null_test_patient.tsv) · [ranges under corrections](../results/assay-normalisation/sensitivity_exploratory_ranges.tsv) · [note](drug-pathways-2026-12-28.md#1-tead) · [code](../analysis/drug_pathways.py)

![The patient's TEAD and other signature scores against the distribution from random gene sets.](../results/drug-pathways/fig5_random_set_nulls.png)

**Cell-line context for the two drug targets.** MTAP-deleted lines depend more on PRMT5 (effect −0.67, 193 against 985 lines). NF2-lost lines depend more on YAP1 and TEAD1 (−0.59, n=36); LATS1/2-lost, NF2-intact lines show −0.15 (n=24). [figure](../results/preclinical-response/fig1_prmt5_axis_by_mtap.png) · [figure](../results/preclinical-response/fig2_hippo_dependency_by_genotype.png) · [note](preclinical-response-2026-12-28.md) · [code](../analysis/preclinical_response.py)

## 4. What would add the most information

**No tissue**
1. From Caris: the full classifier output (all ranked candidates, training numbers, assay version, RNA-only result).
2. From Caris: where this tumour sits among Caris's own mesotheliomas (a cohort of 386 has been reported) for mesothelial markers, claudin-4 and TEAD target genes.
3. From Caris: the per-gene conversion for its current assay, as published for the older one.
4. From Brigham: a re-read with the molecular findings in hand, and the CDKN2A and chromosome 2 calls.
5. Records already in the family's files: urine cytology, September CT, scrotal ultrasound; whether cystoscopy was done.

**One section each**
6. BAP1 immunostain.
7. Claudin-4 with BerEP4 or MOC31. Clear positivity would point to carcinoma; negativity fits mesothelioma and also occurs in poorly differentiated and sarcomatoid carcinoma.
8. Uroplakin II and p63.
9. Nuclear YAP/TAZ, for the TEAD question.

**More tissue**
10. Methylation array.
11. A non-capture RNA library, or the offered spatial run.

**Analyses still open on the existing data**
12. Test the own-sample curve unchanged on fresh open tumours from this assay, then score the patient with it.
13. A dedicated contrast for urothelial and for pancreatobiliary carcinoma, as was done for lung.
14. Allele-specific copy number for the whole genome from the raw reads, to settle chromosome 2 and CDKN2A.

## 5. Open discrepancies

- **CDKN2A copy number.** Caris calls zero copies across the 9p21 segment; the raw reads confirm it for MTAP and neighbouring genes. At CDKN2A itself alleles are balanced (not single-copy loss) and depth cannot separate zero from two copies without a normal sample. The Brigham array writes single-copy notation; the Brigham hotspot panel reports no copy-number variant. p16 protein is lost. [note](copy-number-loh-2026-12-28.md#addendum)
- **Chromosome 2 and ALK p.T1151M.** Brigham panel 44.7%; Caris raw variant file about 35%. Our summary of the Brigham array lists chromosome 2 as copy-neutral loss of heterozygosity. In the Caris raw reads, inherited variable positions on chromosome 2 cluster near 35% and 65%, so both parental copies are present in unequal amounts, and 35% is where an inherited variant would fall. The fraction fits an inherited or an acquired variant. ALK is not on the germline panel.
- **Calretinin and GATA3 extent** differs between records; which laboratory performed the stains in the Caris list is not stated.

## 6. Methods in brief

- **Reads.** Caris tumour exome and RNA, re-aligned and re-quantified from raw reads; vendor tables used alongside. Tumour only; no matched normal.
- **Reference cohorts.** TCGA (3,041 tumours, 33 types, for the map); three mesothelioma cohorts; 100 capture-sequenced mesotheliomas (NCI); meningioma and unknown-primary cohorts; 12 capture or fixed-tissue datasets (929 tumours); DepMap cell lines.
- **Map.** Rank-based 15-nearest-neighbour comparison on genes least affected by the assay. [note](capture-robust-map-2026-12-28.md#a-filtering) · [code](../analysis/capture_robust_map.py)
- **Random-gene-set test.** For each score, the share of random gene sets of matched size and expression that score as extreme in the same sample. [note](drug-pathways-2026-12-28.md#0-can-a-signature)
- **Corrections.** Rules for accepting a correction were written before results were seen; none passed, and each was applied anyway as a sensitivity analysis. [rules](../results/assay-normalisation/protocol.txt)
- **Copy number.** Exome read depth per captured exon with allele fractions at heterozygous positions. [note](copy-number-loh-2026-12-28.md) · [code](../analysis/plot_chr9p_igv.py)

## 7. The assay, measured

Caris's current assay captures RNA with probes from fixed tissue. TCGA used frozen tissue and polyA selection.

| What the assay does | Size | Evidence |
|---|---|---|
| Boosts about 720 panel genes | Median 7-fold; panel genes are 35–39% of signal against 5% in TCGA | [figure](../results/platform-footprint/fig2_gene_classes.png) · [note](capture-panel-bias-2026-12-28.md) |
| Shifts genes by length, GC content and expression level | Together 48% of the gene-by-gene shift, in held-out genes | [figure](../results/platform-footprint/fig3_explained.png) · [table](../results/platform-footprint/q1_explained_terms.tsv) |
| Gene-specific remainder | About 40%; measurable only with same-assay samples | [note](platform-footprint-2026-12-29.md#the-model) |
| Capture against fixation | Capture alone moves 25% of genes more than two-fold; fixation alone 2% | [note](platform-footprint-2026-12-29.md#1-what-the-platforms) |
| Effect on random gene sets | 37–48% look extreme in this sample and in the two controls; about 18% for an ordinary tumour from another laboratory | [table](../results/platform-footprint/q5_caris_controls.tsv) |

**How much could be undone on the two known same-assay tumours** (share of random gene sets that look extreme; 18% is an ordinary outside-laboratory tumour):

| Correction | Pancreatic | Rectal |
|---|---|---|
| None | 48% | 40% |
| Public paired tumours | 45% | 35% |
| Plus older Caris samples | 42% | 33% |
| Plus the other same-assay control | 34% | 30% |
| Caris's published conversion (Richards 2025) | 42% | 34% |
| Each sample's own length/GC/level curve | 25% | 20% |

![Corrections tested on tumours of known type.](../results/platform-footprint/fig6_corrections.png)

The own-sample curve is the furthest any method got; it was designed after seeing early results and has not been tested on fresh samples. For the patient the same measure goes from 37% to 22%. [gate table](../results/platform-footprint/q8_gate.tsv) · [rules written first](../results/platform-footprint/protocol.txt) · [note and literature](platform-footprint-2026-12-29.md) · [code](../analysis/platform_footprint.py)

## 8. Provenance and limits

- **Data.** Caris raw exome and RNA reads and vendor tables; Caris October release (segments, all-genes VCF); Brigham pathology, panel and array reports; Tata pathology and germline reports; family timeline. Reference data: TCGA, three mesothelioma cohorts, the NCI capture mesothelioma cohort, meningioma and unknown-primary cohorts, 12 capture or FFPE datasets, DepMap. Sources and file hashes: [normalisation manifest](../results/assay-normalisation/manifest.json) · [footprint manifest](../results/platform-footprint/manifest.json) · [controls manifest](../results/cup-meningioma-controls/manifest.json)
- **Notes.** [full case report](case-report-2026-12-28.md) · [assay normalisation and stress tests](assay-normalisation-2026-12-28.md) · [platform footprint](platform-footprint-2026-12-29.md) · [panel bias](capture-panel-bias-2026-12-28.md) · [robust map and subtype](capture-robust-map-2026-12-28.md) · [alternatives and lung](cup-meningioma-controls-2026-12-28.md) · [outlier distance](outlier-decomposition-2026-12-28.md) · [copy number and 9p21](copy-number-loh-2026-12-28.md) · [LOH and lineage](loh-lineage-2026-12-28.md) · [drug-target pathways](drug-pathways-2026-12-28.md) · [cell-line evidence](preclinical-response-2026-12-28.md) · [clinical evidence](clinical-evidence-2026-12-28.md)
- **Code.** [assay_normalisation.py](../analysis/assay_normalisation.py) · [platform_footprint.py](../analysis/platform_footprint.py) · [capture_robust_map.py](../analysis/capture_robust_map.py) · [cup_meningioma_controls.py](../analysis/cup_meningioma_controls.py) · [outlier_decomposition.py](../analysis/outlier_decomposition.py) · [loh_lineage.py](../analysis/loh_lineage.py) · [drug_pathways.py](../analysis/drug_pathways.py) · [preclinical_response.py](../analysis/preclinical_response.py) · [plot_chr9p_igv.py](../analysis/plot_chr9p_igv.py) · [chr9p_reads_extract.py](../analysis/chr9p_reads_extract.py) · [report_figures.py](../analysis/report_figures.py)
- **Limits.** One specimen, one site, before treatment; tumour-only sequencing. Two same-assay control tumours, both digestive. No Caris-assayed mesothelioma is openly available. The Tata September report and several family records were read once or not at all. Produced by AI agents over two days with internal review and one independent pass; no expert review.
- **Statements in earlier notes that no longer stand.** A 70/20/10 odds estimate; "three same-assay controls" (two); "homozygous deletion confirmed by two DNA assays" (one, checked in raw reads, plus protein); "calretinin positive at Caris" (stain list partly from another laboratory); a 22-gene TEAD score "above all 87 TCGA tumours"; raw levels of panel genes compared with public cohorts.
