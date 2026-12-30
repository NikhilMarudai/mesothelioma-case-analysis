# Does the mesothelioma resemblance survive when meningioma and unknown-primary carcinoma are possible answers?

Research checkpoint, December 28, 2026; lung cancer section added December 29. Follow-up to [the capture-robust map](capture-robust-map-2026-12-28.md). Local analysis of the Salmon and vendor TPM tables against public references. No patient data left the machine.

**Yes. With 493 meningiomas (13 BAP1-altered) and 29 carcinomas of unknown primary (CUP) added, the patient's 15 nearest tumours are still 15 mesothelioma (MESO) on all genes and on 2,000 selected genes, and 13 of 15 in 50 principal components. The nearest meningioma is 423rd, the nearest BAP1-altered meningioma 1,570th and the nearest CUP 2,005th of 3,563.**

**The gap was real, and it is now mostly closed. Without meningioma in the reference, all 13 BAP1-altered meningiomas get a false MESO label, 7 of them at least as strongly as 14 of 15. With meningiomas from other laboratories available, all 13 are recognised as meningioma, even after simulated assay noise.**

**Non-small-cell lung cancer (NSCLC) is a poor match in its ordinary form and a weaker, still unproven alternative in its sarcomatoid form.** On the mesothelioma-versus-NSCLC contrast 0 of 1,011 TCGA lung tumours and 0 of 52 lung brain metastases reach the patient. None of 14 patients with annotated sarcomatoid lung cancer does either, but those tumours come closest, and the comparison crosses platforms. See [section 4](#4-non-small-cell-lung-cancer-as-a-candidate).

**Four things limit this.**
- **The meningioma contrast says "not meningioma"; it does not say "mesothelioma".** Ordinary carcinomas score as high as the patient on it.
- **Three transcription factors typical of meninges (FOXC1, FOXC2, FOXD1) are higher in the patient than in nearly all mesotheliomas.** This is unexplained and counts against the mesothelioma reading.
- **Against lung cancer, the patient is better described as "lung genes absent" than as "mesothelioma genes fully present".** The first is at full mesothelioma level, the second about halfway.
- **The CUP cohort is small, mostly squamous or adenocarcinoma, and separates by laboratory.** It does not contain a clear example of the real alternative, a BAP1-lost, poorly differentiated carcinoma.

This is resemblance, not diagnosis.

## Graded summary

| Alternative | What the RNA says | Grade | Main reason | Main caveat |
|---|---|---|---|---|
| Meningioma, ordinary | Against | **Strong** | 0 of 15 neighbours in every setting. In the main contrast 0 of 493 score as high as the patient. SSTR2 is near zero, below 492 of 493 | FOXC1, FOXC2 and FOXD1 are raised. No meningioma has been run on this assay |
| Meningioma, BAP1-altered | Against | **Moderate** | 13 of 13 recognised with their own cohort removed. None scores near the patient. All 13 have more SSTR2 | One cohort, n=13. 2 of 13 share the keratin-high, CLDN4-absent pattern. All 13 have more FOXC2 than the patient |
| Carcinoma of the common types | Against | **Strong** | 0 of 2,071 TCGA carcinomas, 0 of 29 CUP and 0 of 42 FFPE breast cancers reach the patient's MESO-versus-carcinoma score | Genes were chosen on TCGA, so the 2,071 are not independent. The CUP and breast cohorts are |
| Poorly differentiated carcinoma / CUP | Against | **Moderate to weak** | 0 of 29 CUP get a MESO label or show the keratin/CLDN4 pattern | Upper 95% limit for 0 of 29 is 10%. BAP1 status was not checked, and few cases lack a line of differentiation |
| NSCLC, ordinary (LUAD, LUSC) | Against | **Strong** | 0 of 15 neighbours; nearest LUAD ranks 45th, nearest LUSC 81st. 0 of 774 ordinary TCGA tumours, 0 of 52 brain metastases and 0 of 64 FFPE/capture profiles reach the patient's score | On a stricter contrast built from several laboratories the patient sits in the low tail of mesothelioma |
| NSCLC, poorly differentiated (TTF1/napsin-low, marker-null, mesenchymal-like) | Against | **Moderate** | 0 of 213 TCGA tumours reach the score; 0 of 213 show the keratin/CLDN4 pattern | Defined by RNA, not by a pathologist. 2 of 213 get a MESO label. On the stricter contrast some reach the patient |
| NSCLC, sarcomatoid / pleomorphic | Against | **Weak to moderate** | 0 of 15 bulk profiles (14 patients) and 0 of 9 GeoMx patients reach the combined score; none has the keratin/CLDN4 pattern | The nearest lung alternative. Small numbers, other platforms, none BAP1-typed |
| NSCLC, large-cell | Against | **Weak** | 0 of 24 overlap mesothelioma on the same microarray | Cannot be compared with the patient directly |
| CUP as a neighbour class | No information | **Uninformative** | CUPs find each other mainly because they share a laboratory | See batch checks |

Grades are judgements, not computed.

## 1. Neighbours with the new classes available

Genes: 10,701 that are assay-robust, outside the vendor's 720-gene panel and measured in every cohort. The patient is left out of every fit.

| Reference | n | All genes | 2,000 genes | 50 PCs |
|---|---:|---|---|---|
| TCGA only | 3,041 | 15 MESO | 15 MESO | 14 MESO, 1 KICH |
| **+ meningioma + CUP** | 3,563 | **15 MESO** | **15 MESO** | **13 MESO, 1 KICH, 1 ESCA** |
| + two external MESO cohorts | 3,751 | 15 MESO | 15 MESO | 13 MESO, 1 KICH, 1 ESCA |
| Meningioma thinned to 87, 20 draws | 3,157 | 15 MESO each time | 15 MESO each time | 14 MESO each time |
| No assay filter (17,710 genes) | 3,563 | 11 MESO, 2 ESCA, 1 UCEC, 1 COAD | 15 MESO | 11 MESO, 4 others |
| MESO removed | 3,476 | 5 LUAD, 4 ESCA, 6 others | 7 SARC, 2 HNSC, 6 others | 5 SARC, 2 LUAD, 8 others |

- The vendor table gives 15, 15 and 14 MESO in the main setting.
- **With MESO removed there is no coherent second choice,** and still no meningioma or CUP among the 15. Lung, esophageal and sarcoma profiles share the places.
- The nearest average profile is MESO, then sarcoma (SARC), 4.7% farther. BAP1-altered meningioma is 34th of 39 classes with Salmon and 29th with the vendor table.
- The patient is still unusual: farther out than 99.5% of the enlarged reference.

### Can the method recover known answers?

Counts are samples whose most common neighbour label is correct, on all genes.

| Test | n | Own disease | False MESO |
|---|---:|---:|---:|
| TCGA MESO, leave-one-out | 87 | 85 | |
| External MESO: epithelioid / biphasic / sarcomatoid | 111 / 48 / 29 | 107 / 45 / 25 | |
| Meningioma, leave-one-out (GSE183653 / GSE252291) | 185 / 279 | 182 / 278 | 0 / 0 |
| BAP1 meningioma, leave-one-out | 13 | 13 | 0 |
| CUP, leave-one-out | 29 | 28 | 0 |
| GSE252291, with only GSE183653 as meningioma | 279 | 276 | 0 |
| GSE183653, with only GSE252291 as meningioma | 185 | 175 | 3 |
| **BAP1 meningioma, own cohort removed** | 13 | **13** | 0 |
| BAP1 meningioma, only GSE252291 available | 13 | 12 | 1 |
| **BAP1 meningioma, no meningioma available** | 13 | 0 | **13** |
| CUP, own cohort removed | 29 | not possible | 0 |

- **Sarcomatoid mesothelioma is the weak spot.** In 50 PCs only 14 of 29 external cases are labelled MESO; 13 go to sarcoma.
- **With their class removed, CUPs land on** meningioma (8), lung adenocarcinoma (8), head and neck (5), esophagus (3), stomach (2) and prostate, lymphoma and thymus (1 each) on all genes. The 8 meningioma labels are false and disappear in the other two spaces.

![Neighbours and recovery](../results/cup-meningioma-controls/neighbours_and_recovery.png)

### How much is batch?

- **Cohort identity is perfectly readable.** Every meningioma and every mesothelioma finds its own laboratory (493 of 493 and 275 of 275). Leave-one-out recovery is therefore inflated, and the rows with the cohort removed are the fair ones.
- Meningioma averages from different laboratories are 11.2–14.2 apart; mesothelioma and meningioma averages are 13.1–16.0 apart. The laboratory effect is nearly as large as the disease effect.
- **CUP recovery is largely batch.** The 28 of 29 cover squamous, adeno and other tumours that share little biology. FFPE CUPs have on average 13.8 CUP neighbours, frozen ones 8.6.
- No samples appear shared between meningioma cohorts (highest cross-cohort correlation 0.92).
- **Simulated distortion does not turn meningioma into MESO.** With background signal, random noise and 10% cerebellum added, and own cohort removed, all 13 BAP1 meningiomas stay meningioma. Across all 493, no distorted meningioma reaches the patient's MESO count, including settings that push them farther out than the patient.

## 2. Mesothelioma versus meningioma

Genes had to separate every training pair of cohorts (AUC at least 0.90). Each of nine rounds left out one MESO and one meningioma cohort. The score is the mean rank of 50 MESO-high genes minus 50 meningioma-high genes, scaled so training medians sit at +1 and −1.

| Group, scored only by models that never saw its cohort | n | Median | Range | On MESO side |
|---|---:|---:|---|---:|
| **Patient, Salmon / vendor (mean of nine)** | 1 | **+0.77 / +0.77** | +0.61 to +0.99 / +0.58 to +1.12 | yes |
| Sarcomatoid MESO: TCGA / MESOMICS / GSE327166 | 2 / 13 / 16 | +0.98 / +0.30 / −0.01 | −0.18 to +0.98 | 2 / 12 / 8 |
| Biphasic MESO: same order | 23 / 25 / 23 | +0.97 / +0.31 / 0.00 | −0.17 to +1.17 | 23 / 24 / 13 |
| **BAP1-altered meningioma** | 13 | **−0.63** | −0.82 to −0.39 | **0** |
| NF2 / H3K27me3-loss meningioma | 9 / 7 | −0.82 / −0.73 | −0.98 to −0.46 | 0 / 0 |
| Grade 3 meningioma | 25 | −0.15 | −0.34 to +0.40 | 4 |

- **Ranking works; the zero line does not travel.** Held-out AUC is 0.986–1.00, but a new laboratory shifts the scale enough that 45 of 79 mesotheliomas fall on the wrong side in one round. Judge the patient against groups, not against zero.
- **The patient is above every held-out meningioma in all nine rounds, with both tables.** The highest single meningioma averages +0.40.
- **The hard cases hold up.** Choosing genes from biphasic and sarcomatoid tumours only gives the patient +0.81 and BAP1 meningiomas −0.50 (0 of 13 on the MESO side). In one of nine rounds 2 of 185 meningiomas reach the patient.
- Keeping only genes that are stable between laboratories gives +0.68 and −0.61. Other gene numbers agree; with 25, 100 or 200 genes of this stable set, 1–3 meningiomas reach the patient in some rounds.
- **BAP1 loss moves meningioma only slightly toward MESO,** by 0.20 against NF2 tumours from the same laboratory.
- **Undercuts the reading:** the patient scores above every MESOMICS and GSE327166 mesothelioma, which is not how a typical mesothelioma from a new laboratory behaves. TCGA carcinomas have a median of about +0.70 and CUP +0.46. A high score means "unlike meningioma".

![Contrast](../results/cup-meningioma-controls/meso_vs_meningioma.png)

### Marker context, descriptive only

TPM per million off-panel genes, medians. All genes shown are off-panel.

| Gene | Patient, Salmon / vendor | MESO, 3 cohorts | Meningioma, 2 large cohorts | BAP1 meningioma | CUP |
|---|---:|---:|---:|---:|---:|
| SSTR2 | 0.2 / 0.3 | 0.3–1.2 | 78–160 | 10 | 6 |
| SLC47A1 | 4.3 / 5.0 | 2.2–3.7 | 157–701 | 85 | 7 |
| **FOXC2** | **55 / 28** | 0.2–0.9 | 208–678 | 496 | 5 |
| **FOXC1** | **108 / 58** | 10–29 | 352–1,115 | 850 | 23 |
| **FOXD1** | **38 / 25** | 2.3–3.3 | 56–277 | 286 | 0.9 |
| MSLN | 318 / 517 | 210–543 | 1.6–1.9 | 6 | 9 |
| CALB2 | 56 / 85 | 213–663 | 0.1–1.0 | 0.3 | 3 |
| BNC1 | 61 / 47 | 47–132 | 0.2–0.8 | 0.3 | 5 |
| KRT5 | 500 / 774 | 216–377 | 0–0.1 | 1.3 | 9 |
| UPK3B | 12 / 10 | 240–880 | 2.7–4.8 | 12 | 6 |
| ITLN1 | 2.4 / 6.3 | 565–1,895 | 0–0.1 | 0.7 | 2.5 |

- **For MESO, against meningioma:** MSLN, CALB2, BNC1 and KRT5 are present; SSTR2 and SLC47A1 are at mesothelioma levels.
- **Against MESO:** FOXC2 is higher than in 273 of 275 mesotheliomas, FOXC1 than in 273 and FOXD1 than in 270 (Salmon). All three are below typical meningioma levels. They are rarely this high in CUP (0, 1 and 0 of 29) or in FFPE breast capture samples (1, 7 and 1 of 42). Leptomeningeal tissue in the specimen, tumour biology and assay artefact are all possible; none was tested. Normal cerebellum does not express them.
- UPK3B and ITLN1 are low for a mesothelioma. That fits a non-epithelioid tumour, or not being a mesothelioma.
- WT1, EPCAM, CDH1 and MN1 are on the vendor panel, so their raw values are inflated and are not used.

## 3. Mesothelioma versus carcinoma, and the CUP cases

A second contrast used TCGA only (87 MESO against 22 carcinoma types) and was tested on other cohorts. External MESO against CUP gives AUC 0.997 (188 against 29).

| Group | n | Median | At or above the patient |
|---|---:|---:|---:|
| **Patient, Salmon / vendor** | 1 | **+0.53 / +0.53** | |
| External MESO: epithelioid / biphasic / sarcomatoid | 111 / 48 / 29 | about +1.1 / +0.9 / +0.5 | 104 / 40 / 12 |
| CUP | 29 | −0.78 (highest −0.24) | 0 |
| FFPE breast cancers / brain metastases | 42 / 54 | −0.99 / −1.20 to −0.14 by origin | 0 / 0 |
| BAP1 meningioma | 13 | +0.05 | 0 |
| TCGA sarcoma | 100 | +0.15 | 0 |

The patient sits where sarcomatoid mesotheliomas sit, below most epithelioid ones. Only a few tumours other than mesothelioma come close.

![Two contrasts](../results/cup-meningioma-controls/two_contrasts.png)

### Do any CUP cases resemble the patient?

**None closely.** The five nearest are all farther than 2,000 other reference tumours:

| Case | Biopsy site | Recorded diagnosis | Rank by distance | Lands on, CUP class removed |
|---|---|---|---:|---|
| CUPP-B38V | Lung | Squamous cell carcinoma | 2,005 | LUAD / ESCA |
| CUPP-B38L | Brain | Adenocarcinoma | 2,230 | meningioma (false) |
| CUPP-B4JE | Lymph node | Carcinoma, NOS | 2,556 | HNSC |
| CUPP-B52H | Head/neck | Squamous cell carcinoma | 2,783 | ESCA |
| CUPP-B38K | Brain | Adenocarcinoma | 2,817 | LUAD |

- **The 29 cases:** 9 squamous, 8 adenocarcinoma, 3 other adenocarcinoma subtypes, 3 carcinoma NOS, 5 malignant neoplasm NOS, and 1 coded as desmoplastic small round cell tumour. Three were brain biopsies. 24 are FFPE and 5 frozen.
- **No CUP looks like a missed mesothelioma.** None gets a MESO label in any space, and none is on the MESO side of the carcinoma contrast.
- MSLN reaches the patient's level in 2 of 29, CALB2 in 1, BNC1 in 7 and KRT5 in 11.

### High keratin with near-absent CLDN4

The rule was fixed on references: mean of KRT7, KRT8, KRT18 and KRT19 at or above the lower quartile of TCGA carcinomas, and CLDN4 below 1 TPM. CLDN4 and these keratins are off-panel. **EPCAM is on-panel, so it is not part of the rule.**

| Group | With pattern |
|---|---:|
| MESO epithelioid / biphasic / sarcomatoid | 97 of 168 / 36 of 71 / 9 of 31 |
| **CUP** | **0 of 29** |
| **BAP1-altered meningioma** | **2 of 13** |
| Other meningioma | 1 of 480 |
| TCGA carcinomas, 22 types | 9 of 2,071 |
| of which thymic tumours | 6 of 100 |
| of which bladder, head and neck, liver | 1 of 100 each |
| of which the other 18 types | 0 |

- **The patient meets the rule with the Salmon table (CLDN4 0.43) and narrowly misses with the vendor table (1.23).** At a 2 TPM cut-off both pass, and the counts are CUP 0 of 29, BAP1 meningioma 2 of 13 and carcinomas 14 of 2,071.
- **The pattern argues against carcinoma, not against BAP1-altered meningioma.**
- **A near miss:** two CUPs have very high KRT5 (3,900–4,500 TPM) with low CLDN4 (1.4 and 2.7) and low EPCAM. They miss because their simple keratins are low. CLDN4 loss does occur in squamous-type CUP, and the patient also has high KRT5. Both land on head-and-neck or esophageal cancer.

![Keratin and CLDN4](../results/cup-meningioma-controls/keratin_cldn4.png)

## 4. Non-small-cell lung cancer as a candidate

Same genes and rules as above. Lung references: all 1,011 TCGA donors (200 in the map, 811 not), 52 lung brain metastases, 64 FFPE/capture adenocarcinoma or squamous profiles, 15 annotated sarcomatoid profiles, 9 pleomorphic tumours sampled by region (GeoMx) and the same-vendor lung case. Subgroup rules use TCGA values only and were written before any lung score was seen.

### Neighbours

| | All genes | 2,000 genes | 50 PCs |
|---|---|---|---|
| Patient, 33 TCGA types | 15 MESO | 15 MESO | 14 MESO, 1 KICH |
| Patient, only MESO, LUAD and LUSC offered | 15 MESO | 15 MESO | 15 MESO |
| Rank of nearest LUAD / LUSC (33 types) | 45 / 81 | 50 / 91 | 17 / 42 |
| Distance to class average, MESO / LUAD / LUSC | 16.1 / 17.6 / 17.1 | 8.5 / 10.5 / 10.2 | 4.7 / 7.8 / 7.3 |
| Lung among 15 nearest, MESO removed | 5 | 1 | 3 |

- The vendor table agrees (nearest LUAD 57 / 72 / 31).
- **With mesothelioma removed, lung does not win coherently.** Five LUAD is a thin plurality on all genes, and it disappears in the other two spaces, where sarcoma leads. The same test gives a median of 15 lung neighbours for TCGA LUAD, 13 for LUSC and 13 for lung brain metastases, but 1 for external mesotheliomas.
- Five of 15 is not unusual for a mesothelioma: 18 of 188 external ones have at least five. It also occurs in poorly matched lung tumours: 48 of 1,011 TCGA cases have five or fewer.

### Contrasts, tested in both directions

Genes and scale come from TCGA (MESO against the 200 map tumours). TCGA training tumours are scored by five-fold cross-fitting; everything else is unseen.

| Contrast | External MESO vs lung brain mets, AUC | vs FFPE/capture lung | vs sarcomatoid lung, bulk | Patient, Salmon / vendor | Highest of 1,011 TCGA lung |
|---|---:|---:|---:|---:|---:|
| MESO vs LUAD | 0.997 | 0.997 | 0.988 | +0.57 / +0.52 | +0.33 |
| MESO vs LUSC | 0.997 | 0.993 | 0.988 | +0.55 / +0.57 | +0.55 |
| MESO vs NSCLC | 0.997 | 0.995 | 0.987 | +0.55 / +0.52 | +0.41 |
| MESO vs NSCLC, hard types only | 0.998 | 0.996 | 0.989 | +0.47 / +0.44 | +0.28 |

| Group, MESO vs NSCLC score | n | Median | Highest | At or above the patient |
|---|---:|---:|---:|---:|
| **Patient, Salmon / vendor** | 1 | **+0.55 / +0.52** | | |
| External MESO, epithelioid | 111 | +1.03 | +1.29 | 105 |
| External MESO, biphasic | 48 | +0.89 | +1.29 | 42 |
| External MESO, sarcomatoid | 29 | +0.56 | +1.00 | 16 |
| LUAD, ordinary, TCGA | 390 | −1.03 | −0.59 | 0 |
| LUSC, ordinary, TCGA | 384 | −1.02 | −0.46 | 0 |
| Lung brain metastases, 3 cohorts | 52 | −0.89 | +0.11 | 0 |
| FFPE/capture lung, 3 cohorts | 64 | −0.71 | +0.37 | 0 |
| CUP with a lung-type call | 14 | −0.62 | −0.29 | 0 |
| Same-vendor lung case | 1 | −0.64 | −0.64 | 0 |

- **The score is not a random-set artefact.** Random gene sets of the same size and expression level put the patient beyond the 5th or 95th percentile of lung tumours 33–37% of the time. The real contrast puts the patient 9.1 robust SDs above unseen lung tumours; none of 2,000 random sets does (their 97.5% point is 3.9). For the LUAD-only and LUSC-only contrasts 0.2–0.4% and 0.4–0.6% do.
- **It is not where this vendor's samples generally fall.** The lung, rectal and pancreatic cases score −0.64, −0.81 and −0.49.
- **It is mostly, but not only, mesothelioma-directed.** The same recipe aimed at each of 27 other TCGA types gives the patient +0.54 / +0.32 toward esophageal cancer and +0.36 / +0.32 toward sarcoma, against +0.55 / +0.52 toward mesothelioma. External mesotheliomas also move toward those two (+0.39, +0.40), and the vendor's rectal and pancreatic cases score +0.67 toward esophagus, so neither is specific.
- On the LUSC-only contrast one TCGA tumour, TCGA-55-7816, ties with the patient. On the other three none reaches it.
- **The patient is a weak mesothelioma on this axis:** about the 5th percentile of TCGA MESO, and level with sarcomatoid cases.

**Undercuts the reading.** The split in the first bullet was added after the first run:

- **Split into its two halves, the contrast says "lung genes absent" more than "mesothelioma genes present".** The lung half is at full mesothelioma level (+1.06 / +0.91). The mesothelioma half is at the midpoint (−0.09 / +0.01). That is above 1,010 of 1,011 TCGA lung tumours and all 52 brain metastases, but 171 of 188 external mesotheliomas are at least as high. Sarcomatoid mesotheliomas are at the same level (median +0.10).
- **When genes must also separate mesothelioma from FFPE and capture lung cohorts, the patient falls to +0.16** (twelve held-out rounds, −0.07 to +0.37). Here 178 of 188 external mesotheliomas score at least as high. So do 16 of 1,011 TCGA lung tumours, 13 of them in the hard groups below, and 1 of 52 brain metastases.

### The hard subtypes

"Low" means the lower quartile of LUAD (NKX2-1, NAPSA) or LUSC (KRT5, TP63). "Mesenchymal-like" is the top tenth within each type for VIM, ZEB1, CDH2 and FN1 minus CDH1, EPCAM, ESRP1 and GRHL2. TCGA codes no lung case as sarcomatoid, pleomorphic, giant-cell or large-cell. In LUAD, "marker-null" is close to "NKX2-1 and NAPSA low", because KRT5 and TP63 are normally low there.

| Group | n | MESO label, all genes / 50 PCs | Median score | At or above the patient | Keratin-high, CLDN4 <1 |
|---|---:|---:|---:|---:|---:|
| LUAD, NKX2-1 and NAPSA low | 90 | 2 / 2 | −0.91 | 0 | 0 |
| LUSC, KRT5 and TP63 low | 80 | 0 / 0 | −0.83 | 0 | 0 |
| Marker-null: all four low | 140 | 2 / 2 | −0.86 | 0 | 0 |
| Mesenchymal-like | 102 | 2 / 2 | −0.73 | 0 | 0 |
| Marker-null and mesenchymal-like | 29 | 2 / 2 | −0.72 | 0 | 0 |
| BAP1 mutated | 12 | 0 / 0 | −0.97 | 0 | 0 |
| CDKN2A deep deletion | 211 | 0 / 0 | −1.03 | 0 | 0 |
| Annotated sarcomatoid, bulk (14 patients) | 15 | 1 / 2 | −0.37 | 0 | 0 |

- **Hard lung tumours do land on MESO slightly more often,** 2 of 237 with any hard flag against 0 of 774 ordinary ones. One is a strong match: TCGA-55-7816, filed as LUAD, has 14–15 MESO neighbours. Its CLDN4 is 56 TPM, unlike the patient.
- **BAP1 mutation or CDKN2A deletion does not make lung cancer look like mesothelioma.** The 12 BAP1-mutated tumours (5 truncating) all stay lung.
- **Becoming sarcomatoid moves lung cancer toward mesothelioma.** In all 7 GeoMx tumours with both parts, the sarcomatoid part scores higher, by a median of 1.2 units on a scale where the two diseases are 2 apart. Sarcomatoid parts reach +0.42; the patient scores +0.62 on the same 6,074 genes. No region reaches the patient on the combined score, though 1 of 36 does on the LUAD contrast.
- **On the mesothelioma half, sarcomatoid lung overlaps the patient:** 10 of 36 regions, from 4 of 9 patients. So do 7 of 18 normal-lung regions, so platform and stroma contribute.
- **What still separates them is keratin with CLDN4 lost.** Sarcomatoid regions lose keratin and keep some CLDN4: none of 36 has CLDN4 near the region's floor. The lowest bulk value is 3.6 TPM. The patient keeps high keratin with CLDN4 at 0.4–1.2.
- **The two cohorts nearest the patient's assay hold one sarcomatoid case,** apparently sampled before and after treatment (rank correlation 0.98, mutual best match). It scores +0.13 and +0.12. It lands on lymphoma and, with only 4 of 15 votes, on MESO.
- **Brain tissue or background signal does not close the gap.** With 30% or 50% cerebellum added, 0 of 619 unseen ordinary tumours, 1 of 174 hard ones and 0 of 13 sarcomatoid ones reach the patient (added after the first run). Admixture does raise lung scores, by about 0.5. One lung biopsy in the FFPE set that looks mostly like brain (ER-ABV2) is the highest of the 64, at +0.37.
- **Large-cell carcinoma:** on one microarray type, 0 of 24 overlap the mesothelioma range (AUC 1.00 against 55 mesotheliomas). The two diseases come from different laboratories. In another array cohort 4 of 5 sarcomatoid or pleomorphic cases rank in the top 6% of ordinary lung tumours, again toward mesothelioma.
- **Two MET500 tumours filed as lung score above the patient** (MO_1177 and TP_2073, 15 of 15 MESO). Their profile suggests misfiled mesothelioma; that cannot be checked here.

![NSCLC](../results/cup-meningioma-controls/nsclc_candidate.png)

### Lung-lineage markers, descriptive only

Single genes are unreliable on this assay. NKX2-1 and WT1 are on the vendor panel and inflated. TPM per million off-panel genes, medians.

| Gene | Patient, Salmon / vendor | LUAD | LUSC | MESO epithelioid | MESO sarcomatoid | Lung brain mets | Sarcomatoid lung | Vendor lung case | Vendor rectal | Vendor pancreatic |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NKX2-1 (on panel) | 6.0 / 5.8 | 99 | 2.7 | 0.0 | 0.0 | 113 | 0.0 | 19 | 3.6 | 12 |
| NAPSA | 1.0 / 1.9 | 1,322 | 47 | 0.9 | 1.6 | 186 | 9.0 | 112 | 3.6 | 3.0 |
| SFTPB | 0.8 / 2.3 | 3,310 | 313 | 0.1 | 0.1 | 226 | 0.0 | 1,894 | 3.4 | 21 |
| SFTPC | 4.2 / 4.0 | 450 | 39 | 0.1 | 0.1 | 0.4 | 27 | 8.0 | 9.3 | 35 |
| SFTPA1 | 5.5 / 5.8 | 679 | 98 | 0.0 | 0.0 | 5.7 | 28 | 594 | 2.8 | 10 |
| SFTPA2 | 4.7 / 7.3 | 903 | 147 | 0.1 | 0.2 | 11 | 20 | 172 | 2.1 | 12 |
| KRT5 | 500 / 774 | 1.8 | 3,511 | 429 | 1.2 | 14 | 18 | 88 | 10 | 32 |
| TP63 | 6.2 / 6.6 | 1.2 | 159 | 0.2 | 0.5 | 2.1 | 1.7 | 42 | 5.4 | 8.5 |
| KRT7 | 444 / 980 | 584 | 50 | 186 | 66 | 783 | 42 | 201 | 11 | 27 |
| CLDN4 | 0.4 / 1.2 | 353 | 175 | 0.7 | 0.3 | 9.7 | 58 | 39 | 68 | 14 |
| MSLN | 318 / 517 | 117 | 6.6 | 682 | 40 | 16 | 2.4 | 184 | 23 | 6.1 |
| CALB2 | 56 / 85 | 0.8 | 3.0 | 822 | 18 | 1.9 | 4.0 | 14 | 2.6 | 9.8 |
| UPK3B | 12 / 10 | 2.6 | 5.1 | 758 | 1.6 | 3.2 | 12 | 9.3 | 3.7 | 7.2 |
| WT1 (on panel) | 94 / 125 | 0.2 | 0.7 | 46 | 7.0 | 0.1 | 1.0 | 4.8 | 129 | 213 |

- **No lung-lineage signal.** NAPSA, SFTPB and the surfactants are at the level of the vendor's rectal and pancreatic cases. The vendor's lung case shows the assay can detect them.
- **NKX2-1 at 6 TPM is not evidence of lung origin:** the rectal and pancreatic cases read 3.6 and 12.5.
- **WT1 at 94–125 TPM is not evidence of mesothelioma:** the same two cases read 129 and 213.
- **This speaks to ordinary adenocarcinoma only.** Sarcomatoid lung cancer often lacks these markers too (NAPSA median 9).
- MSLN does not discriminate: 178 of 513 LUAD are above the patient. CALB2 is above 506 of 513 LUAD, but low for epithelioid mesothelioma. KRT5 and KRT7 fit mesothelioma, and also some lung cancers.

### Not testable here

- A BAP1-lost, CDKN2A-deleted sarcomatoid lung carcinoma. No open labelled example was found.
- Any sarcomatoid or large-cell lung cancer on this vendor's assay.
- Pathology-confirmed poor differentiation in TCGA lung. No grade is recorded.
- Whether the sarcomatoid gap is biology or platform. GSE110205 is amplicon sequencing, and its three normal lungs score like its tumours.

**Searched:** GEO (sarcomatoid, pleomorphic, carcinosarcoma, large-cell and SMARCA4 lung queries), GDC (no open lung RNA file with those histology codes) and the names and descriptions of cBioPortal's studies. Used: GSE110205, GSE253564, GSE248378, GSE289483, GSE37745, GSE51024, GSE41271. Not used: GSE289611 (single-cell, 4 pleomorphic tumours) and GSE30219 (3 large-cell).

## Methods and choices

- **BAP1 meningioma: GSE287322.** 29 FFPE tumours: 13 BAP1, 9 NF2, 7 H3K27me3 loss. Labels are GEO's `genotype` field. GEO gives no grade. Raw counts were divided by exon length; on the CUP data, where both forms exist, that conversion correlates with real TPM at 0.997.
- **CUP: GDC project CCG-CUPP.** All 29 STAR expression files are open, one per case, and match GDC's checksums. Biopsy sites come from the open clinical supplements, because the GDC site field says "Not Reported". Library type was not in the metadata I retrieved.
- **Conventions** follow the earlier maps: within-sample ranks, Euclidean distance, 15 neighbours, seed 41. Vote ties go to the nearer label.
- **Patient values** chose no genes, thresholds or scaling. They define which genes exist in the export.
- **Leave-one-out** keeps each sample in gene selection and PCA, so those rows are slightly optimistic. Cohort-removed rows refit everything.
- **Added after seeing first results:** the distortion test, the laboratory-stable gene set, within-round comparisons and the wider FOXC1/FOXC2/FOXD1 check. No threshold was changed.
- **Not used:** the single-cell brain-metastasis cohort GSE186344 (3.3 GB, needs pseudobulking).

## What this cannot establish

- **That the tumour is mesothelioma.** The evidence favours mesothelioma over the classes tested. Sarcoma was not tested by its own contrast, and it is the second-nearest average profile.
- **That it is not a sarcomatoid lung carcinoma.** See section 4.
- **That it is not a BAP1-lost carcinoma.** No labelled example was available.
- **How a meningioma would look on this vendor's assay.** Simulated noise is a substitute for a real one.
- **What is laboratory and what is disease.** Every disease here comes from different laboratories. Cross-cohort tests reduce the problem but cannot remove it.
- **What the FOXC1, FOXC2 and FOXD1 signal means.**

**Most useful next steps:** SSTR2 immunostaining on the existing block, read with the mesothelial and claudin-4 stains, would test the RNA directly. For lung, TTF1, napsin A and claudin-4 stains read with BAP1 and MTAP address the ordinary forms. Sarcomatoid lung cancer can be negative for the lung markers, so chest imaging and the DNA (smoking signature, KRAS, EGFR, MET exon 14) could carry more weight there. On the computational side, mesothelioma against sarcoma still needs its own contrast.

## Files and reproduction

`.venv/bin/python analysis/cup_meningioma_controls.py` from the project root, about 6 minutes. Downloads (291 MB, 82 files) are cached in `references/cup-meningioma/`, with URL, size, SHA-256 and date in [its manifest](../references/cup-meningioma/manifest.json). After the lung section was added, three full runs gave byte-identical tables; one legend label was shortened before the last. The tables and figures of sections 1–3 did not change.

- Part 1: [patient neighbours](../results/cup-meningioma-controls/patient_neighbours.tsv) · [nearest 30](../results/cup-meningioma-controls/patient_nearest_30.tsv) · [thinned meningioma](../results/cup-meningioma-controls/patient_neighbours_thinned_meningioma.tsv) · [class averages](../results/cup-meningioma-controls/patient_class_average_distances.tsv) · [recovery](../results/cup-meningioma-controls/class_recovery.tsv) · [batch checks](../results/cup-meningioma-controls/batch_checks.tsv) · [distortion test](../results/cup-meningioma-controls/distortion_stress_test.tsv) · [cohort overlap](../results/cup-meningioma-controls/meningioma_cohort_overlap_check.tsv)
- Part 2: [scores](../results/cup-meningioma-controls/meso_vs_meningioma_scores.tsv) · [held-out rounds](../results/cup-meningioma-controls/meso_vs_meningioma_heldout.tsv) · [genes](../results/cup-meningioma-controls/meso_vs_meningioma_genes.tsv) · [gene counts](../results/cup-meningioma-controls/meso_vs_meningioma_gene_counts.tsv) · [score displacement](../results/cup-meningioma-controls/meso_vs_meningioma_displacement.tsv) · [markers](../results/cup-meningioma-controls/marker_context.tsv) · [FOX/ZIC check](../results/cup-meningioma-controls/meningeal_gene_check.tsv)
- Part 3: [carcinoma contrast](../results/cup-meningioma-controls/meso_vs_carcinoma_scores.tsv) · [CUP cases](../results/cup-meningioma-controls/cup_cases.tsv) · [keratin/CLDN4](../results/cup-meningioma-controls/keratin_high_CLDN4_absent.tsv)
- Part 4: [patient neighbours](../results/cup-meningioma-controls/nsclc_patient_neighbours.tsv) · [groups](../results/cup-meningioma-controls/nsclc_groups.tsv) · [every sample](../results/cup-meningioma-controls/nsclc_samples.tsv) · [AUCs](../results/cup-meningioma-controls/nsclc_contrast_auc.tsv) · [held-out laboratories](../results/cup-meningioma-controls/nsclc_multilab_heldout.tsv) · [random-set null](../results/cup-meningioma-controls/nsclc_random_set_null.tsv) · [other-type null](../results/cup-meningioma-controls/nsclc_direction_null.tsv) · [displacement](../results/cup-meningioma-controls/nsclc_displacement.tsv) · [GeoMx by patient](../results/cup-meningioma-controls/nsclc_geomx_components.tsv) · [GeoMx regions](../results/cup-meningioma-controls/nsclc_geomx_regions.tsv) · [microarrays](../results/cup-meningioma-controls/nsclc_arrays.tsv) · [markers](../results/cup-meningioma-controls/nsclc_markers.tsv)
- [Gene coverage](../results/cup-meningioma-controls/cohort_gene_coverage.tsv) · [assay descriptors](../results/cup-meningioma-controls/cohort_assay_descriptors.tsv) · [summary](../results/cup-meningioma-controls/summary.json) · [manifest](../results/cup-meningioma-controls/manifest.json)
