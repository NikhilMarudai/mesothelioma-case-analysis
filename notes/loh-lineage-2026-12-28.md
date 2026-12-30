# Does the genome-wide LOH pattern point to a tumour type? — December 28, 2026

**It does not settle the lineage. LOH over 82% of the autosomes is extreme for every TCGA tumour type (18 of 10,674 tumours reach it), and the few tumours above 70% are spread over 15 types. Mesothelioma has such cases (3 of 87), but the patient does not match that known mesothelioma subgroup: different chromosomes keep both copies, BAP1 is mutated, and no SETDB1 or TP53 mutation was found. The one neighbour excess that LOH amount does not explain is lung squamous carcinoma (15 of the 50 nearest tumours), and that is a resemblance in copy-number shape, not evidence of origin. The method is weak in this range: it names the right type for 38% of TCGA tumours above 70% LOH, and when it says "mesothelioma" there it is right 3 times in 20.**

Research notes, not a diagnosis or a treatment recommendation. "Near" means resemblance.

## 1. How unusual is the amount of LOH?

The patient's fraction, computed from the OncoScan table over 2.66 Gb of callable autosome, is **81.9%**: 49.5% copy-neutral LOH and 32.4% loss. The report does not mark any gain as LOH; if every gain were LOH, the figure would be 92.2%.

![LOH fraction by tumour type with the patient marked](../results/loh-lineage/fig1_loh_fraction_by_type.png)

| Type | n | Median LOH | Above 70% | At or above patient | Patient percentile, LOH | Patient percentile, copy-neutral LOH (2+0) |
|---|---:|---:|---:|---:|---:|---:|
| All TCGA | 10,674 | 12% | 56 (0.5%) | 18 | 99.8 | 99.3 |
| ACC | 90 | 47% | 13 (14.4%) | 0 | 100 | 70.0 |
| SARC | 252 | 19% | 12 (4.8%) | 7 | 97.2 | 98.0 |
| MESO | 87 | 16% | 3 (3.4%) | 3 | 96.6 | 94.3 |
| ESCA | 181 | 30% | 3 (1.7%) | 0 | 100 | 98.9 |
| GBM | 511 | 10% | 6 (1.2%) | 5 | 99.0 | 99.0 |
| LUAD | 503 | 22% | 3 (0.6%) | 0 | 100 | 99.4 |
| BRCA | 1,061 | 16% | 6 (0.6%) | 0 | 100 | 99.3 |
| LUSC | 492 | 34% | 0 | 0 | 100 | 99.2 |
| KICH | 65 | 39% | 0 | 0 | 100 | 87.7 |

Others above 70%: STAD 2/463, KIRC 2/520, and one each in THYM (/124), PAAD (/178), KIRP (/282), BLCA (/391), COAD (/423) and HNSC (/509). CHOL (0/36) and UCS (0/55) have none. All 33 types are in [loh_burden_by_type.tsv](../results/loh-lineage/loh_burden_by_type.tsv).

A typical mesothelioma looks nothing like this. The patient would sit in a rare tail of mesothelioma, as it would in sarcoma or glioblastoma.

### Near-haploid pattern

Above 70% LOH, tumours were split by copy state: LOH regions at one copy ("undoubled"), LOH regions duplicated with the kept regions at 2+2 ("doubled"), or mixed.

| Type | Above 70% | Undoubled | Doubled | Mixed |
|---|---:|---:|---:|---:|
| ACC | 13/90 | 0 | 13 | 0 |
| SARC | 12/252 | 0 | 7 | 5 |
| GBM | 6/511 | 0 | 5 | 1 |
| BRCA | 6/1,061 | 1 | 1 | 4 |
| MESO | 3/87 | 0 | 2 | 1 |
| ESCA | 3/181 | 0 | 1 | 2 |
| LUAD | 3/503 | 1 | 2 | 0 |

- **Measured against expectation:** adrenocortical carcinoma, sarcoma and mesothelioma are confirmed. Chromophobe kidney is not at this cut (0/65; maximum 60%). Glioblastoma has more cases than the brief anticipated.
- **Do not lean on doubled versus undoubled.** Of 33 tumours ASCAT calls doubled, ABSOLUTE calls 18 undoubled. A uniform doubling is nearly invisible to an array. The LOH fraction itself agrees well (Spearman 0.94, n = 10,227).
- **The patient is "mixed":** 40% of its LOH is at one copy and 60% at two, with 1q and 18 at the same level as the copy-neutral regions. That is not a clean halving followed by one doubling.

## 2. Which tumours have the most similar arm pattern?

![Patient beside the 15 nearest tumours](../results/loh-lineage/fig2_arm_pattern_nearest.png)

The nearest 15 of 9,966 tumours are **3 MESO, 3 LUSC, 3 SARC, 2 GBM, and 1 each of BRCA, THYM, KIRC and ESCA**. The single nearest is a mesothelioma (TCGA-MQ-A6BR).

"Expected from LOH burden" draws random tumours with the same LOH decile as each neighbour, so it asks whether the arm pattern adds anything beyond the amount of LOH.

| Nearest 50 | Observed | Expected by abundance | Expected from LOH burden | p versus burden |
|---|---:|---:|---:|---:|
| LUSC | 15 | 2.4 | 5.8 | 0.0002 |
| SARC | 11 | 1.2 | 7.3 | 0.08 |
| GBM | 5 | 2.5 | 4.0 | 0.36 |
| MESO | 3 | 0.4 | 2.3 | 0.42 |
| ACC | 1 | 0.4 | 6.1 | 1.00 |

p-values are one-sided and uncorrected across types and distances; 0.0002 is the smallest the 5,000 draws can give.

- **Mesothelioma:** the 3 neighbours are the 3 high-LOH mesotheliomas. Their presence is what the amount of LOH predicts (15 nearest: 3 observed, 1.2 expected, p = 0.12). Of the 53 other-type tumours above 70% LOH, 16 have at least 3 MESO among their own nearest 15.
- **Lung squamous:** only 1 of 56 tumours above 70% LOH has 15 or more LUSC among its nearest 50, so this is unusual. It comes from the copy-number channel (16/50 on copy number alone; 6/50 on LOH alone, p = 0.19). Against it: no LUSC exceeds 70% LOH, these 15 neighbours average 55%, and 14 of the 15 carry a TP53 mutation, which was not found in the patient.
- **Outlier:** the patient is farther from its 15th neighbour than 99.3% of TCGA tumours are from theirs, and than 87.5% of those above 70% LOH. Nothing in TCGA is a close match.

### How well does the method recover known types?

![Recovery of known types and the patient's neighbour mix](../results/loh-lineage/fig3_recovery_and_neighbours.png)

Leave-one-out, 15 neighbours, votes divided by class size:

| Tumours tested | n | True type wins | True type in top 3 | Shuffled labels |
|---|---:|---:|---:|---:|
| All | 9,966 | 41% | 64% | 1.5% |
| **LOH above 70%** | 56 | **38%** | 63% | 1.5% |
| MESO | 84 | 50% | 67% | |
| LUSC | 477 | 52% | 74% | |
| KICH / KIRC | 65 / 506 | 83% / 77% | 85% / 92% | |
| ACC | 89 | 57% | 72% | |
| THYM | 77 | 58% | 71% | |
| CHOL | 35 | 37% | 37% | |
| BLCA | 380 | 24% | 44% | |
| UCS | 55 | 22% | 24% | |
| SARC | 243 | 15% | 43% | |
| LUAD | 487 | 11% | 35% | |

There is real type information here, far above chance, but not enough to name one tumour. **The class-balanced vote does name MESO first for the patient (45% of the vote). That should not be quoted as support:** the same vote names MESO for 20 of the 56 tumours above 70% LOH, and only 3 are mesothelioma. The other 17 include all 6 glioblastomas and 3 sarcomas. MESO wins because it is a small class with three near-total-LOH members. Across all LOH levels, 42 of 251 MESO calls are correct.

## 3. Which chromosomes keep both copies?

![Chromosomes that keep heterozygosity in high-LOH tumours](../results/loh-lineage/fig4_retained_chromosomes.png)

The patient keeps 14, 18, 1q, 5p and part of 5q, 6p, most of 19, and 60% of 22.

| High-LOH group | n | Usually kept | Correlation with patient | p |
|---|---:|---|---:|---:|
| SARC | 12 | 19, 22, 7, 5 | 0.24 | 0.15 |
| BRCA | 6 | 21, 19, 20, 18 | 0.20 | 0.19 |
| MESO | 3 | **5 (3 of 3), 7 (2 of 3), nothing else** | 0.09 | 0.30 |
| GBM | 6 | 7, 18 | 0.09 | 0.32 |
| ESCA | 3 | 20, 6, 2 | -0.13 | 0.70 |
| ACC | 13 | 12, 5, 16, 20 | -0.17 | 0.77 |
| LUAD | 3 | 7, 8 | -0.21 | 0.83 |

No type's retained set matches. This is informative because the kept set usually does carry type: 30 of 46 reference tumours match their own type best (about 1 in 7 by chance), and only 3 of 46 have a best match as poor as the patient's. Chromosome 7, the most often kept across high-LOH tumours (56%), is almost entirely LOH in the patient; chromosome 14, rarely kept (11%), is kept.

**Against the known mesothelioma subgroup.** [Hmeljak et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6310008/) describe near-haploid mesothelioma in 5 of 154 tumours. The 3 TCGA cases there correspond to the count found here.

| Feature | Published near-haploid mesothelioma | Patient |
|---|---|---|
| Chromosomes 5 and 7 | Both strikingly retain heterozygosity | 7 lost to LOH; 5 about half kept |
| SETDB1 | Inactivated in 5 of 5 | No mutation found |
| TP53 | Mutated in 4 of 5 | No mutation found; one copy lost |
| BAP1 | No deletion or point mutation in 5 of 5 | Frameshift with the other copy lost |
| Sex | Mostly female (1:4) | Male |

So the patient's LOH is not explained by that subgroup. This argues against that subgroup, not against mesothelioma as a whole.

## 4. Focal events, as context only

| | CDKN2A homozygous deletion | 3p LOH (half the arm or more) | 22q LOH | BAP1 mutated / sequenced |
|---|---:|---:|---:|---:|
| Patient | Yes | Yes | Partial (40%); NF2 outside it | Yes |
| MESO, all | 36/87 (41%) | 19/87 (22%) | 68/87 (78%) | 18/86 (21%) |
| MESO, LOH above 70% | 1/3 | 3/3 | 3/3 | 0/3 |
| KIRC, all | 10/520 (2%) | 455/520 (88%) | 18/520 (3%) | 38/391 (10%) |
| CHOL, all | 4/36 (11%) | 28/36 (78%) | 4/36 (11%) | 7/36 (19%) |
| UVM, all | 0/77 | 40/77 (52%) | 0/77 | 13/77 (17%) |
| LUSC, all | 109/492 (22%) | 420/492 (85%) | 89/492 (18%) | 4/471 (1%) |
| SARC, all | 38/252 (15%) | 48/252 (19%) | 54/252 (21%) | 0/247 |
| All, LOH above 70% | 7/56 | 55/56 | 46/56 | **0/51** |

- BAP1 mutation, BAP1-locus LOH and CDKN2A homozygous deletion occur together in 14 TCGA tumours; 5 are mesothelioma and 3 are clear-cell kidney. This is the part of the genome that leans toward mesothelioma, and it comes from focal events, not from the LOH pattern.
- **No sequenced TCGA tumour above 70% LOH, of any type, has a BAP1 mutation.** The patient's combination is not represented in TCGA at all.
- 3p loss says little once LOH is this wide: 55 of 56 high-LOH tumours have it.

## Does it hold under other choices?

| Change | Result |
|---|---|
| ABSOLUTE calls instead of ASCAT (10,938 labelled samples) | Patient at percentile 99.8 overall and 96.3 in MESO (3/81). Nearest 15: 3 LUSC, 3 LUAD, 2 MESO, 2 GBM, 5 others. LUSC is 10 of 50 |
| LOH channel only | Nearest 15: 4 SARC, 4 GBM, 3 MESO |
| Copy-number channel only | Nearest 15: 7 LUSC, 1 MESO |
| Arms weighted by length | Nearest 15: 6 SARC, 3 GBM, 2 MESO, 0 LUSC; nearest 50: 10 LUSC |
| Copy number as sign against 2 | Nearest 15: 3 MESO, 3 LUSC, 3 SARC, 3 GBM |
| Every patient gain treated as LOH | Nearest 15: 5 SARC, 5 GBM, 3 MESO, 0 LUSC; nearest 50: 11 LUSC |
| No 3 Mb size filter on TCGA | 54 tumours above 70% instead of 56; ACC, SARC, GBM and MESO counts unchanged |

The mixture is stable; the leading type is not. One glioblastoma among the nearest 15 (TCGA-32-1987) is heavily fragmented and only 26% LOH by ABSOLUTE, so its ASCAT fit is doubtful.

## Methods

- **Reference.** [ASCAT v3 TCGA release](https://github.com/VanLoo-lab/ascat/tree/master/ReleasedData/TCGA_SNP6_hg19), hg19, one sample per patient, 10,674 tumours in 33 types (10,129 primary solid, 359 metastatic, 183 blood, 3 recurrent). It gives major and minor copy per segment. [ABSOLUTE PanCanAtlas segments](https://gdc.cancer.gov/about-data/publications/pancanatlas) are the second algorithm. Mutations and histology are from the cBioPortal PanCanAtlas studies (four gene IDs queried; no large mutation file). URLs, sizes, SHA-256 and dates are in [download_manifest.json](../references/loh/download_manifest.json).
- **Patient encoding.** Copy-neutral LOH = 2+0, loss = 1+0, gain = 2+1 (19q x3-4 = 2.5+1), unlisted = 1+1. Partial arms keep their coordinates. The CDKN2A segment is coded as loss, as reported. X and Y are excluded. An arm is named for a state covering at least 80% of it, otherwise "mixed" (5q, 7q, 9p, 19p, 22q). See [patient_arm_states.tsv](../results/loh-lineage/patient_arm_states.tsv).
- **Matched resolution.** TCGA segments under 3 Mb were dropped after joining equal neighbours, then rejoined. Centromeres, heterochromatin and acrocentric short arms are excluded for both.
- **Distance.** 39 arms, equal weight. Per arm: half the difference in LOH fraction, plus half the difference in mean log2(copy / tumour ploidy), clipped at ±1 and scaled to the same range. LOH and copy number therefore count separately and equally, and doubling every copy count changes nothing.
- **Similarity set.** 9,966 tumours with ASCAT QC "Pass"; 708 "Likely normal" flat profiles are left out of the similarity step but kept in the frequency tables.
- **Retained set.** Fraction without LOH for each of 22 chromosomes, correlated with each type's mean over its tumours above 70% LOH (types with at least 3); null from 10,000 shuffles of the patient's chromosomes. In calibration a tumour is left out of its own type's mean.
- **Thresholds.** 70% came from the brief; 15 neighbours from the earlier UMAP note; the 3 Mb limit from the assay. None was set from the patient's result. Added after seeing first results, as checks only: precision of the type vote across all LOH levels, how often high-LOH tumours reach the patient's neighbour counts, ASCAT-ABSOLUTE agreement on doubling, the poor-match percentile for the retained set, and the run without a size filter. Seed 41.

## What this cannot establish

- **Lineage.** No probability of mesothelioma or carcinoma can be read from this.
- **Carcinoma of unknown primary.** TCGA has no such class, very few brain metastases, and no NUT carcinoma, SMARCA4-deficient thoracic tumour, meningioma or other rare entity. If the true type is missing, the method still returns neighbours.
- **Whether the pattern came from the original tumour.** The patient sample is a metastasis; TCGA is almost all primaries. Later copy-number evolution could move it away from its own type.
- **Platform effects.** OncoScan at 3 Mb, transcribed from a report, is compared with SNP6 arrays run through one algorithm. The report could omit smaller or subclonal events, and "unlisted" is assumed to mean two normal copies. The copy-number channel, which carries the LUSC signal, is the more exposed: OncoScan states are relative to a baseline chosen by the laboratory. LOH is more robust.
- **Small groups.** Only 3 TCGA mesotheliomas exceed 70% LOH. "Does not match" rests on 3 cases plus the published 5 and the cytogenetic series cited there.
- **Absent mutations.** The patient's exome is tumour-only; an SETDB1 or TP53 structural loss would not be seen.

## Next step with the most value

Test the patient against near-haploid cases outside TCGA (the ICGC mesotheliomas in Hmeljak et al., and MESOMICS copy-number calls if available) and against a metastasis or unknown-primary cohort with allele-specific copy number. That fills the two gaps that matter most here.

## Files and reproduction

`.venv/bin/python analysis/loh_lineage.py` from the project root (about 40 seconds with cached references; 256 MB on first download). Two consecutive runs gave byte-identical outputs. The patient table is embedded in the script and nothing about the patient is sent over the network.

- [Per-type LOH](../results/loh-lineage/loh_burden_by_type.tsv) · [near-haploid counts](../results/loh-lineage/near_haploid_by_type.tsv) · [the 56 high-LOH tumours](../results/loh-lineage/high_loh_cases.tsv)
- [Nearest tumours](../results/loh-lineage/patient_nearest_tumours.tsv) · [neighbour composition](../results/loh-lineage/patient_neighbour_composition.tsv) · [counts against high-LOH references](../results/loh-lineage/patient_count_vs_high_loh_references.tsv)
- [Recovery](../results/loh-lineage/recovery_leave_one_out.tsv) · [high-LOH confusion](../results/loh-lineage/high_loh_confusion.tsv) · [calls by type](../results/loh-lineage/high_loh_calls_by_type.tsv)
- [Retained-set match](../results/loh-lineage/retained_set_match.tsv) · [calibration](../results/loh-lineage/retained_set_calibration.tsv) · [focal events](../results/loh-lineage/focal_events_by_type.tsv)
- [ASCAT versus ABSOLUTE](../results/loh-lineage/high_loh_ascat_vs_absolute.tsv) · [ABSOLUTE neighbours](../results/loh-lineage/sensitivity_absolute_neighbours.tsv) · [summary](../results/loh-lineage/summary.json) · [manifest](../results/loh-lineage/manifest.json)
