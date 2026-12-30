# Are these drugs' target pathways present in this tumour? — December 28, 2026

**MTAP deletion is the one trial biomarker these data support, and that support rests on DNA (two assays) and protein (MTAP and p16 loss), with RNA agreeing: MTAP is about eleven-fold below a second patient on the same assay, against 0.83x for the other 593 expressed panel genes. The two RNA signature results do not hold up. The TEAD score sits at the 93rd / 95th / 99th percentile of three mesothelioma cohorts, but a random-gene-set test does not separate it from arbitrary gene sets (joint p 0.14 size-matched, 0.11 expression-matched, 0.08 also matched on capture shift; 5,000 draws each). The 18-gene immune signature, at the 2nd–3rd percentile, also fails (0.09 / 0.17 / 0.14). The reason is general: this sample lands beyond the 95th or 5th percentile for about 4 in 10 random gene sets, against about 1 in 10 for ordinary mesotheliomas. Both RNA grades go from moderate to weak. This does not show that TEAD output is normal or that the tumour is inflamed; it shows that these percentiles cannot establish either. The DNA lesions, PD-L1 TPS 3% and TMB 3/Mb are unaffected.**

*Revised the same day: section 0 added, TEAD and pembrolizumab grades lowered, and several errors in the first version corrected (listed at the end).*

Research analysis of one pretreatment specimen. Pathway activity inferred from RNA is **not** protein activity and **not** drug sensitivity; none of this is a treatment recommendation, an eligibility determination, or a predicted response. Trial eligibility is decided by the trial team on pathology and local testing.

## What was measured, and against what

| | |
|---|---|
| Patient RNA | July 2026 brain metastasis, Caris CASE, re-quantified with Salmon against GENCODE v23 (`results/requant/salmon_gencode_v23_gene_tpm.tsv`). The vendor table is carried through every analysis as a sensitivity check. |
| Same-assay reference | A second, unrelated Caris patient (stage IV pancreatic, open release, case TN25-112103), same library chemistry, same Salmon pipeline. n = 1 of a different cancer: it shows which patient-versus-cohort differences are shared assay artefacts. Local analysis only. |
| Mesothelioma cohorts | TCGA MESO 87 (57 epithelioid / 23 biphasic / 2 sarcomatoid / 5 unspecified), MESOMICS 109 (71 / 25 / 13), GSE327166 79 (40 / 23 / 16) |
| Pan-cancer | 3,041 TCGA tumours across 33 projects |
| Assay calibration | 7 capture / FFPE cohorts, 984 samples (MET500 capture and polyA, Treehouse hybrid capture, Vareslija, GSE345865, GSE271259, GSE245467) |
| Copy number | ASCAT SNP6 segments for 2,943 of the TCGA expression samples, used to split them into MTAP-deleted and MTAP-retained |

**The panel rule.** 709 of the 17,710 analysed genes are on the Caris 720-gene capture panel and are inflated by a median factor of 2^3.04 in this library against TCGA medians by this script's normalisation (2^3.37 in the same-assay reference patient; off-panel genes 2^0.06). The capture-panel-bias note's estimate, computed against TCGA medians gene by gene without the expression floor used here, is about six-fold; the two agree on the substance. No panel gene's level is compared with a public cohort anywhere in the conclusions. Every gene discussed below is flagged for panel status in `results/drug-pathways/gene_percentiles.tsv`, and panel genes are marked with an asterisk in the figures.

**Gene universes** (used throughout, fixed from external lists and reference cohorts, never from patient values): *all genes* 17,710 · *panel removed* 17,001 · **assay-robust 11,478** (panel, histone, mitochondrial, shortest 5%, TCGA-silent and capture-shifted genes removed; the headline universe) · *strict* 10,701 (the published level-5 filter with the panel list also removed).

## 0. Can a signature percentile from this sample be trusted? The random-gene-set test

A parallel analysis (`preclinical-response-2026-12-28.md`, Q2) found that random gene sets often matched the patient's percentile on a different TEAD signature. The same question is asked here of every signature this note quotes, with 5,000 draws per null and a fixed seed. Matching uses the reference cohorts only.

- **Null A:** random genes, same set sizes. **B1:** also matched on mesothelioma-cohort expression decile. **B2:** also matched on capture-shift decile. **C:** the real TEAD genes with positive and negative labels shuffled; it does not apply to one-direction sets.
- **Joint p** compares the patient's weakest cohort with each random draw's weakest cohort. The rule was written before the first run: a score counts as distinguishable only if joint p ≤ 0.05 under A, B1 and B2 on assay-robust genes, and an RNA grade of moderate requires that.

| Score (assay-robust) | Patient percentile | A | B1 | B2 | C | Distinguishable |
|---|---|---:|---:|---:|---:|---|
| **TEAD score** | 93 / 95 / 99 | 0.14 | 0.11 | 0.08 | 0.11 | **no** |
| TEAD positive half | 94 / 95 / 91 | 0.15 | 0.006 | 0.006 | 0.09 | no (passes B1 and B2 only) |
| TEAD negative half (low) | 15 / 11 / 1 | 0.20 | 0.55 | 0.53 | 0.0006 | no |
| Wang22 (14 genes used) | 90 / 61 / 94 | 0.32 | 0.13 | 0.18 | – | no |
| Four core targets | 95 / 83 / 96 | 0.22 | 0.09 | 0.16 | – | no |
| **TIS18 (low; 14 genes used)** | 2 / 2 / 3 | 0.09 | 0.17 | 0.14 | – | **no** |

**The subtraction does not cancel the problem.** Under A, the null for the positive-minus-negative score is as wide as for either half (5–95% range 0 to 100 in every cohort). The verdict is the same in all four gene universes and on the vendor table. The nearest thing to an exception is the TEAD score under B2, at joint p 0.04 on all genes and 0.05 with the panel removed, but A and B1 fail there too.

**The positive half is the one piece worth following up.** Random genes in the same expression range usually land *low* in this sample (median percentile 1 to 6), while the positive effectors land at 91–95. That is not a pass: it fails the size-matched null, and it was singled out after seeing the results. The low negative half is what expression-matched random genes do anyway (p about 0.5), so it adds no evidence. Its small p under C says only that the negative genes sit lower than the positive genes.

**Controls** (`null_test_control_summary.tsv`, figure 5). Every mesothelioma was scored in turn as the "patient" against the rest of its own cohort; a random 30 per cohort were also marked in advance. Ordinary tumours reach p ≤ 0.05 at about the nominal rate: 4.6 / 4.6 / 5.1% for the TEAD score under A (1, 2 and 2 of the random 30), and 2–9% across all sets and nulls. Their median share of random sets beyond the 95th or 5th percentile is 9–11%. The patient's is 38–44% under A, reached by at most one tumour in any cohort. The second Caris patient, against 100 pancreatic tumours, is at 48–51%. That fits an assay effect, but n = 1, and brain-metastasis site, FFPE and tumour biology are not excluded.

**Limits of the test.** It has little power here. Under A, even the 100th percentile in all three cohorts would give a joint p of only about 0.04. For TIS18 under B1 and B2 the floor is 0.10 and 0.07, so TIS18 could not have passed the rule at all. A z-score version without that ceiling was added after seeing this; it gives the same verdicts (TEAD score 0.11 / 0.08 / 0.06; TIS18 0.11 / 0.22 / 0.19). Random genes are also less co-regulated than a real pathway, which can make the null harsher. Failing is therefore absence of evidence, not evidence that the pathway is off.

**It reaches further than these scores.** 22% of random 160-gene sets are beyond the 95th or 5th percentile in *all three* cohorts, so the 10 of 50 Hallmark sets in section 4 (20%) are no more than arbitrary sets give. Among the 11,478 single assay-robust genes, 18% are at or above the 95th percentile in all three cohorts and 7% at or below the 5th. Single-gene percentiles below, such as PRMT5 high or CD8A low, are descriptive only. The MTAP result does not depend on this kind of percentile.

## 1. TEAD inhibitors — VT3989 (NCT04665206), ISM6331 (NCT06566079)

**The score is high in all three cohorts, but section 0 shows it is not distinguishable from arbitrary gene sets in this sample. The percentiles below are descriptive.**

TEAD score (positive effectors minus negative effectors, mean within-sample rank), patient percentile:

| Universe (genes) | TCGA MESO | MESOMICS | GSE327166 | TCGA pan-cancer |
|---|---:|---:|---:|---:|
| all genes (17,710) | 94 | 96 | 100 | 100 |
| panel removed (17,001) | 94 | 96 | 100 | 100 |
| **assay-robust (11,478)** | **93** | **95** | **99** | **100** |
| strict (10,701) | 93 | 95 | 100 | 100 |

The vendor table gives the same picture (93–100). The December 5 implementation reproduces exactly on all genes (TCGA 94.3, MESOMICS 96.3 — both published values).

By histology, on assay-robust genes: epithelioid **96 / 100 / 100**, biphasic 87 / 96 / 96, sarcomatoid 50 (n=2) / 69 / 100. The one group where the patient is unremarkable is MESOMICS sarcomatoid (n=13) — the same group that weakened the result in the December 18 subtype work, and the relevant one given that this tumour scores at the sarcomatoid end of the differentiation score.

**The two halves, reported separately** (`tead_halves.tsv`, figure 1). Positive effectors are at percentile 94 / 95 / 91; negative effectors at 15 / 11 / 1. In deviation terms the positive half contributes +0.03 to +0.05 and the negative half −0.01 to −0.03, so **25 / 27 / 44% of the score's deviation comes from the low negative half** in the three cohorts (18–45% within histology groups, and 57% in the two-tumour TCGA sarcomatoid group). The negative-effector list is full of epithelial differentiation genes (CLDN4, S100A14, RBM47, KLK11 among the most depressed), so part of the "high TEAD score" is the same loss of epithelioid differentiation documented on December 18, not independent evidence of YAP activity.

**Target-level detail is split.** On assay-robust genes the four classic targets score at percentile 95 / 83 / 96 as a rank set, but gene by gene against TCGA/MESOMICS/GSE327166: ANKRD1 97 / 97 / 99 (z +3.4 / +2.1 / +3.1), AMOTL2 44 / 26 / 49, CCN2/CTGF 52 / 17 / 23, CCN1/CYR61 22 / 4 / 3. As a z-score average (the December 5 definition), Wang22 is 94 / 21 / 66 on assay-robust genes against 100 / 83 / 66 on all genes; as a rank score, 90 / 61 / 94 against 100 / 83 / 97. Part of the drop is that 8 of its 22 genes drop out as panel, capture-shifted or short. **Wang22 is not a robust result here.** Off-panel Hippo context: TEAD1 100 / 90 / 61 but capture-shifted; TEAD2–4 and VGLL4 mid-to-low; LATS1 100 / 69 / 68 and LATS2 84 / 28 / 51, both capture-shifted and both carrying the DNA lesions, so their RNA says nothing about kinase function. YAP1, WWTR1 and NF2 are panel genes and are not interpretable.

**Assay bound, on direction only.** These checks ask whether the assay pushes this score up on average; they do not address section 0. The same-assay reference patient's TEAD score is at the 12th percentile of 100 TCGA pancreatic tumours, so there is no sign of an upward push. Individual calibration samples vary: about 20% of MET500 tumours are above the 95th percentile of their own type. Across seven calibration cohorts the median displacement in their own tumour type is −0.03 to +0.02 (patient deviation +0.06 to +0.07); 372 MET500 tumours sequenced both ways give a capture-minus-polyA median of 0.00 (5th–95th −0.01 to +0.01); 10% cerebellum or 20% spinal cord mixed into TCGA mesotheliomas moves the score by −0.02 and −0.01.

**DNA.** BAP1 p.R57fs on 3p loss and LATS1 p.N127fs on 6q loss, both at allele fractions consistent with no intact copy (LATS1 at 87x depth only); LATS2 p.G960R on monosomy 13, significance unknown; **NF2 shows no alteration on exome or array.** The published VT3989 phase 1/2 (Yap et al., Nat Med 2025;31:4281, 172 patients, 135 mesothelioma, ORR 26% at clinically optimised doses) is the source for those figures. Conference coverage, not the abstract I read, reports responses with and without NF2 mutation. An intact NF2 may therefore not matter clinically, but it means the upstream rationale here rests on LATS1 and BAP1, not on the canonical lesion.

**Grade: weak (was moderate).** The LATS1 and BAP1 lesions remain a DNA rationale, but this RNA does not add to it. The parallel preclinical note separately finds no added YAP/TEAD dependency in cell lines with LATS1/2 loss and intact NF2.

## 2. MTA-cooperative PRMT5 inhibitors — TNG462 (NCT05732831), TNG456 ± abemaciclib (NCT06810544), BAY 3713372 (NCT06914128), MRTX1719 / BMS-986504 (NCT05245500)

**This is the strongest row in the table, on DNA and protein evidence. The RNA agrees.**

All four trials require documented homozygous MTAP deletion or MTAP protein loss. That is already established on DNA (8 Mb 9p21 deletion on the Caris exome and the BWH OncoScan array) and on protein (MTAP and p16 loss by IHC at Tata, on the later node block). The RNA question is whether a bulk transcriptome with detectable MTAP contradicts it. It does not:

| Reading | Value |
|---|---|
| MTAP TPM, patient | 5.5 (Salmon) / 4.9 (vendor) — and MTAP is a **panel gene**, so this is a value already boosted about eight-fold |
| MTAP TPM, same-assay reference patient | 67.0 |
| Patient / reference | **0.089 (11x down)**, against 0.83x for the other 593 expressed panel genes; MTAP is in the **bottom 2.3%** of them, and in the bottom 0.6% after removing the expected mesothelioma-versus-pancreas difference |
| Percentile among 55 MTAP-retained TCGA mesotheliomas, panel-relative | **0** |
| Percentile among 32 MTAP-deleted TCGA mesotheliomas, panel-relative | 3 |
| For scale: TCGA MTAP-deleted vs retained | median 1.9 vs 8.9 TPM, AUC 0.95 (87 MESO); pan-cancer 2.0 vs 12.1, AUC 0.96 (244 deleted / 2,698 retained) |

**The 9p21 neighbourhood confirms the extent** (figure 2, `chr9p_neighbourhood.tsv`). Of 67 genes on 9p with a TCGA MESO median of ≥2 TPM, the 9 informative genes inside the reported 21.1–29.5 Mb loss segment sit a median **−2.44 log2** below MTAP-retained mesotheliomas after removing the same-assay offset, while the 58 flanking genes sit at **+0.02** (one-sided Mann–Whitney p = 6e-05; p = 0.04 without the offset correction). CDKN2A −4.5, CDKN2B −2.4, MTAP −3.1, TUSC1 −2.3, CAAP1 −4.2, IFT74 −3.3, PLAA −2.4. The type I interferon cluster at 21.1–21.5 Mb is uninformative — those genes are at ~0 TPM in every mesothelioma, so RNA cannot say whether they are co-deleted. **The contrast is one of medians, not of every gene.** KLHL9 (−0.5) and C9orf72 (−0.1), both inside the segment, are not clearly depressed; KLHL9 falls 2.2 log2 in TCGA mesotheliomas that delete it, so that is unexplained. Some flanking genes are low too (CA9 −7.0, IL11RA −2.4, BNC2 −2.3). The reference patient's own 9p status is unknown, and the adjusted values depend on it.

**What argues the other way, reported plainly.** The only published *expression* correlate of PRMT5-inhibitor sensitivity that could be sourced and verified is the CLNS1A/RIOK1 ratio (Braun et al., Cancer Cell 2017, PMC5929990: high ratio went with EPZ015666 sensitivity across 18 cell lines; it is a cell-line correlate of a first-generation, non-MTA-cooperative inhibitor, never validated in patients). The patient's ratio is low — percentile 0 / 3 / 0 — the direction reported with resistance. **But the same-assay reference patient's ratio is at the 0th percentile of pancreatic tumours too, so this readout is assay-confounded and should not be used in either direction.** No validated expression signature for MTA-cooperative PRMT5 inhibitors was found; none was invented. Component genes, off-panel: PRMT5 high (98 / 100 / 100), RIOK1 high (100 / 99 / 100), MAT2A 93 / 21 / 0, WDR77 low (0 / 3 / 3), CLNS1A 1 / 84 / 13. These are descriptive; none is a validated biomarker.

**Grade: strong** — on the DNA and protein evidence. The random-gene-set test does not bear on it.

### The abemaciclib arm (NCT06810544) separately

CDKN2A loss is a real DNA rationale for CDK4/6 inhibition. **Our comparison with public cohorts cannot read this axis:** CDK4, CDK6, CCND1, CCND2, CCND3, CCNE1 and RB1 are *all* on the boosted panel. Against the same-assay reference, CDK4 is 2.6x and CDK6 6.9x higher while RB1 is 2.1x lower — a single n=1 comparison across two tumour types, not a biomarker. The vendor report gives percentiles against its own same-assay cohort, which avoids the panel problem: CCND1 99, RB1 12, CCNE1 10, CDKN2A 5. RB1 has lost one copy (monosomy 13), with no RB1 mutation reported. The off-panel proliferation readouts disagree: E2F1 is at 5 / 0 / 29, while the Hallmark E2F-target and G2M sets are at 92 / 97 / 91 and 94 / 97 / 94. **Grade: weak.**

## 3. The current regimen — platinum, pemetrexed, pembrolizumab

### Pemetrexed

Off-panel throughout, so the percentiles are usable. TYMS high (76 / 99 / 99), GART high (99 / 100 / 92), DHFR mid (39 / 17 / 41), FOLR1 87 / 80 / 91 but at 1.5 TPM (the vendor's own RNA percentile was 30), SLC19A1 86 / 85 / 97, SLC46A1 0 / 2 / 0, GGH high but capture-shifted, **FPGS low (0 / 5 / 1)**.

Two published ratios, added after TYMS had been seen high and FPGS low, both from the same 56-patient qPCR study (Mairinger et al., Oncotarget 2017, PMC5514925: high FPGS/TYMS and SLC19A1/TYMS associated with longer overall survival): FPGS/TYMS at percentile **1 / 0 / 0**, SLC19A1/TYMS at 54 / 6 / 33. The FPGS/TYMS direction is the unfavourable one in all three cohorts and pan-cancer, and it is **not** an assay artefact — the same-assay reference patient sits at the 98th percentile of pancreatic tumours for the same ratio.

Against that: one of the two largest studies of these markers (Lustgarten et al., JTO 2013, 85 mesotheliomas, PMC3601580) found no association of TS or FPGS with disease control, time to progression or survival, and concluded they "should not be used to guide therapeutic decisions". Christoph 2012 (84 patients, PMC3645940) found an association; Mairinger 2013 (63 patients) found FPGS and RFC associated with survival but TS not. **The literature conflicts and these are protein/qPCR markers, not RNA-seq percentiles.** There is a separate, independent argument in the opposite direction: MTAP deficiency has been linked to antifolate sensitivity in 9p21-loss urothelial cancer (Alhalabi et al., Nat Commun 2022, PMC8980015 — 3/7 responses prospectively, 4/4 retrospectively, no mesothelioma data). **Grade: weak; this neither supports nor argues against the regimen the patient is already on.**

### Platinum

ERCC1, BRCA1, BRCA2, RAD51 and XRCC1 are all panel genes. The one off-panel candidate, SLFN11, is capture-shifted, and the two tables disagree with the vendor (Salmon 69 / 14 / 10; vendor report 83 in its own mesothelioma cohort). DNA context is descriptive only: BAP1 truncating on 3p loss, 82% genome-wide LOH, no BRCA1/2 alteration, TMB 3/Mb, MSS. **Grade: uninformative** — there is no platinum readout here that is both off-panel and assay-stable.

### Pembrolizumab

The 18-gene tumour inflammation signature (Danaher et al., JITC 2018, PMC6013904, Table 1 — verbatim gene list; the published weights were not reproduced, so this is an unweighted rank version) is at percentile **2 / 2 / 3**, and at 19 in TCGA pan-cancer. It stays in the bottom few percent on all genes, panel-removed, assay-robust and strict universes and on both patient tables, and at 17 / 8 / 10 after the same-assay adjustment, with 5–95% ranges of 0–70 / 0–54 / 0–66. **It is not distinguishable from arbitrary gene sets (section 0).** By histology it is at or below the 8th percentile in every group of every cohort (highest: MESOMICS biphasic, 8.0).

Gene by gene: CD8A 0 / 0 / 0, PRF1 0 / 0 / 0, CD3D 6 / 1 / 10, CXCL9 14 / 1 / 14, CCL5 5 / 2 / 4, CXCR6 2 / 0 / 5, PSMB10 0 / 0 / 17. Antigen presentation is also low: TAP1 0 / 0 / 1, TAP2 1 / 0 / 39, HLA-A 5 / 1 / 22, HLA-B 3 / 5 / 3, HLA-DRA 7 / 0 / 9; B2M is a panel gene (0 / 5 / 3 even so). Note the LOH context — 6p is gained, 15q (B2M) is copy-neutral LOH — but the vendor reported HLA-A LOH as not detected, and this RNA cannot assay allele-specific HLA loss. CD274/PD-L1 and PDCD1LG2 are panel genes; the clinical 22C3 TPS was 3%.

**The assay is a live explanation.** The calibration cohorts also sit low on this signature in their own tumour types (median percentile 18–49 across the seven). The patient is below every cohort median, but individual calibration samples go as low. The earlier December 5 note already flagged that a low averaged immune proxy hides discordance (PTPRC high, T-cell markers low); that remains true here — this is an inference about T-cell and interferon programme abundance in one bulk pretreatment specimen, not a measure of response. **Grade: weak (was moderate).** The low readout agrees with TPS 3% and TMB 3/Mb, but adds little to those clinical measurements.

## 4. Broad pathway scan

50 Hallmark sets, rank-scored on assay-robust genes, with a rule fixed before looking: extreme means at or beyond the 95th / 5th percentile **in all three mesothelioma cohorts**, then it must stay beyond the 90th / 10th on the vendor table and on the strict gene set, stay extreme after the same-assay adjustment, and exceed every median displacement measured in six capture/FFPE cohorts (MET500 polyA excluded) and in brain-mixed mesotheliomas.

Ten sets are extreme in all three cohorts: high — hedgehog signalling, mitotic spindle, mTORC1 signalling, pancreas beta cells, spermatogenesis; low — apical junction, bile acid metabolism, IL2-STAT5 signalling, interferon alpha response, interferon gamma response. **Only hedgehog signalling survives every check** (100 / 97 / 99; pan-cancer 83; reference patient at the 54th percentile of pancreatic tumours, so not an assay effect; deviation +0.05 against a calibration range of +0.01 to +0.04 and a brain-mixing displacement of 0.04). The margin is small and the set is 36 genes, 23 of them in the robust universe, and its TCGA leaders are LGG, PCPG and GBM — i.e. the set reads partly as neural lineage, which is exactly the admixture this specimen has. **It should be treated as a lead to look at, not a finding.**

The two interferon sets are the ones most relevant to the immune section: low in all three cohorts (1–3), but they fail the same-assay check (adjusted 13–29), so they add nothing to the immune section.

**Ten extreme sets of 50 is what random gene sets give in this sample (section 0).** How often a set survives *every* check by chance was not tested. Among real tumours, scoring each cohort's own mesotheliomas through the identical pipeline against the other two, the median tumour is extreme for 3–8 of 50 sets and the 95th percentile is 10–18. The patient trips 13–16. **9% of TCGA and 19% of MESOMICS mesotheliomas are as extreme as the patient**, so the count itself is unremarkable; only GSE327166 (0%) makes it look unusual.

**Control that the filtered pipeline keeps TCGA sensible:** across the 50 sets, scores from the 11,478-gene filtered pipeline correlate with the all-gene scores at Spearman median 0.97 (minimum 0.79, WNT); the expected leader is in the top three TCGA projects for **11 of 11** sets written down in advance (bile acid, xenobiotic, coagulation → LIHC; androgen → PRAD; oestrogen early → BRCA; allograft rejection → DLBC; myogenesis → SARC; oxidative phosphorylation → KICH; E2F → TGCT/DLBC/CESC; hypoxia → KIRC; EMT → SARC/MESO).

## 5. Evidence table

Full text with every number: [`results/drug-pathways/evidence_table.tsv`](../results/drug-pathways/evidence_table.tsv) and [`evidence_table.md`](../results/drug-pathways/evidence_table.md).

| Drug / class | Target | Readout | DNA | RNA (robust) | Concordance | Assay risk | Grade |
|---|---|---|---|---|---|---|---|
| TEAD inhibitors (VT3989, ISM6331) | TEAD1-4 / YAP-TAZ output | 482-effector rank score, halves apart | BAP1 and LATS1 truncations with no intact copy; **NF2 unaltered** | score 93 / 95 / 99, **not distinguishable from random gene sets (joint p 0.14 / 0.11 / 0.08)**; ANKRD1 high, CCN1/CCN2 not raised | all cohorts and universes; not against sarcomatoid tumours in TCGA (50, n=2) or MESOMICS (69, n=13) | high for the percentile (38–40% of random sets land beyond 95/5) | **weak** (was moderate) |
| PRMT5 inhibitors (TNG462, BAY 3713372, MRTX1719) | PRMT5–MTA, via MTAP loss | MTAP vs same-assay reference and vs ASCAT-called TCGA; 9p21 positional contrast | 8 Mb 9p21 deletion ×2 assays; MTAP + p16 protein loss | MTAP 11x below the reference (other panel genes 0.83x), pct 0 of 55 retained; segment −2.4 vs flank +0.0 log2, p=6e-05 | both tables; p=0.04 without the reference adjustment; KLHL9 and C9orf72 not low | low for MTAP (same-assay, within-sample) | **strong** |
| TNG456 + abemaciclib | PRMT5 + CDK4/6 | CDK4/6, cyclin D, RB1, E2F1 | CDKN2A (p16) deleted; CCND1 copy-neutral; RB1 one copy lost | axis is on-panel; vendor percentiles CCND1 99, RB1 12; E2F1 5 / 0 / 29 but E2F targets 92 / 97 / 91 | mixed | **high** (panel) | **weak** |
| Pemetrexed | TYMS, DHFR, GARFT | folate genes + 2 published ratios | MTAP-loss/antifolate link is from urothelial cancer, n=7 and 14 | TYMS 76 / 99 / 99, FPGS 0 / 5 / 1; FPGS/TYMS pct 1 / 0 / 0 | unfavourable direction in all cohorts | low–moderate (reference at 98th pct for the ratio) | **weak** |
| Platinum | crosslink repair | ERCC1, SLFN11, HR context | BAP1 truncating, LOH 82%, TMB 3, MSS | ERCC1/BRCA on panel; SLFN11 capture-shifted, 69 / 14 / 10 | tables disagree | high | **uninformative** |
| Pembrolizumab | PD-1 / PD-L1 | TIS18, T-cell and antigen-presentation genes | TMB 3/Mb, MSS, TPS 3%, HLA-A LOH not detected | TIS18 pct 2 / 2 / 3, **not distinguishable from random gene sets (joint p 0.09 / 0.17 / 0.14)** | 8–17 after adjustment, ranges reaching 54–70 | high for the percentile | **weak** (was moderate) |
| Broad scan | 50 Hallmark sets | rank score, robust genes | n/a | 10 extreme in all three cohorts, 1 survives every check (hedgehog) | random sets are extreme as often (22%) | high | **weak** |

Grades: *strong* = an orthogonally confirmed DNA or protein biomarker that the trial itself requires; *moderate* = a consistent RNA readout that is distinguishable from random gene sets, with a plausible mechanism but no validated link to response; *weak* = a real rationale that these RNA data cannot test or do not establish, or a marker whose literature conflicts; *uninformative* = no readout survives the assay constraints.

## What this cannot establish

- **Whether TEAD output or immune infiltration is truly unusual here.** The random-gene-set test fails both signatures, and it has little power to detect a real effect in this sample.
- **Nothing here predicts response to any drug.** Target-pathway RNA abundance is not protein activity, not pathway flux, and not drug sensitivity. No validated response signature exists for any of these agents in mesothelioma; where a published expression correlate exists (CLNS1A/RIOK1; FPGS/TYMS) it is unvalidated, from a different drug generation or a different assay type, and in one case assay-confounded here.
- **No eligibility conclusion.** The epithelioid requirement of the VT3989 phase 3, the pathology diagnosis, and the acceptability of each centre's MTAP evidence are determinations for the trial team.
- **One specimen, wrong compartment, pretreatment.** A July brain metastasis against pleural primaries; systemic therapy started in September. Brain and stromal admixture (estimated 1–2% cerebellar RNA, possibly more white-matter glia) was bounded, not removed.
- **Panel genes stay unreadable.** The boost is not a single constant and was not divided out gene by gene. Every conclusion that depends on a panel gene — the whole CDK4/6 axis, ERCC1, BRCA1/2, CD274, B2M, YAP1, WWTR1, NF2 — is reported as unreadable rather than estimated.
- **The same-assay reference is n = 1 of a different cancer.** It bounds shared assay artefacts; it cannot separate assay from tumour biology for any single gene, and the adjusted intervals are wide wherever its own value is extreme.
- **Copy-number calls for TCGA come from SNP6 arrays** (ASCAT), which miss focal events; the deleted/retained split is therefore conservative.
- **The patient's 9p segment boundaries come from the OncoScan report** rounded to 21.1–29.5 Mb; the deep part is the 8.3 Mb CDKN2A/CDKN2B/MTAP loss within it.
- **Multiplicity.** The Hallmark scan tests 50 sets; the surviving set is reported with the control showing how often real mesotheliomas produce as many extremes.

## Reproduction

```
cd  && .venv/bin/python analysis/drug_pathways.py
```

About 70 seconds, deterministic (seed 41). One network call on first run (UCSC hg19 `ncbiRefSeqCurated` for chromosome 9p, cached as `results/drug-pathways/chr9p_genes_hg19.tsv`); no patient data is sent anywhere. All inputs and outputs with SHA-256 are in [`results/drug-pathways/manifest.json`](../results/drug-pathways/manifest.json); headline numbers in [`summary.json`](../results/drug-pathways/summary.json).

Tables: [score percentiles](../results/drug-pathways/score_percentiles.tsv) · [TEAD halves](../results/drug-pathways/tead_halves.tsv) · [TEAD half genes](../results/drug-pathways/tead_half_genes.tsv) · [TEAD ladder](../results/drug-pathways/tead_union_rank_ladder.tsv) · [Wang22 and core-target z](../results/drug-pathways/wang22_core_zscores.tsv) · [gene percentiles](../results/drug-pathways/gene_percentiles.tsv) · [MTAP vs TCGA deletion](../results/drug-pathways/mtap_vs_tcga_deletion.tsv) · [TCGA MTAP calls](../results/drug-pathways/tcga_mtap_calls.tsv) · [9p neighbourhood](../results/drug-pathways/chr9p_neighbourhood.tsv) · [two-patient panel ratios](../results/drug-pathways/panel_gene_ratio_two_caris_patients.tsv) · [published ratios](../results/drug-pathways/published_ratio_biomarkers.tsv) · [Hallmark scan](../results/drug-pathways/hallmark_scan.tsv) · [Hallmark TCGA control](../results/drug-pathways/hallmark_tcga_control.tsv) · [false-extreme control](../results/drug-pathways/hallmark_false_extreme_control.tsv) · [calibration displacement](../results/drug-pathways/calibration_displacement.tsv) · [MET500 paired capture effect](../results/drug-pathways/met500_paired_capture_effect.tsv) · [brain admixture](../results/drug-pathways/brain_admixture_displacement.tsv) · [same-assay reference scores](../results/drug-pathways/same_assay_reference_scores.tsv) · [set coverage](../results/drug-pathways/set_coverage.tsv) · [gene universes](../results/drug-pathways/gene_universes.tsv) · [cohort sizes](../results/drug-pathways/cohort_sizes.tsv)

Random-gene-set test: [patient](../results/drug-pathways/null_test_patient.tsv) · [control summary](../results/drug-pathways/null_test_control_summary.tsv) · [every control tumour](../results/drug-pathways/null_test_control_tumours.tsv) · [second Caris patient](../results/drug-pathways/null_test_reference_patient.tsv) · [matching](../results/drug-pathways/null_test_matching.tsv)

Figures: [random-set nulls](../results/drug-pathways/fig5_random_set_nulls.png) · [Hippo halves](../results/drug-pathways/fig1_tead_halves.png) · [9p21 neighbourhood](../results/drug-pathways/fig2_chr9p_neighbourhood.png) · [gene panel](../results/drug-pathways/fig3_gene_panel.png) · [Hallmark strip](../results/drug-pathways/fig4_hallmark_strip.png)

## Corrections to the first version

- It said every informative gene inside the 9p segment was depressed and every flanking gene was not. That is true of the medians only.
- It said TEAD was high in every histology group. It is not against sarcomatoid tumours in TCGA (n=2) or MESOMICS.
- It said one surviving Hallmark set was what the controls produce by chance. That had not been tested.
- It compared two different versions of the Wang22 score, gave 684 calibration samples instead of 984, and called RB1 unaltered although one copy is lost.
- It treated the TIS18 position as robust without giving the wide adjusted range.

Builds on: [capture-panel bias](capture-panel-bias-2026-12-28.md) · [capture-robust map](capture-robust-map-2026-12-28.md) · [copy number and LOH](copy-number-loh-2026-12-28.md) · [mesothelioma subtype](meso-subtype-2026-12-18.md) · [Hippo–YAP results](hippo-yap-results-2026-12-05.md)
