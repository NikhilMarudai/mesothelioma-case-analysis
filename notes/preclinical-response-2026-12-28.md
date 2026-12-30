# What public preclinical data say about TEAD and MTA-cooperative PRMT5 inhibitors — December 28, 2026

**The two drug rationales are not equally supported, and the asymmetry runs opposite to the DNA
report's emphasis. The MTAP/PRMT5 axis is solid: across 1,178 CRISPR-screened lines, MTAP-deleted
lines are more dependent on PRMT5 (Cohen's d −0.67, 95% CI −0.85 to −0.49) and on WDR77 (d −0.92,
−1.11 to −0.75), the effect replicates unchanged in the current 26Q3 release, and the one published
per-line panel for a real MTA-cooperative inhibitor (MRTX1719, 111 lines) shows a 1.2 log10 shift in
IC50 by MTAP status (d −1.85). The TEAD rationale does not survive the test that matters for this
case. NF2 loss raises YAP1, WWTR1 and TEAD1 dependency (d −0.59, −0.56, −0.72). The patient's actual
configuration — LATS1/2 altered with NF2 intact, n=24 lines — does not: YAP1 d −0.15 (CI −0.50 to
+0.18), TEAD1 d +0.14, WWTR1 d +0.23. An independent mesothelioma-specific dataset agrees: in 58
patient-derived pleural mesothelioma lines, NF2 mutation raises the published YAP/TAZ target score
(d +0.74, p=0.015) and LATS2 mutation raises it (d +0.90, p=0.017), but LATS2 mutation with
wild-type NF2 (n=3) does not (d +0.14, p=0.82). In DepMap the apparent LATS2 effect is produced
entirely by the two lines that also lost NF2 (mean YAP1 −1.61 versus −0.46 for the seven
NF2-intact LATS2-loss lines). And the published literature's whole case for "LATS loss with intact
NF2 is a TEAD-inhibitor sensitivity determinant" rests on one cell line, MSTO-211H.**

Research notes. Public preclinical data only. **Cell-line dependency is not patient response, and a
model transcriptome is not a prediction.** Nothing here is a treatment recommendation or a statement
about what this patient will do on any drug.

Script: `analysis/preclinical_response.py` (plus `analysis/_spark_extract.py`, run on the DGX).
Outputs: `results/preclinical-response/` — 20 TSVs, 6 PNGs, `manifest.json`.
Rerun: `cd  && .venv/bin/python analysis/preclinical_response.py`
(add `--spark` to re-pull the 3.4 GB DepMap release and re-cut the per-gene extracts on the DGX).

---

## Data used, and which release

| Source | Version | Where | Note |
|---|---|---|---|
| DepMap CRISPR, expression, CN, LoH, mutations, Model | **24Q4 Public** | figshare 27993248, DOI 10.25452/figshare.plus.27993248.v1 | downloaded to the DGX, 3.4 GB; per-gene extracts brought back |
| DepMap CRISPR gene effect | **26Q3 Public (Chronos parameters)** | figshare 35199892 | robustness check only |
| PRISM Repurposing | Public 24Q2 | figshare 25917643 | |
| GDSC | release 8.5 | cog.sanger.ac.uk | |
| MRTX1719 111-line panel | Suppl. Table S3, PMID 37552839 | figshare 43002701 | |
| FunGeST 58 patient-derived PM lines | PMID 40991303 / Zenodo 15065200 | figshare 60748929 + Zenodo | genotype, YAP/TAZ score, 21 drugs × 48 lines |
| TEAD-inhibitor model transcriptomes | GSE262853, GSE215114, GSE222960, GSE305224, GSE269899 | GEO FTP | every record opened and the sample map rebuilt from the series matrix |
| PRMT5-inhibitor model transcriptomes | GSE240145, GSE273376 | GEO FTP | |

**26Q3 is the current DepMap release** (forum announcement, 5 October 2026). Only its Chronos
`gene_effect.csv` is on figshare; the matched 26Q3 omics live behind the portal download page, which
serves a bot challenge. I did not circumvent it, so the primary analysis uses 24Q4 Public — the most
recent release whose full file set is openly downloadable — and 26Q3 gene effect is used to check
that the conclusions do not depend on the release. They do not (`q1_release_robustness.tsv`):

| Gene | Comparison | 24Q4 d | 26Q3 d |
|---|---|---:|---:|
| PRMT5 | MTAP deleted vs intact | −0.67 | −0.67 |
| WDR77 | MTAP deleted vs intact | −0.92 | −0.93 |
| YAP1 | NF2 loss vs wild type | −0.59 | −0.51 |
| TEAD1 | NF2 loss vs wild type | −0.72 | −0.73 |

Full download manifest with URL, bytes, SHA-256 and retrieval date: `results/preclinical-response/manifest.json`
(19 files fetched locally; the 16 large DepMap/PRISM files checksummed on the DGX are in the
`_depmap_full_files_on_dgx` block).

---

## Q1a — PRMT5 axis by MTAP status

Definition: MTAP deep deletion = relative copy number < 0.2. This separates cleanly — median
MTAP log2(TPM+1) is 0.11 in the deleted group and 4.53 in the intact group, and 169 of 193 deleted
lines also have absolute copy number 0.

![PRMT5 axis by MTAP](../results/preclinical-response/fig1_prmt5_axis_by_mtap.png)

Pan-cancer, 193 MTAP-deleted versus 985 intact CRISPR-screened lines (`q1a_prmt5_axis_by_mtap.tsv`):

| Gene | MTAP-deleted mean | intact mean | difference | Cohen's d [95% CI] | p |
|---|---:|---:|---:|---|---:|
| **PRMT5** | −1.18 | −0.97 | −0.21 | **−0.67 [−0.84, −0.49]** | 6.7e-16 |
| **WDR77** | −1.66 | −1.30 | −0.36 | **−0.92 [−1.11, −0.75]** | 2.5e-26 |
| CLNS1A | −1.48 | −1.40 | −0.09 | −0.25 [−0.40, −0.10] | 7.0e-4 |
| MAT2A | −1.81 | −1.72 | −0.09 | −0.21 [−0.38, −0.05] | 8.4e-4 |
| RIOK1 | −1.21 | −1.17 | −0.04 | −0.17 [−0.33, −0.02] | 0.038 |
| MTAP (control) | +0.06 | −0.09 | +0.16 | +1.44 [1.26, 1.64] | 9.6e-51 |

Three things worth saying plainly.

- **WDR77 is the stronger MTAP-selective dependency, not PRMT5.** WDR77 is the obligate PRMT5
  partner (MEP50); both are in the drug's complex, but the genetic effect is larger on WDR77.
- **MAT2A and RIOK1 are barely modified by MTAP status** (d −0.21 and −0.17). The MAT2A arm of the
  rationale is weak at the dependency level, whatever the biochemistry says.
- **Inside mesothelioma the comparison is uninformative: 10 MTAP-deleted against 11 intact lines.**
  PRMT5 d −0.46 [−1.36, +0.44], p=0.42. The pan-cancer effect is the evidence; the
  mesothelioma-specific effect is not measurable at this n and I am not claiming it.

Modifiers, tested within the 193 MTAP-deleted lines: BAP1 loss does not modify PRMT5 dependency
(n=6 BAP1-lost among them — too few to say anything), mesothelioma lineage does not (n=10), and
CDKN2A co-deletion does not (189 of 193 MTAP-deleted lines also lose CDKN2A, so the two are not
separable in this data at all). Published work reaches the same place from a much larger screen:
Belmontes 2025 reports that in PRISM across >850 lines, "besides MTAP loss, CDKN2A/B loss is the
next predictor of sensitivity with no additional statistically substantial and reproducible genes
found" ([PMC11726016](https://pmc.ncbi.nlm.nih.gov/articles/PMC11726016/)).

## Q1b — YAP/TAZ/TEAD dependency by NF2, LATS and BAP1

![Hippo dependency by genotype](../results/preclinical-response/fig2_hippo_dependency_by_genotype.png)

Pan-cancer, 1,178 CRISPR-screened lines (`q1b_hippo_by_genotype.tsv`, group sizes in
`q1_group_sizes.tsv`):

| Group | n | YAP1 d | WWTR1 d | TEAD1 d | min(YAP1,WWTR1) d |
|---|---:|---:|---:|---:|---:|
| NF2 loss (LoF or deletion) | 36 | **−0.59** [−1.02,−0.22] | **−0.56** [−0.95,−0.16] | **−0.72** [−1.18,−0.26] | **−0.63** [−1.04,−0.26] |
| LATS1 loss | 18 | −0.12 | +0.27 | +0.13 | −0.05 |
| LATS2 loss | 9 | −1.18 [−2.38,−0.23] | +0.09 | −0.49 | −0.88 |
| LATS1 or LATS2 loss | 26 | −0.44 [−0.97,+0.04] | +0.18 | −0.07 | −0.31 |
| **LATS1/2 loss AND NF2 intact — the patient configuration** | **24** | **−0.15 [−0.50,+0.18]** | **+0.23** | **+0.14** | **−0.04** |
| LATS1/2 any alteration AND NF2 intact | 89 | −0.00 | +0.06 | +0.01 | +0.10 |
| NF2 loss AND LATS1/2 loss | 2 | (mean −1.61) | (−0.44) | (−0.94) | (−1.61) |
| BAP1 loss | 19 | −0.13 | +0.13 | +0.03 | −0.04 |

**The LATS2 result is a trap and I want to be explicit about it.** Taken alone, LATS2 loss looks
like a strong YAP1 dependency (d −1.18, p=0.011). It has nine lines. Two of them — NCI-H2052 and
LOU-NH91 — also carry NF2 loss, and those two have YAP1 gene effects of −1.29 and −1.93. The
remaining seven NF2-intact LATS2-loss lines average −0.46, against a dataset mean of −0.34. So the
signal is the NF2 signal. This is exactly the comparison the patient's genotype demands, and it
comes out null.

BAP1 loss does not modify any Hippo-effector dependency (all |d| < 0.14).

Honest limits on this analysis: single-gene CRISPR knockout understates what a pan-TEAD inhibitor
does, because TEAD1–4 are partly redundant — which is why I also report min(YAP1, WWTR1) and the
TEAD1–4 mean, and why TEAD2/TEAD3 show nothing anywhere. If the true dependency is on the
*combination*, DepMap single-gene data cannot see it. That cuts both ways and does not rescue the
LATS-with-intact-NF2 group, which is flat on every readout including the composites.

## Q1c — Which lines resemble the patient's DNA configuration

Four features: BAP1 loss, 9p21 deep deletion (MTAP and CDKN2A both), LATS1/2 alteration, NF2 intact.

![Mesothelioma lines](../results/preclinical-response/fig3_mesothelioma_lines.png)

**No line anywhere in DepMap carries all four — 0 of 1,178 pan-cancer, 0 of 21 mesothelioma**
(`q1c_mesothelioma_lines.tsv`, `q1c_patient_like_lines_pancancer.tsv`). The best mesothelioma
matches score 3 of 4:

| Line | Histology | BAP1 loss | 9p21 del | LATS alt | NF2 intact | PRMT5 | WDR77 | YAP1 | TEAD1 |
|---|---|:-:|:-:|:-:|:-:|---:|---:|---:|---:|
| MERO-14 | Epithelioid | – | ✓ | ✓ | ✓ | −1.12 | −1.25 | −0.61 | −0.80 |
| IST-MES1 | Epithelioid | ✓ | ✓ | – | ✓ | −1.28 | −1.11 | −0.47 | −0.37 |
| IST-MES2 | Epithelioid | ✓ | ✓ | – | ✓ | −1.02 | −1.49 | −0.48 | −0.54 |
| HMMME | Epithelioid | ✓ | ✓ | – | ✓ | −0.91 | −1.10 | −0.33 | **+0.22** |

MERO-14 is the closest single analogue — BAP1 intact, but 9p21-deleted, LATS-altered and NF2-intact.
Its PRMT5 dependency (−1.12) is at the mesothelioma median; its YAP1 and TEAD1 dependencies are
unremarkable. The four 3-of-4 lines are not distinguishable from the other 17 mesothelioma lines on
any of these dependencies (`q1c_patient_config_dependency.tsv`; every CI crosses zero).

For contrast, the two mesothelioma lines that do look Hippo-dependent are **NCI-H2052** (YAP1 −1.29,
and it carries NF2 loss) and **NCI-H226** (YAP1 −1.30, NF2 single-copy). Neither matches the patient
configuration. **MSTO-211H**, the line the entire LATS-with-intact-NF2 literature rests on, has a
YAP1 gene effect of −0.60 and TEAD1 of −0.29 in DepMap — middling.

## Q1d — Drug-screen data for these specific drugs

The first finding is an absence, and it is worth stating before any numbers
(`q1d_compound_availability.tsv`):

| Class | In PRISM Repurposing 24Q2 | In GDSC 8.5 |
|---|---|---|
| **TEAD inhibitor (any)** | **none** | **none** |
| **MTA-cooperative PRMT5 inhibitor** | **none** | **none** |
| PRMT5 inhibitor, SAM-competitive | GSK3326595, JNJ-64619178 | GSK591 |
| CDK4/6 inhibitor | trilaciclib | palbociclib, ribociclib |
| antifolate | – | pemetrexed, methotrexate |
| platinum | – | cisplatin, oxaliplatin |

**No TEAD inhibitor and no MTA-cooperative PRMT5 inhibitor is in any large public cell-line screen.**
Abemaciclib is in neither. The six trial drugs cannot be queried this way, so what follows is
proxies and one published panel.

**First-generation PRMT5 inhibitors have no MTAP selectivity, which is the point.** In PRISM
(n=887 lines), GSK3326595 shows d −0.00 by MTAP status and JNJ-64619178 d −0.14; in GDSC2, GSK591
shows d −0.03. The genetic dependency is MTAP-modified (d −0.67) and generation-1 chemistry does not
exploit it. That is the pharmacological argument for the MTA-cooperative class stated from public
data, and it matches Engstrom 2023's isogenic result (median IC50 262 nM in MTAP-deleted versus
286 nM in wild type for GSK3326595).

**The one real MTA-cooperative panel** (MRTX1719, Suppl. Table S3, 111 lines,
`q1d_mrtx1719_111line_panel.tsv`):

| Readout | MTAP-null (n=82) | MTAP intact (n=29) | Cohen's d [95% CI] | p |
|---|---:|---:|---|---:|
| log10 relative IC50 (µM) | −0.86 | +0.37 | **−1.85 [−2.51, −1.38]** | 1.2e-10 |
| Area under the curve | 306 | 362 | **−1.12 [−1.46, −0.84]** | 3.5e-8 |
| Maximum inhibition | 0.498 | 0.500 | −0.01 [−0.43, +0.38] | 0.74 |

MTAP status shifts **potency by about 1.2 log10**, but **not the ceiling of killing** — maximum
inhibition is identical in both groups at roughly 50%. And the panel contains exactly two
mesothelioma lines, both MTAP-null: **NCI-H2052 (AUC 269, among the more responsive) and NCI-H2452
(AUC 383, at the insensitive end of the whole panel despite homozygous MTAP deletion).** One of the
two mesothelioma lines in the only MTA-cooperative panel published is essentially a non-responder
with the right genotype.

**Other proxies by genotype** (`q1d_drug_sensitivity_by_genotype.tsv`):

- **Palbociclib, GDSC2: MTAP-deleted lines are more sensitive** (n=161 vs 784, d −0.32
  [−0.50, −0.16], p=4.6e-4). CDKN2A co-deletion is the obvious mechanism. This is the public-data
  support for a CDK4/6 inhibitor in 9p21-deleted disease and it is the clearest drug-level signal in
  the whole Q1d section. Ribociclib is directionally the same (d −0.18, p=0.051).
- No genotype group shows a platinum or pemetrexed effect that survives its CI, except that the 7
  mesothelioma lines in GDSC2 are *less* cisplatin-sensitive than other lineages (d +1.12, n=7).
- LATS1/2-altered-with-NF2-intact lines show nothing for any drug tested (all CIs cross zero).

---

## Q2 — An empirical TEAD-inhibition signature, and what it says about the patient

I derived the signature from public model data only, across **15 independent study × model units**
spanning five GEO series and five chemically distinct TEAD inhibitors (K-975, TM2, VT103, SWTX-143,
GNE-8025, VT107): GSE262853 (4 parental mesothelioma lines), GSE215114 (NCI-H226, 3 compounds),
GSE222960 (NCI-H226 and ACHN), GSE305224 (5 lines, block-paired), GSE269899 (3 models).
`q2_datasets_used.tsv` lists every arm and n.

Two built-in negative controls: the **MAPK-pathway-inhibitor-only arms of GSE305224** (same study,
same cells, a drug that is not a TEAD inhibitor) and **K-975 in the two K-975-resistant derivatives**
in GSE262853.

![TEAD signature](../results/preclinical-response/fig4_tead_signature.png)

Rule: down by >0.5 log2 in ≥11 of 15 units and not down under the MAPK-inhibitor control → **6 core
genes** (THBS1, AMOTL2, CAVIN2, TUFT1, PKP2, FJX1). Relaxing to >0.25 log2 with mean log2FC < −0.3 →
**70 genes, 62 of them off the Caris panel** (`q2_tead_signature.tsv`), containing the expected
on-target set: AMOTL2, AJUBA, THBS1, CAV1, CAVIN2, FJX1, NUAK2, WWC1, WWC2, ARHGAP29, CCDC80,
TEAD4, WTIP.

**ANKRD1, CCN1 and CCN2 — the canonical four-gene TEAD readout — are absent from the signature**,
because requiring measurement in ≥14 of 15 units excluded them: they are not expressed above
threshold in several of the non-mesothelioma lines. That is a limitation of demanding breadth, not
evidence against those genes.

### The patient's score, and why I do not believe it

![Cohort scores](../results/preclinical-response/fig5_cohort_signature_scores.png)

Scored on **16,998 off-panel genes** (all 707 shared Caris panel genes removed), within-sample
fractional ranks, patient projected after the cohorts (`q2_cohort_scores.tsv`):

| Signature | TCGA MESO epithelioid | MESOMICS epithelioid | GSE327166 epithelioid | GSE327166 sarcomatoid |
|---|---:|---:|---:|---:|
| broad, 59 genes | 98.2 | 95.8 | 97.5 | 87.5 |
| core, 5 genes | 38.6 | 12.7 | 0.0 | 68.8 |

The two tiers of the same signature disagree completely — 98th percentile on one, 0th on the other.
So I ran the test that should have been run on every percentile this project has produced
(`q2_signature_null_test.tsv`): draw 500 random off-panel gene sets of the same size and ask where
the patient lands.

| Signature | n genes | Patient percentile | Random sets: median | 95th pct | Fraction of random sets ≥ observed |
|---|---:|---:|---:|---:|---:|
| broad | 59 | 92.0 (TCGA) | 44.3 | 100.0 | **0.28** |
| broad | 59 | 92.4 (GSE327166) | 57.6 | 100.0 | **0.25** |
| core | 5 | 34.5 (TCGA) | 54.0 | 100.0 | 0.59 |

**About a quarter to a third of random gene sets of the same size put this sample at or above the
observed percentile.** The patient's apparent high YAP/TEAD transcriptional output is not
distinguishable from what an arbitrary gene set does with this sample against these cohorts. This is
a capture-assay metastasis scored against polyA and total-RNA pleural primaries, and the ranking is
dominated by that, not by the biology.

**This undercuts the strongest determinant in the published literature.** The most reproducible
predictor of TEAD-inhibitor response across four independent compound series is not a genotype at
all — it is baseline YAP/TAZ-TEAD target output (Chapeau's 4-gene signature over 263–283 lines;
Hagenbeek's ρ = −0.35, p=9.2e-7 over 196 NF2-wild-type lines; Cao's PRISM association; the 2 of 9
IAG933 PDX non-responders having the lowest basal TEAD target expression). That determinant is
measurable in principle, and **this assay cannot measure it reliably in this sample.**

### Baseline sensitive-versus-insensitive — hypothesis-grade, and I would not use it

GSE262853 is the only public dataset anywhere with TEAD-inhibitor sensitivity labels at baseline
(confirmed by exhaustive GEO search; no other series carries any sensitivity annotation). It has
four parental mesothelioma lines: MSTO-211H and NCI-H2052 reported sensitive, ACC-MESO-1 and
Y-MESO-27 reported primary-resistant (Akao 2025, [PMID 39686607](https://pubmed.ncbi.nlm.nih.gov/39686607/)).
**That is 2 lines against 2 lines.** It produces 344 up and 177 down genes at |log2|>1.5 and p<0.01,
and most of those are simply the differences between four unrelated cell lines. The patient scores
at the 0th–15th percentile on it, which I report for completeness and do not interpret.

Three problems I found in the deposit itself, worth recording:

1. **The two "K-975-resistant" derivatives do not match their stated parentals.** On expressed-gene
   correlation of the control arms (`q2_gse262853_line_identity_corr.tsv`), MSTO-211H-KR correlates
   0.91 with ACC-MESO-1 and only 0.79 with MSTO-211H; NCI-H2052-KR correlates 0.98 with MSTO-211H
   and 0.72 with NCI-H2052. Swapping the two blocks fixes one and not the other. I excluded both
   from the signature and used them only as a resistance control.
2. **K-975 suppresses MYC in all four parentals** (`q2_gse262853_myc_check.tsv`: ACC-MESO-1 −0.71,
   Y-MESO-27 −1.09, MSTO-211H −0.64, NCI-H2052 −0.38) **and only the two KR derivatives hold MYC
   flat** (+0.12, +0.06). The paper's MYC-resistance mechanism is visible in the acquired-resistant
   lines, not in the stated primary-resistant ones — so the deposited data do not independently
   corroborate the sensitive/resistant split I used.
3. I could not open the paper's figures, so the sensitive/resistant assignment rests on the abstract
   plus the fact that the KR derivatives were made from MSTO-211H and NCI-H2052.

The on-target signature is unaffected by all of this: it suppresses in every parental line, including
the resistant ones (−0.44 to −0.67 on canonical targets), which is itself the useful finding —
**primary resistance here is downstream of target engagement, not a failure to engage the target.**

---

## Q3 — Published determinants of response

Compiled by a literature agent that opened every source; I have reproduced the links. Patient status
is from the DNA/RNA context in this project, not from any new analysis.

### TEAD / YAP-TEAD inhibitors

| Determinant | Direction | Drug | Evidence | Source | Patient status |
|---|---|---|---|---|---|
| **Baseline YAP/TAZ-TEAD target output (4-gene: CCN1, CCN2, ANKRD1, AMOTL2)** | sensitising | IAG933 | 263–283 lines, incl. Hippo-unaltered | Chapeau 2024 Nat Cancer, [PMC11286534](https://pmc.ncbi.nlm.nih.gov/articles/PMC11286534/) | **not reliably measurable in this assay (see Q2 null test)** |
| High YAP/TAZ target score in NF2-wild-type cells | sensitising | GNE-7883 | 196 NF2-WT lines, ρ=−0.35, p=9.2e-7 | Hagenbeek 2023 Nat Cancer, [PMC10293011](https://pmc.ncbi.nlm.nih.gov/articles/PMC10293011/) | same |
| NF2 loss | sensitising | K-975 (14 MPM lines), GNE-7883, SWTX-143, VT series | cell panels + xenograft | Kaneda 2020, [PMC7783735](https://pmc.ncbi.nlm.nih.gov/articles/PMC7783735/); Hagenbeek 2023 | **absent — NF2 intact by exome and array** |
| **LATS1 loss with intact NF2 (LATS1-PSEN1 fusion)** | sensitising | K-975 | **one cell line, MSTO-211H** | Kaneda 2020, [PMC7783735](https://pmc.ncbi.nlm.nih.gov/articles/PMC7783735/) | **present — and this is the entire case** |
| LATS1/2 LoF (MSTO-211H again) | sensitising | IAG933; KG-FP-003; K-975 | same single line, 3 more papers | Chapeau 2024; Cao 2025 [PMC12752627](https://pmc.ncbi.nlm.nih.gov/articles/PMC12752627/); Weiss 2026 [PMC13616692](https://pmc.ncbi.nlm.nih.gov/articles/PMC13616692/) | not independent replication |
| LATS1 deletion via 6q loss | sensitising | VT107, PROTAC H122 | 2 ependymoma lines vs 1 comparator, 2–3× | Donson 2026, [PMC13661668](https://pmc.ncbi.nlm.nih.gov/articles/PMC13661668/) | different lineage; NF2 status unstated |
| **LATS deficiency NOT sufficient for TEAD1-selective agents** | **counter-evidence** | VT-103, Compound 2 | only NCI-H226 responded; LATS-deficient MSTO-211H did not | Guarnaccia 2025 PNAS, [PMC12260418](https://pmc.ncbi.nlm.nih.gov/articles/PMC12260418/) | sensitivity is agent-class-dependent |
| Low VGLL4 protein | resistance | VT-103, Compound 2 | panel + overexpression rescue | Guarnaccia 2025 | unknown |
| VGLL4 loss; NF1 loss → MAPK; CIC loss; SOCS3 loss | resistance | VT107 | genome-wide CRISPR, validated | Kulkarni 2024 EMBO Rep, [PMC11387499](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387499/) | NF1 not reported altered |
| AP-1/FOSL1 up, YAP/TEAD chromatin re-occupancy | acquired resistance | GNE-7883 | 2 independently evolved lines + WES + ChIP | Paul 2025 Nat Commun, [PMC11836325](https://pmc.ncbi.nlm.nih.gov/articles/PMC11836325/) | n/a |
| TEAD binding-site mutation | **not observed** as resistance | GNE-7883 | WES of resistant lines | Paul 2025 | n/a |
| HGF/MET up | acquired resistance | MRK-A | CDX + RNA-seq + rescue | Moure 2024, [PMID 38691847](https://pubmed.ncbi.nlm.nih.gov/38691847/) | n/a |
| MYC activation | primary resistance | K-975 | cell lines + in vivo | Akao 2025, [PMID 39686607](https://pubmed.ncbi.nlm.nih.gov/39686607/) | unknown |
| Mesothelioma lineage itself | sensitising | IAG933 | GI50 13–91 nM "irrespective of pathway alterations"; other Hippo-altered lineages ~1 µM | Chapeau 2024 | lineage contested in this case |
| Low basal TEAD target expression | resistance | IAG933 | 9 mesothelioma PDX: 7 responded; the 2 non-responders had the lowest basal TEAD targets | Chapeau 2024 | see Q2 |
| **NF2 status does not segregate clinical responders** | **neither** | VT3989 | phase 1 interim: of 6 mesothelioma PRs, 2 NF2-mutant, 3 wild-type, 1 unknown, from 34/67 NF2-mutant overall | Yap 2023 AACR CT006, [doi 10.1158/1538-7445.am2023-ct006](https://doi.org/10.1158/1538-7445.am2023-ct006) | the only genotype-resolved clinical data in the class |
| VT3989 efficacy | — | VT3989 | 172 pts, 135 mesothelioma; ORR 26% in 47 at optimised doses; 32% / DCR 86% / mPFS 10 mo in 22 within UACR thresholds | Yap 2025 Nat Med, [PMID 41111090](https://pubmed.ncbi.nlm.nih.gov/41111090/) (abstract only — full text 503'd) | — |
| Class proteinuria / podocyte toxicity | — | K-975, IK-930, VT-107 | rat tox + human podocytes | Otsuki 2024 [PMID 38556354](https://pubmed.ncbi.nlm.nih.gov/38556354/); Zielinski 2026 [PMC13694438](https://pmc.ncbi.nlm.nih.gov/articles/PMC13694438/) | — |

**No clinical response data stratified by LATS1/LATS2 status exists for any TEAD inhibitor.** The
ODM-212 TEADES trial lists LATS1/LATS2 LoF in eligibility and reports nothing by it. No paper
prospectively defines a LATS-altered / NF2-intact cohort.

### MTA-cooperative PRMT5 inhibitors

| Determinant | Direction | Drug | Evidence | Source | Patient status |
|---|---|---|---|---|---|
| **MTAP homozygous deletion** | sensitising | MRTX1719 / BMS-986504 | isogenic 12 nM vs 890 nM (>70×); 70 MTAP-del vs 26 WT median IC50 90 nM vs 2.2 µM; 5 MTAP-del mesothelioma PDX, regression in 4/5 | Engstrom 2023 Cancer Discov, [PMC10618744](https://pmc.ncbi.nlm.nih.gov/articles/PMC10618744/) | **present — homozygous 9p21 deletion over MTAP** |
| MTAP homozygous deletion | sensitising | AMG 193 | isogenic 46× viability, 90× SDMA; PRISM >850 lines | Belmontes 2025, [PMC11726016](https://pmc.ncbi.nlm.nih.gov/articles/PMC11726016/) | present |
| MTAP deletion | sensitising | TNG908 (15×), TNG462 (22–46×), TNG456 (45×) | isogenic pairs + ~200-line panel | Briggs 2025 [PMC11832951](https://pmc.ncbi.nlm.nih.gov/articles/PMC11832951/); Cottrell 2025 [PMC11912494](https://pmc.ncbi.nlm.nih.gov/articles/PMC11912494/); Cottrell 2026 [PMC13266975](https://pmc.ncbi.nlm.nih.gov/articles/PMC13266975/) | present |
| **MTAP deletion is NOT a determinant for first-generation PRMT5i** | strong negative | GSK3326595, JNJ-64619178, LLY-283, EPZ015666 | GSK-595 median IC50 262 nM vs 286 nM | Engstrom 2023; Belmontes 2025 | **reproduced here in PRISM: d −0.00 and −0.14** |
| **Heterozygous / partial MTAP loss** | NOT sensitising | class | only homozygous deletion creates the vulnerability | Genoud 2026 The Oncologist, [PMC13755876](https://pmc.ncbi.nlm.nih.gov/articles/PMC13755876/) (review) | homozygous here |
| CDKN2A/B co-deletion | sensitising, second-ranked | AMG 193 | PRISM >850 lines; no other reproducible predictor found | Belmontes 2025 | present |
| Histology independence | neutral | TNG908 | ~200-line multi-lineage panel | Briggs 2025 | helps — lineage is contested here |
| **MTAP-expressing stroma clears extracellular MTA** | **primary resistance, class-wide caveat** | class | MTAP-deleted primary GBM do **not** accumulate MTA in vivo | Barekatain 2021 Nat Commun, [PMID 34244484](https://pubmed.ncbi.nlm.nih.gov/34244484/) | **unknown and unmeasured — the single biggest caveat** |
| MAT2A upregulation | resistance | class | CRISPRa screen; AG-270 restores sensitivity | Briggs 2025 | unknown |
| Acquired resistance **not** via PRMT5 activity or binding site | mechanism exclusion | MRTX1719 | 3 resistant lines; SDMA suppression preserved; PRMT5 sequenced | Fu 2026, [PMC13510389](https://pmc.ncbi.nlm.nih.gov/articles/PMC13510389/) | n/a |
| High baseline intron retention | sensitising, depth of response | AMG 193 | 129 MTAP-del CCLE lines | Belmontes 2025 | unknown; needs read-level data |
| STK11 / SMARCA4 alterations | resistance (numerical trend only) | BMS-986504 | clinical, NSCLC n=33 | Rodon 2026 ASCO 3146, [doi](https://doi.org/10.1200/jco.2026.44.16_suppl.3146) | not reported altered |
| EGFR/KRAS/TP53 status; baseline plasma proteome | **not** determinants | BMS-986504 | clinical | Rodon 2026 | — |
| BMS-986504 efficacy | — | — | 152 pts; ORR 23%, DCR 70%, mDOR 10.5 mo; grade ≥3 TRAE 13% | Rodon 2025 ASCO 3011 | mesothelioma n=12, never broken out |
| AMG 193 efficacy | — | — | ORR 21.4% in 42 pts at active doses | Rodon 2024 Ann Oncol, [PMID 39293516](https://pubmed.ncbi.nlm.nih.gov/39293516/) | mesothelioma n=3 (2 SD, 1 PD) |
| TNG462 efficacy | — | — | 94 evaluable: ORR 27%, DCR 78%, mPFS 6.4 mo | OncLive Oct 2025 (company source) | mesothelioma not mentioned |
| **BAY 3713372** | — | — | **no preclinical data found at all** — no abstract, no selectivity number, no panel | only NCT06914128 | — |

### CDK4/6 as a partner

| Determinant | Direction | Drug | Evidence | Source | Patient status |
|---|---|---|---|---|---|
| **MTAP-null + MTA-cooperative PRMT5i** | sensitising to the combination | TNG908/TNG462 + abemaciclib or palbociclib | "combination benefit selectively in MTAP-null lines independent of tumor type", confirmed in CDX "regardless of single-agent CDK4/6 sensitivity" | Briggs 2025, [PMC11832951](https://pmc.ncbi.nlm.nih.gov/articles/PMC11832951/) | **present — best cross-class combination evidence that exists** |
| MTAP deep deletion | sensitising | palbociclib | **this analysis**, GDSC2, n=161 vs 784, d −0.32 [−0.50, −0.16], p=4.6e-4 | `q1d_drug_sensitivity_by_genotype.tsv` | present |
| MTAP loss | sensitising | abemaciclib | MiST2 post hoc, n=26: no MTAP-loss patient had PD; greater volume reduction | reported in Cedres 2026, [PMC13702549](https://pmc.ncbi.nlm.nih.gov/articles/PMC13702549/) — **primary publication not found** | present |
| Abemaciclib in p16-deficient mesothelioma | — | abemaciclib | MiST2: 12-wk DCR 14/26 = 54%, 24-wk 23%, PR 15%; 1 death from neutropenic sepsis | Fennell 2022 Lancet Oncol, [PMID 35157829](https://pubmed.ncbi.nlm.nih.gov/35157829/) | p16/CDKN2A deleted |
| Palbociclib-induced senescence is reversible | resistance | palbociclib | PM cells regrew after drug removal; no senolytic rescued it | Sreeram 2026, [PMC13076679](https://pmc.ncbi.nlm.nih.gov/articles/PMC13076679/) | — |

**No direct head-to-head or combination of a TEAD inhibitor with a PRMT5 inhibitor exists in the
literature.** The idea that MTAP-deficient tumours are more Hippo-dependent appears only as an
unsupported hypothesis in one review.

---

## Q4 — Mouse, PDX and organoid resources

![Published line panels](../results/preclinical-response/fig6_published_line_panels.png)

I analysed the one resource that is small, open and directly informative, and list the rest.

### Analysed: the FunGeST 58-line patient-derived pleural mesothelioma cohort

Open expression (Zenodo 20628841), open per-line genotype and scores (Zenodo 15065200), and open
IC50/AUC for 21 drugs × 48 lines (figshare 60748929), all joining on the same `MPM_xx` IDs. This is
the only mesothelioma resource where all three layers are open and joinable.

**It independently replicates the central negative finding of Q1b, in real mesothelioma, using the
authors' own published YAP/TAZ target score** (`q4_fungest_pm_panel_by_genotype.tsv`):

| Group | n | YAP/TAZ score, altered | wild type | Cohen's d [95% CI] | p |
|---|---:|---:|---:|---|---:|
| NF2 mutated | 38 | 11.67 | 11.18 | **+0.74 [+0.19, +1.37]** | 0.015 |
| NF2_Hippo_core altered | 42 | 11.67 | 11.07 | **+0.93 [+0.33, +1.68]** | 0.0042 |
| LATS2 mutated | 9 | 12.01 | 11.41 | **+0.90 [+0.26, +1.60]** | 0.017 |
| **LATS2 mutated AND NF2 wild type** | **3** | **11.60** | **11.50** | **+0.14 [−0.85, +1.16]** | **0.82** |
| BAP1 mutated | 33 | 11.30 | 11.77 | −0.71 [−1.38, −0.18] | 0.0096 |

Same pattern as DepMap, in a different assay, in patient-derived mesothelioma lines, measured on
transcriptional output rather than genetic dependency: **NF2 loss raises YAP/TAZ output; LATS2 loss
raises it only when NF2 is also hit; LATS2 loss with intact NF2 (n=3) does not.** The n=3 is tiny and
I am not claiming a precise effect — but it is the third independent line of evidence pointing the
same way, and none point the other.

Also from this panel, with 21 drugs and no multiplicity correction so treat as hypothesis-generating:
**BAP1-mutant lines are less sensitive to pemetrexed** (AUC d +0.94 [+0.37, +1.81], p=0.0015; IC50
d +0.68, p=0.020) and to cisplatin-pemetrexed (AUC d +0.91, p=0.0038), but not to cisplatin alone
(d +0.05, p=0.83). The effect is on the antifolate, not the platinum.

### Listed, not analysed

| Resource | Type | Accession | n | Expression | Drug response | Access |
|---|---|---|---|---|---|---|
| **Sanger/Cambridge PM organoid biobank** | organoid + primary line | bioRxiv 10.64898/2026.11.16.766984; EGAD00001009641/2; CMP SIDM02272–97 | 26 organoids + 21 lines; 36 in screen | yes | **106 compounds, IC50 + AUC; CRISPR on 23 models** | **controlled; organoid data not yet released** |
| NCI PDMR mesothelioma | PDX + PDC | S-CMO4564, S-CMO5490, S-CMO5413, S-CMO4355, S-CMO4703 | 3 PDX + 2 PDC | yes, RNA-seq | only via ROADMAPS | open |
| NCI ROADMAPS | PDX in vivo | [roadmaps.xlsx](https://dctd.cancer.gov/data-tools-biospecimens/roadmaps.xlsx), 98 KB | mesothelioma = 4 rows, all model 941425-263T | no | carboplatin **Y**; temozolomide, everolimus, trametinib **N** | open |
| Offin DPM PDX library (MSK) | PDX | E-MTAB-11783 | 22 in paper, 14 deposited; 15 E / 5 B / 2 S | FASTQ only | no | open |
| **E-MTAB-16765 GEMM** | GEMM | BioStudies, ERP190884, `dds.rds` ~24 MB | 26 tumours: 12 Bap1;Cdkn2a;Nf2, 8 Cdkn2a;Nf2;Trp53, 6 Cdkn2a;Nf2 | yes, DESeq2 object | no | **open — the best genotype-resemblance set** |
| GSE145022, GSE131942, GSE192660, GSE222376, GSE232512 | GEMM | GEO | 41 / 8 / 8 / 21 / 167 | yes | mostly no | open |
| GSE309804 | PDX | GEO | 2 DPM PDX + cell lines | yes | TROP-2 ADC vs vehicle | open |
| Cell Model Passports / GDSC2 | cell-line screen | cellmodelpassports.sanger.ac.uk | 87 mesothelioma models; 21 with GDSC2 | 23 lines | 21 lines × 286 drugs | open |

**No mouse mesothelioma model driven by Lats1/Lats2 loss with intact Nf2 exists** — GEO, SRA and
BioProject searches were all negative. The nearest proxy is GSE291871 (mouse ovarian surface
epithelium, Lats1/2 KO, n=3 vs 3), which is mesothelium-derived but not mesothelioma. The
E-MTAB-16765 triple/double GEMM set is the single best unexploited resource here and would take a
day: it is the only public data with Bap1;Cdkn2a;Nf2 and Cdkn2a;Nf2 side by side with real n.

---

## What this cannot establish

- **Cell-line dependency is not drug response, and neither is a patient's tumour.** CRISPR knockout
  removes a protein completely; a drug occupies a pocket for part of a dosing interval. Every effect
  size in Q1 is a statement about engineered gene loss in cultured cells.
- **The patient's configuration has no model.** Zero of 1,178 DepMap lines carry all four features.
  The 24 LATS-altered-NF2-intact lines are a genotype group, not a disease model, and only one is
  mesothelioma.
- **The negative LATS result is a null, not a proof of no effect.** n=24 pan-cancer and n=3 in
  FunGeST. The CIs exclude an effect as large as NF2 loss produces; they do not exclude a small one.
  Single-gene CRISPR also cannot see a dependency that requires knocking out several TEADs at once.
- **The signature scoring failed its own null test.** I cannot say from this RNA whether the tumour
  has high or low YAP/TEAD transcriptional output. That is the one determinant the literature
  actually supports, and this assay cannot deliver it. Spatial or a non-capture library on the same
  block would.
- **MTAP genomic deletion is not the same as intratumoral MTA accumulation**, which is what the drug
  class depends on. Barekatain 2021 showed MTAP-deleted primary glioblastoma do not accumulate MTA
  in vivo because MTAP-expressing stroma clears it. Nothing in this analysis measures MTA.
- **One of the two mesothelioma lines in the only published MTA-cooperative panel is a
  non-responder** despite homozygous MTAP deletion. Genotype sets the window, not the outcome.
- **No MTA-cooperative PRMT5 inhibitor and no TEAD inhibitor is in any public cell-line screen.**
  Everything in Q1d about those classes is proxy or a single published supplementary table.
- **The GSE262853 sensitivity labels could not be verified from the deposited data**, and two of its
  six cell lines do not match their stated parentals.
- **Two determinant-table claims are second-hand and flagged as such**: the BMS-986504 mesothelioma
  ORR of 36% (review-sourced, primary abstract not retrievable) and the MiST2 MTAP post hoc analysis
  (no primary publication found).
- Nothing here bears on trial eligibility, and nothing here is a treatment recommendation.

## What would move this

1. **E-MTAB-16765** — 26 GEMM tumours across three Hippo/BAP1 genotypes, ready as a DESeq2 object.
   Direct test of whether the patient's transcriptome sits nearer the Bap1;Cdkn2a;Nf2 or the
   Cdkn2a;Nf2 pole, on mouse data free of the capture-assay confound.
2. **The Sanger/Cambridge PM organoid biobank** — 106 compounds × 36 mesothelioma models with
   BAP1-stratified responses. Registered, not yet released; worth an email to the authors.
3. **A non-capture library on the existing block.** Every percentile this project has produced about
   this tumour's YAP/TEAD output inherits the panel-bias problem, and the null test above says the
   inheritance is fatal, not cosmetic.
4. **Re-run the null test on the earlier Hippo results.** The 98.2nd-percentile TEAD score in
   `notes/hippo-yap-results-2026-12-05.md` has not been tested against size-matched random gene sets.
   Given what happened here, it should be before it is quoted again.
