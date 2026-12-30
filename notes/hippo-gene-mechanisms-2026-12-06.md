# Hippo–YAP: what drives the bulk-RNA signal?

> **Read with caution (December 28, 2026).** Single-gene TPM values and cohort percentiles in this note predate the discovery of the capture-panel bias and the random-gene-set scatter on this sample; treat them as descriptive only. LATS1 p.N127fs is now known to sit on a 6q-loss background with no intact copy. See [the case report](case-report-2026-12-28.md).

**Later December 6 update:** [Normal cerebellum scoring is now complete](normal-cerebellum-results-2026-12-06.md). The case exceeds all selected normal bulk samples in both cerebellar categories. CTGF/CYR61 are high versus normal brain despite their lower tumor-reference ranks; GFAP/RBFOX3 show the reverse. This adds reference context, not cell-source assignment. Original gene-audit results below are unchanged; statements that no normal-brain comparison was run describe the earlier checkpoint.

Research checkpoint, December 6, 2026. July 13 brain specimen, CASE. This is pretreatment RNA, not a measurement of December disease. Diagnosis remains disputed across clinical reports. All computations here used the existing expression export locally; no FASTQs, cloud jobs, Yuga Bio resources, classifier or deconvolution were used.

## What changed in our understanding

The broad TEAD signature remains unusual, but the smaller Wang22 score is concentrated in a five-gene cluster: **RBMS3, DOCK5, AXL, PTPN14 and ASAP1**. The broad signature also rises through **low expression of negative effectors**, not just high expression of positive effectors. Neither pattern assigns the activity to malignant cells.

The most useful working hypothesis is a heterogeneous program involving transcriptional output, adhesion/cytoskeletal regulation and feedback, with an unresolved contribution from brain and other nonmalignant cells. This is a hypothesis to distinguish from cell mixture and assay effects, not a demonstrated molecular dependency. Some components of the proposed network point in opposite directions.

| Score and stress test | TCGA MESO, n=87 | MESOMICS, n=109 |
|---|---:|---:|
| Original broad TEAD482 | 94.3rd percentile | 96.3rd percentile |
| Remove its five largest positive contributions | 93.1 | 95.4 |
| Remove its ten largest positive contributions | 87.4 | 94.5 |
| Original Wang22 | Above all 87 | 88.1 |
| Remove RBMS3, DOCK5, AXL, PTPN14, ASAP1 | 70.1 | 22.0 |
| Remove its ten largest positive contributions | 16.1 | 2.8 |

Feature removal was selected using the case and is an intentionally adversarial descriptive stress test. It creates a new, unvalidated signature. It does not invalidate the original signature, provide a p-value, or simulate drug treatment. Each shortened signature was rescored in both patient and reference samples. The five leading Wang genes are identical across cohorts; their ordering differs. The broad-score leading genes differ by cohort.

Leaving out one gene at a time gives broad-score ranks of 94.3 throughout TCGA and 96.3–97.2 in MESOMICS. Wang22 remains above all TCGA samples but spans 72.5–94.5 in MESOMICS. The original conclusion that no single gene explains the TCGA result remains true; the new result shows that a small cluster matters considerably.

![Gene contributions](../results/gene-audit/gene_contributions.png)

## How the attribution works

For Wang22, each gene contributes its reference-standardized log2(TPM+1) value divided by 22. Standardization is fitted separately in each reference, excluding the case. Large contributions can reflect high case expression, a low reference mean, a small reference standard deviation, or all three. They are not measures of biochemical importance.

For TEAD482, rank all 482 genes within each sample using average ranks for ties and divide ranks by 482. The score is mean rank of 249 positive effectors minus mean rank of 233 negative effectors. Gene contribution to the case-minus-reference-mean difference is its signed weight times its rank difference. Contributions sum exactly to **0.075379 in TCGA** and **0.093113 in MESOMICS**. The case's absolute score is 0.139812 in both comparisons.

The two rank-set averages are mathematically coupled: the sum of all ranks is fixed. Their shifts must not be counted as independent activation and repression evidence. Absolute per-gene expression percentiles provide a separate descriptive check. In particular, FAM89B, MARCKSL1 and CTSK are below every reference sample in both cohorts, not merely relatively low within the case.

The score also equals the probability that a randomly selected positive-set gene exceeds a randomly selected negative-set gene, counting ties as half, minus 0.5. An independent implementation of that identity reproduced the result. This explains why a positive contribution bar can represent a **low negative-set gene**. It does not establish that TEAD directly repressed that gene in these cells.

## Mechanistic reading of the main genes

All cell-source suggestions below are hypotheses to test against reference cells and pathology. No atlas-based localization was computed. The Wang22 membership is supported by the original study's curation using binding, perturbation and cell-line evidence across several contexts; this does not establish the same regulatory relationship in this patient. [Wang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6326181/)

| Gene(s) | Observed expression | Function and interpretation | Discriminating measurement |
|---|---|---|---|
| YAP1 / WWTR1 (TAZ) | 173.49 / 255.09 TPM; high in both comparisons | Transcriptional coactivators. RNA availability is compatible with activity but does not measure nuclear localization, TEAD binding or dependence. | Tumor-localized nuclear YAP/TAZ; target suppression after TEAD perturbation. |
| RBMS3 | 167.87 TPM; above both reference sets; largest Wang contribution | RNA-binding/posttranscriptional regulation. A TNBC study connects it to PRRX1 mRNA stabilization and EMT; another finds a metastasis-suppressive RBMS3–TXNIP axis. Context is decisive; neither study identifies its direction here. [EMT study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9421946/), [RNA-stability study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12978252/) | Localize RBMS3; inspect PRRX1/TXNIP and experimentally distinguish target stabilization from a correlated state. No RBMS3-directed therapy inference. |
| DOCK5 | 163.55 TPM; above both | A Rac guanine-nucleotide exchange factor associated with focal adhesions. Perturbation studies in drug-resistant TNBC connect DOCK5 to YAP/TAZ localization. This is an experimentally motivated adhesion-to-TEAD hypothesis, extrapolated from another cancer. [Study](https://academic.oup.com/molecular-omics/article/21/5/390/8382852) | Tumor localization, Rac activity, focal adhesions, nuclear YAP/TAZ and response to controlled pathway perturbation. |
| AXL | 564.97 TPM; above both | Receptor tyrosine kinase; demonstrated mediator of YAP-associated oncogenic behavior in liver-cancer models. High RNA does not show receptor phosphorylation or prove AXL is upstream versus downstream here. [Study](https://www.nature.com/articles/onc2010504) | AXL protein/phosphorylation in tumor; GAS6 availability and perturbation effects on TEAD targets and viability. |
| PTPN14 | 98.64 TPM; above both | YAP-binding negative regulator that can promote cytoplasmic retention. High expression may reflect a restraining/feedback response, ineffective protein, or another cell population. It is not evidence that PTPN14 activates YAP. [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3628344/) | Protein integrity/localization, YAP interaction and cell-specific expression. |
| ASAP1 | 171.44 TPM; above both | ARF GTPase-activating protein involved in adhesion and membrane/cytoskeletal regulation. In fusion-negative rhabdomyosarcoma, loss of ASAP1 prevented TAZ inactivation during MEK-inhibitor-induced differentiation. Thus inhibition cannot be assumed to suppress TAZ in this case. [Study](https://pubmed.ncbi.nlm.nih.gov/39495123/) | Establish direction in patient-derived cells before choosing an intervention; follow TAZ phosphorylation, location and differentiation. |
| ANKRD1 | 137.33 TPM; 97.7 / 95.4 percentiles | A YAP-associated transcriptional readout, but also experimentally implicated in fibroblast activation. Concordant elevation supports a real program while remaining ambiguous about its cell source. [YAP enhancer study](https://pmc.ncbi.nlm.nih.gov/articles/pmid/26295846/), [fibroblast study](https://www.nature.com/articles/s41467-024-45308-w) | Co-localize with tumor and fibroblast markers; compare its response with CTGF/CYR61 under perturbation. |
| MYOF | 313.99 TPM; above both | Myoferlin participates in membrane trafficking; breast-cancer experiments connect it to EGFR degradation after receptor internalization. A trafficking-associated program is plausible, but high MYOF does not establish EGFR dependence. [Study](https://cancerres.aacrjournals.org/content/canres/73/17/5438.full.pdf) | Receptor protein abundance, localization and turnover; cell-type expression. |
| CRIM1 | 391.45 TPM; 100 / 97.2 percentiles | Transmembrane regulator of BMP processing/presentation. Experiments show binding can retain BMP precursors and reduce mature BMP secretion. High CRIM1 therefore does not directly mean high BMP signaling. [Study](https://www.jbc.org/article/S0021925820837314/pdf) | BMP ligands and receptor/SMAD activation, with cellular localization. |
| CTGF / CYR61 (CCN2 / CCN1) | 63.95 / 51.39 TPM; MESOMICS percentiles 7.3 / 2.8 | Matricellular outputs frequently used to read YAP/TEAD activity. Their low relative expression is substantive discordance with a uniform canonical-output model. It could reflect state, compartment, reference composition or assay differences; it does not by itself exclude TEAD activity. [YAP/TEAD perturbation study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6945057/) | Assess target coexpression within the same cell state; compare before/after TEAD perturbation rather than imposing one marker threshold. |
| AMOTL2 / LATS2 | 69.15 / 18.69 TPM; MESOMICS percentiles 28.4 / 35.8 | Both can participate in YAP-induced negative feedback. Expression and inhibitory protein function are different quantities. [Feedback study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4650621/) | Protein, phosphorylation and allele/function context, alongside nuclear YAP. |
| NUAK2 | 1.52 TPM; 8.0 / 1.8 percentiles | Positive feedback to YAP/TAZ through cytoskeletal regulation has been demonstrated in cancer models. Low expression weakens a NUAK2-dependent version of the hypothesis, without excluding other routes to TEAD activity. [Study](https://www.nature.com/articles/s41467-018-07394-5) | Verify protein and whether manipulating the cytoskeleton changes YAP/TAZ without NUAK2 involvement. |
| CCDC80 | 16.24 TPM; 1.1 / 0.9 percentiles | Secreted protein with experimentally context-dependent effects on differentiation/Wnt-related transcription in adipocyte models. Its low abundance opposes Wang22; it is not enough to infer Wnt activation or loss of a particular stromal population. [Study](https://pubmed.ncbi.nlm.nih.gov/19141617/) | Reference cell-state specificity, secretion and other Wnt outputs before interpreting direction. |

Percentile pairs throughout are TCGA / MESOMICS. “Above both” means above these finite mesothelioma reference sets, not every cancer or normal tissue. RBMS3 and DOCK5 are not included in TEAD482; the two signature designs therefore emphasize different aspects of the expression profile.

## Additional genes revealed by the broad-score audit

| Gene(s) | Why it matters mathematically | Mechanistic implication and limits |
|---|---|---|
| FAM89B / LRAP25 | 3.44 TPM; low negative effector, strongest TCGA contribution | LRAP25 experimentally couples MRCK to LIMK1 and actin dynamics. Low FAM89B alongside high DOCK5 argues against calling every actin-regulatory route elevated. Protein phosphorylation and spatial organization matter. [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4175338/) |
| MARCKSL1 | 3.89 TPM; low negative effector in both cohorts | Phosphorylation-dependent actin bundling and migration effects have been demonstrated in neuronal and cancer models. Its low RNA is not a generic sign of increased motility. [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3421996/) |
| CTSK | 3.69 TPM; low negative effector in both | Cathepsin K is a collagenolytic protease with demonstrated stromal-fibroblast contributions to carcinoma invasion. Reduced CTSK could report a different stromal state rather than TEAD repression. [Study](https://pubmed.ncbi.nlm.nih.gov/21146373/) |
| FANCA | 334.28 TPM; above both; leading MESOMICS contribution | DNA interstrand-crosslink repair component. High expression can accompany a replication/repair program; it does not establish repair proficiency, platinum resistance or PARP-inhibitor sensitivity. [Repair study](https://pubmed.ncbi.nlm.nih.gov/12571280/) |
| NFIB | 596.47 TPM; leading TCGA contribution | Experimental small-cell lung cancer models connect NFIB with chromatin accessibility and metastasis. This is a reason to inspect lineage/plasticity programs later, not evidence diagnosing this sample as small-cell lung cancer. [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5004630/) |
| SNCG, TMEM140, LXN, MGST2, ELN, TP53INP1, CYP1B1 | Low negative-set genes among leading contributions | Quantitative findings are retained. Their patient-specific regulatory direction and cell source remain unresolved; no therapeutic claim is assigned from their score membership. |
| TET2, KCNMA1, PIK3R1, ANKRD12; OLFML3 | High negative effectors or a low positive effector oppose the score | Counterevidence must remain in the interpretation. Neither negative-set membership nor a negative contribution identifies a tumor suppressor or a drug target. |

## Which cells could be contributing?

![Marker discordance](../results/gene-audit/lineage_markers.png)

**Brain:** GFAP is 98.24 TPM and RBFOX3 is 7.56 TPM, both above every mesothelioma reference; AQP4 and SLC1A3 are also comparatively high. Brigham reports GFAP/OLIG2-negative lesional cells in its reviewed brain block. Taken together, these support investigating entrained/reactive brain as a source. They do not establish a fraction, because the RNA and reviewed sections are not the same measured cells, and a mesothelioma reference is not a normal-brain atlas.

**Immune:** PTPRC is at the 100 / 99.1 percentiles and CD68 at 89.7 / 65.1, whereas CD3D/CD3E are low. The previous low average immune proxy must not be read as little total immune tissue. A myeloid-rich, T-cell-poor mixture is a hypothesis, with microglia versus recruited macrophages still unresolved. The existing six-gene panel cannot determine this.

**Stroma and tumor:** COL1A1, DCN and PDGFRA are relatively high in at least one cohort, while FAP and COL3A1 are low. PDGFRA is not sufficiently cell-specific for a fibroblast fraction. Published mesothelioma work identifies malignant fibroblast-like populations, so a fibroblast-shaped transcriptome cannot simply be subtracted as nonmalignant. [Primary study and GSE253973](https://pmc.ncbi.nlm.nih.gov/articles/PMC13247067/)

**Epithelial phenotype:** KRT8/18/19 are low relative to mesothelioma cohorts, but EPCAM is near the 61st–62nd percentiles. The aggregate epithelial proxy therefore hides internal differences as well. Low relative keratin RNA does not contradict a positive tumor cytokeratin stain or resolve origin.

A useful model is linear bulk expression B(g) ≈ sum over cell types c of w(c) × E(g,c), plus technical/model error. The weights depend on RNA contributed, cell abundance and assay capture; they are not automatically cell-count fractions. The same B(g) can arise from different combinations of weights and expression states. Log-expression cannot be linearly subtracted to remove a lineage. Gene deletion is a sensitivity analysis, not cell removal.

## Mechanism map and testable alternatives

```mermaid
flowchart TD
  A[Candidate upstream Hippo dysfunction: LATS and NF2 protein function] --> Y[Nuclear YAP and TAZ]
  D[Candidate adhesion route: DOCK5 and Rac] --> Y
  F[PTPN14 and LATS2 or AMOTL2 feedback] -->|can restrain| Y
  Y --> T[TEAD-dependent transcription]
  T --> O[Context-dependent outputs: ANKRD1 and AXL; CTGF and CYR61 discordant]
  R[RBMS3: posttranscriptional state regulation] --> S[Adhesion or differentiation state]
  S -. possible interaction .-> T
  C[Brain, myeloid, stromal and vascular contributions] --> B[Observed bulk expression]
  O --> B
  V[TEAD palmitoylation inhibition: VT3989] -->|proposed perturbation| T
```

Arrows summarize literature-based possibilities, not a reconstructed causal network in this patient. The original research LATS1 truncation/LATS2 variant remain unvalidated mechanistic leads. No documented YAP1 mutation is established by high YAP1 RNA.

| Hypothesis | Supporting observations | Tension / alternative | Most discriminating next evidence | Intervention logic if supported |
|---|---|---|---|---|
| Tumor-intrinsic TEAD activity | Broad score high in two cohorts; ANKRD1 and multiple Wang genes high | Classic outputs disagree; unknown cell origin and assay comparability | Tumor-localized nuclear YAP/TAZ plus target-program suppression under TEAD inhibition | TEAD perturbation is the direct test; measure viability separately from target engagement |
| Adhesion/cytoskeleton-associated state | DOCK5/ASAP1/MYOF high; relevant experimental literature | FAM89B/MARCKSL1 low; ASAP1 effect can reverse by context | Co-localization, Rac/adhesion state and perturbation-dependent YAP redistribution | Consider pathway perturbations only after establishing direction; no combination recommendation |
| Nonmalignant brain or stromal activity contributes | Brain markers and stromal-panel discordance; GFAP-negative lesional IHC | Malignant cells can acquire overlapping programs | Appropriate reference mixtures and tumor-localized spatial/protein readouts | A bulk score alone would be insufficient to select a tumor-directed target |
| Cell state / assay effects dominate the signature | Brain specimen versus pleural cohorts; unresolved chemistry; negative effectors contribute | Independent-cohort broad-score persistence | Cross-reference donor-held-out mixtures, residual diagnostics and eventually assay clarification | Resolve interpretation before treating score magnitude as dependency |
| Feedback rather than uniform pathway activation | PTPN14 high; LATS2/AMOTL2 context-dependent; NUAK2 low | RNA is not protein activity; several routes can coexist | Phosphorylation, localization and time-resolved response | A feedback inhibitor should not be targeted merely because its transcript is elevated |

VT3989 inhibits TEAD palmitoylation and has clinical activity in a phase 1/2 study; this supports the relevance of testing the node, not a response prediction from this patient's score. If viable, identity-verified tumor material becomes available, a useful functional design would separate early target-program suppression from later tumor-cell survival and compare both with nonmalignant-cell effects. This report does not establish trial eligibility or a treatment choice. [Primary trial](https://pubmed.ncbi.nlm.nih.gov/41111090/)

## Deconvolution: next design, not a completed analysis

**Preferred candidate:** BayesPrism with a donor-aware reference. Its official tutorial permits linear TPM when counts are unavailable. This allows feasibility work on our present matrix; it does not remove chemistry mismatch. Keep its count-likelihood assumptions and TPM-derived uncertainty visible. Do not round fractional NumReads into artificial raw counts. [Official tutorial](https://raw.githubusercontent.com/Danko-Lab/BayesPrism/main/tutorial_deconvolution.pdf), [method study](https://www.nature.com/articles/s43018-022-00356-3)

**Other named tools:** CytoTRACE 2 estimates differentiation potential from single-cell profiles; it does not decompose a bulk sample. CellTypist can annotate appropriate reference cells, not turn one bulk profile into cell fractions. Its label probabilities are not mixture weights. [CytoTRACE](https://cytotrace2.stanford.edu/), [CellTypist](https://github.com/Teichlab/celltypist)

Candidate reference inventory, checked at the publication/accession level only; no matrices downloaded or harmonized:

| Reference | Intended role | Compatibility risk to test |
|---|---|---|
| [GSE190597](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190597) | Pleural mesothelioma tumor and microenvironment states | Pleural site, malignant-state diversity, donor/treatment labels and cell-selection bias |
| [GSE253973](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253973) | Independent check on malignant fibroblast-like cells versus ordinary fibroblasts | Distinguish biopsies, nonmalignant pleura and organoids; do not let cultured cells define the whole mixture |
| [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) | Brain-metastasis microenvironment and a carcinoma alternative; includes 10 metastatic brain specimens in the GEO design | LUAD-specific tumor reference is not a diagnosis; verify recovery of glia and microglia |
| [BICCN adult human atlas](https://biccn.org/science/human-and-nhp-cell-atlas) | Broad normal brain classes, including neurons, astrocytes and oligodendroglial lineages | Single nucleus versus bulk whole-tissue RNA; brain region and reactive states; use compact aggregates after access review |

Start with broad classes: malignant alternatives, astrocytes/reactive glia, neurons, oligodendrocytes/OPCs, microglia/macrophages, lymphocytes, fibroblasts, endothelium and pericytes. Preserve an unexplained residual rather than forcing all expression into known labels. Avoid fine cell states unless donor-held-out validation supports them.

Before interpreting patient fractions: construct held-out-donor synthetic mixtures; test missing cell types, malignant-reference substitution, single-cell versus single-nucleus references and variable RNA contribution per cell. Inspect reconstruction residuals and gene-level fit, not just fractions summing to one. Compare a transparent nonnegative mixture baseline with BayesPrism. Repeat fits excluding the genes used to assess TEAD, to detect circular attribution. Use several plausible malignant references so the model cannot assume the disputed diagnosis. Bayesian uncertainty alone does not cover reference misspecification.

Do not subtract fitted brain expression and label the remainder a measured tumor transcriptome. Report a range of conditional reconstructions and whether the TEAD conclusion is stable across them. Tumor localization still benefits from independent pathology/spatial evidence.

## Reproducibility, limitations and next discussion

Run `.venv/bin/python analysis/audit_hippo_genes.py` from this workspace. It uses saved inputs only, writes into `results/gene-audit/`, and leaves the original Hippo outputs unchanged. It records input/script hashes and numerical validation in `manifest.json` and `validation.json`.

Outputs: [all contributions](../results/gene-audit/contributions.tsv), [gene measurements](../results/gene-audit/gene_evidence.tsv), [all removal sensitivities](../results/gene-audit/sensitivity.tsv), [rank-set components](../results/gene-audit/signature_components.tsv), [validation](../results/gene-audit/validation.json). Reference and case scores reproduced to numerical precision; donor uniqueness, full signature coverage, independent pairwise scoring, ties, extreme ordering and monotonic-transform invariance passed. Figures were visually inspected. The report's literature synthesis is human/agent authored; numerical tables are script-generated.

This phase changes interpretation, not the original expression matrix or its unknown library chemistry. Percentiles are not diagnostic probabilities, cell fractions or drug-response estimates. No current single-cell source assignment, normal-brain enrichment analysis, deconvolution, classifier or latent embedding is claimed.

For the next conversation, the productive question is: **does the five-gene cluster describe a tumor-cell adhesion/feedback state, or is it assembled across different cells?** The next computational milestone is reference feasibility and a coarse mixture pilot; the strongest independent localization evidence would come from pathology-linked protein/spatial assays.

Learning sequence: (1) reproduce one gene's contribution and distinguish a score from a mechanism; (2) trace activation and negative feedback around YAP/TAZ; (3) understand why bulk mixtures are underdetermined; (4) distinguish target engagement, dependency and clinical response.
