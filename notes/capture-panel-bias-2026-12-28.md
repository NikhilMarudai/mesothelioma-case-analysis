# Capture-panel bias in the RNA table — December 28, 2026

**Genes on the Caris 720-gene capture panel are inflated about six-fold in this RNA profile. Raw TPM for any panel gene (CCND1, YAP1, NF2, BAP1, WT1, GATA3, ALK, EPCAM, CDKN2A, MTAP and about 700 others) must not be compared with public cohorts or quoted as "high".**

## Evidence

Gene list: `references/caris-panel/caris_720_genes.txt` (735 symbols), taken from `720Gene_allCovered.rmExcl.V1.4.bed` inside Caris's `Caris_Hybrid_WES_720Gene_bed_20230224.zip` (SHA-256 verified; on Spark at `~/data/mesothelioma/caris-update/bed/`).

Over 17,712 genes shared with the 3,041-tumour TCGA reference, renormalised within that set:

| | Patient (Salmon re-quantification) | Patient (vendor table) | TCGA tumours |
|---|---|---|---|
| Share of TPM in panel genes (n=707) | 37.8% | 38.8% | median 4.8%, maximum 9.7% |
| Median log2(patient / TCGA median), panel genes | +2.65 | +2.74 | — |
| Same, cancer-list genes not on the panel (n=526) | +0.41 | +0.43 | — |
| Same, all other genes (n=16,479) | +0.29 | +0.27 | — |

Cancer genes that are not on the panel are not elevated, so the effect follows the panel, not cancer biology. It is present in a re-quantification from raw reads, so it is in the library, not the vendor's software. This supports the reading that the RNA and DNA share one bait set with boosted panel genes.

## Consequences for earlier results

- **CCND1 at 18,580 TPM, YAP1 at 174, NF2 at 620, BAP1 at 590, ALK at 89, GATA3 at 447:** all panel genes; not interpretable as raw values. CCND1 is also copy-neutral.
- **Off-panel markers are unaffected by this bias:** MSLN, CALB2, KRT5, KRT7, VIM, CLDN4, LATS1, LATS2, TEAD1, AMOTL2, CCN1/CCN2, SSTR2, GFAP, MBP. EPCAM is on the panel, so its low value (3 TPM) is, if anything, an overestimate.
- **Hippo signatures:** 16 of 249 positive and 12 of 233 negative Calvet effectors, and 1 of 22 Wang22 genes, are on the panel. The overlap is small and roughly balanced, so the scores are not materially driven by it; a rerun excluding panel genes would confirm this.
- **Cross-cohort maps:** `notes/capture-robust-map-2026-12-28.md` shows that removing assay-affected genes brings the nearest neighbours to 15 of 15 mesothelioma while the sample stays an outlier.

## Not established

The six-fold figure is a median against TCGA medians and mixes panel boost with real biology for individual genes. The panel boost is not a single constant and should not be "divided out" gene by gene.

## Replication in a second Caris patient

An openly released Caris RNA sample from another patient (stage IV pancreatic cancer, case TN25-112103; https://github.com/popvax/yash, files SHA-256 verified against that repository's catalog) was quantified with the same Salmon/GENCODE v23 pipeline on Spark (`~/data/open-patients/popvax-yash-TN25-112103/`). Table: `results/requant/panel_share_two_caris_patients.tsv`.

| | This case (TN26) | Open pancreatic case (TN25) | TCGA |
|---|---|---|---|
| Share of TPM in panel genes | 37.7% | 35.3% | median 4.8%, max 9.7% |
| Median log2 vs TCGA median, panel genes | +2.65 | +3.18 | — |
| Same, off-panel genes | +0.29 | +0.87 | — |
| Library | reverse-stranded, 23.2 M pairs, 80% mapped | reverse-stranded, 9.1 M pairs, 67% mapped | — |

The panel inflation is a property of the assay, not of this tumour. Per-gene elevations over TCGA correlate between the two patients (Spearman 0.76 on panel genes, 0.70 off-panel), so the second sample can serve as an empirical same-assay reference of known tumour type. It is one sample of a different cancer, a lower-depth library, and carries no stated licence: local analysis only, no redistribution.
