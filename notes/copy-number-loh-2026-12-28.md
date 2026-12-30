# Copy number and loss of heterozygosity — December 28, 2026

**The July brain tumour has lost heterozygosity across most of its genome, and two independent assays agree on it. On that background, the BAP1, LATS1 and RASA1 truncating variants each sit at the allele fraction expected for a clonal mutation with no intact second copy. This is tumour-only evidence without a matched normal; it describes the genome and does not assign a lineage.**

Research notes, not a diagnosis or a treatment recommendation.

## Sources

| Source | What it is | Where |
|---|---|---|
| BWH OncoScan microarray, specimen 26BWL-310DC00033, block BC26-018231 A1, 80% tumour, signed Dec 2–3 2026 | SNP array, hg19, reports changes ≥3 Mb | Drive file `1gG9O-KehQYjqMbMHDXepfpl6jHYrr5Hi` (read Dec 28; previously listed as pending in `catalog/missing-data.tsv`) |
| Caris copy-number segments `CASE.cns.segmetrics.call` | Exome-derived segments, hg38, 148 segments | Spark `~/data/mesothelioma/caris-update/`, SHA-256 verified against the family manifest |
| Caris all-genes VCF `CASE.all.vcf` | 321,316 records, tumour-only | same |

## What the microarray reports

The laboratory's own interpretation: complex aneuploidy with widespread copy-number change and copy-neutral LOH "of large regions in almost every chromosome", "consistent with a poorly differentiated carcinoma but none of the individual clonal aberrations are diagnostically specific."

- Whole-chromosome or whole-arm copy-neutral LOH: 2, 3q, 7p, 7q (proximal), 8 (most), 9 (most), 10q, 11, 12, 15, 16, 17q, 19p (part), 20, 21, 22q (33.7–46.9 Mb only).
- Losses: 1p, 3p, 4, 5q (parts), 6q, 7q distal (49.8 Mb), 8p, 9p (including 8.3 Mb over CDKN2A/CDKN2B), 10p, 13, 17p (21.8 Mb, includes TP53), Y.
- Gains: 5p, 6p, 14, parts of 5q, 7p, 9p, 19.
- Not listed as altered: 18.

## Independent check from the Caris exome

Share of heterozygous single-base variants (depth ≥60, allele fraction 0.12–0.88) that are balanced (0.42–0.58), per chromosome:

| Lowest | | Highest | |
|---|---|---|---|
| chr13 | 2% | chr18 | 60% |
| chr4 | 3% | chr6 | 47% |
| chr15 | 3% | chr14 | 41% |
| chr9 | 6% | chr5 | 36% |

Chromosome 18 keeps its heterozygosity and chromosomes 4, 13, 15 and 9 have almost none, matching the array. Chromosomes 6 and 14, where the array reports gains rather than LOH, sit in between. No population-frequency annotation is present in the VCF, so this uses all variants and is a coarse check, not a segmentation.

Caris segments agree at the loci that matter: an 8.1 Mb deep loss at 9p21 over CDKN2A/CDKN2B/MTAP; single-copy-level log ratios on 3p (−0.42), 6q (−0.56) and 13 (−0.54); 22q over NF2 near neutral (+0.08); CCND1 on 11q neutral (+0.04).

**Do not use the integer `cn` column in the Caris segment file.** It calls a 50 Mb stretch of distal 7q and the whole X chromosome as zero copies. Read the log ratios.

## Allele state of the genes of interest

| Gene | Variant | Allele fraction (depth) | Chromosome state | Reading |
|---|---|---|---|---|
| BAP1 | p.R57fs | 0.54 (2,701) | 3p loss | Consistent with no intact copy |
| LATS1 | p.N127fs | 0.56 (87) | 6q loss | Consistent with no intact copy; low depth |
| RASA1 | p.S250fs | 0.54 (245) | 5q loss segment | Consistent with no intact copy |
| LATS2 | p.G960R | 0.68 (216) | monosomy 13 | Single remaining copy carries it; germline versus somatic unresolved; function unknown |
| APC | p.S2577* | 0.40 (2,384) | 5q | Lower fraction; state unclear |
| NF2 | none protein-altering above noise | — | 22q neutral, outside the LOH segment | No DNA-level NF2 hit found; structural loss not excluded by exome |
| TP53 | no protein-altering variant above noise (P72R polymorphism only) | — | 17p loss | One copy lost, no mutation seen on the other |
| SETDB1 | only 1–6% calls | — | 1q | No clonal variant |
| CCND1 | — | — | copy neutral | High RNA is not explained by amplification |

At 70–80% tumour content a clonal mutation on a single remaining copy is expected at roughly 0.54–0.67, which is where BAP1, LATS1, RASA1 and LATS2 fall.

## What this changes

- `catalog/missing-data.tsv` listed the OncoScan as unlocated. It is located and read.
- The earlier notes treated the LATS1 truncation as an unvalidated lead of unknown zygosity. The allele fraction on a 6q-loss background makes loss of both functional copies the simplest reading. This strengthens the upstream-Hippo hypothesis at the DNA level; it still says nothing about protein, pathway activity or drug response.
- NF2 shows no DNA-level alteration by exome or array.
- 17p loss including TP53 is new relative to the Caris summary.
- The array laboratory reads the pattern as consistent with poorly differentiated carcinoma and non-specific. Whether genome-wide LOH of this extent is more typical of any one lineage has not been tested here; a comparison against TCGA allele-specific copy number by tumour type would answer it.

## What this cannot establish

- No matched normal: germline and somatic variants cannot be separated, and purity and ploidy are not modelled.
- Both assays are on the same July brain specimen (different blocks); neither is an independent tumour site.
- Allele-fraction arguments assume the stated tumour content and clonal variants.
- Nothing here predicts response to any drug or bears on trial eligibility.

## Addendum, December 29: 9p21 checked in the raw tumour DNA reads

Read depth was counted directly from the Caris exome alignment (`samtools bedcov`, mapping quality ≥ 20) over every capture target on chromosome 9, and allele fractions were taken from the all-genes VCF (depth ≥ 30). Tables: `results/cdkn2a-check/`.

- **The 8 Mb segment (chr9:21.38–29.49 Mb) is homozygously deleted in the tumour.** Nine ordinary exome genes inside it (ELAVL2, IZUMO3, CAAP1, PLAA, IFT74, LRRC19, EQTN, C9orf72, DMRTA1) sit at 13–40% of the two-copy depth on 9q (median about 20%). Of 37 non-homozygous variants in the segment, 32 are allele-balanced (0.35–0.65), against 3 of 32, 10 of 224 and 19 of 402 in the flanking LOH regions. Low depth with balanced alleles is what normal-cell DNA alone looks like: the tumour contributes nothing, and the residue implies about 80% tumour. A single-copy loss would give about 60% depth with skewed alleles.
- **MTAP** (deep-sequenced panel gene): median depth 199, about 17% of the median for panel genes on 9q (1,139); its heterozygous variants are balanced. Consistent with homozygous deletion.
- **CDKN2A itself is not independently confirmed by this check.** Its two heterozygous variants are balanced (0.53 at depth 652; 0.56 at depth 209), which rules out a single-copy loss in the tumour. But its depth (median 1,850) is as high as an ordinary two-copy panel gene, and per-gene panel depth varies 17-fold (259 to 4,452 on 9q), so without a normal baseline zero copies and two copies cannot be told apart from depth. Caris, which has a reference baseline, calls it deleted; it is flanked on both sides by deleted genes; p16 protein is lost.
- **Not explained:** why the Brigham array writes the region as x1–2 and why the Genexus panel reports no copy-number variant.

## Addendum 2, December 29: IGV-style read view of 9p

A browser-style page replaces the earlier scatter plot: `results/cdkn2a-check/chr9p_igv_view.html` (static copy `chr9p_igv_view.png`), built by `analysis/chr9p_reads_extract.py` (run beside the BAM) and `analysis/plot_chr9p_igv.py`.

- Read windows (600 bp, mapping quality ≥ 20, both mates counted) were chosen by rule: in each region, the exon with a called heterozygous position whose depth and allele split were closest to the region median. Reads crossing the marked position: FREM1 (left flank) 266, split 140/126; DCTN3 (right flank) 198, split 165/33; IZUMO3 (deleted segment) 86, split 54/32. IZUMO3 is one of the deeper exons in its segment.
- Region medians, ordinary exons, relative to 14.5–21.0 Mb: deleted segment 22%, right flank 99%. Evenly split positions (35–65%): left 92 of 113, deleted 27 of 28, right 16 of 381 (median split 82/18).
- The right flank's split fits a one-copy loss at about 80% tumour; its depth fits loss with duplication of the remaining copy (which would split 90/10 at 80%). The array calls 9p a mixture of the two states. Not resolved from exon depth without a matched normal.
- Deep-sequenced genes against the 9q median for such genes (range across 19 genes 20–352%): MTAP 16%, TEK 15%, CDKN2B 67%, CDKN2A 146%. At one CDKN2A heterozygous position: 1,057 reads, split 565/492.

## Addendum 3, December 30: CDKN2A checked with off-target reads, and what Caris's own file says

**Caris's segment file** (`CASE.cns.segmetrics.call`, October release) holds one segment for chr9:21.38–29.49 Mb: 465 probes, mean depth 54, copy number 0. CDKN2A and MTAP are listed inside that one segment. The file gives no separate value for CDKN2A, so Caris's "deleted" for CDKN2A in this file is the segment's call, not a gene-level measurement. The same file calls 14.5–21.0 Mb three copies and 29.5–40.8 Mb two copies with loss of heterozygosity (one parental copy lost, the other doubled).

**No other tumour DNA from this assay is openly available** (the open Caris patients are RNA only), so CDKN2A's usual depth relative to other deep-sequenced genes could not be read from other samples.

**Off-target reads** (`analysis/chr9p_offtarget_depth.py`; tables `results/cdkn2a-check/offtarget_25kb_pad2k.tsv`, `offtarget_250kb.tsv`). Reads landing more than 2 kb from any capture target are not pulled down by a probe, so their density follows copy number without the per-gene capture bias. Counted in 25 kb bins, mapping quality ≥ 20, duplicates removed:

| Region | Bins | Median reads per kb | Middle half of bins |
|---|---|---|---|
| Left flank, 14.5–21.0 Mb | 224 | 4.12 | 2.28–7.82 |
| Deleted segment, 22.05–29.4 Mb | 281 | 0.88 | 0.49–1.40 |
| Right flank, 29.5–40 Mb | 337 | 3.52 | 1.68–6.85 |
| The two bins spanning the CDKN2A gene, 21.95–22.00 Mb | 2 | 0.99 and 1.07 | 36 reads in 34.9 kb |

The CDKN2A bins sit at the 5th–7th percentile of left-flank bins and the 57th–61st percentile of deleted-segment bins. The deleted segment's median is 21% of the left flank's, the same ratio the on-target exons give (22%). Limits: two bins and 36 reads; off-target density is spiky (the next bin, over CDKN2B, holds 163 reads; one bin at 21.675 Mb holds 928); about 1 in 16 two-copy bins is as low as the CDKN2A bins.

Reading: the DNA around CDKN2A's exons is at the deleted level. The 1,000-plus on-target reads at its exons are then what dense probe coverage recovers from the normal-cell DNA alone, which would put its two-copy depth near 5,000, above every deep-sequenced gene measured on 9q (highest 4,452).

## Addendum 4, December 30: further checks on CDKN2A

- **Matched genes** (`analysis/chr9_panel_gene_offtarget.py`, `results/cdkn2a-check/panel_gene_offtarget.tsv`). Off-target reads around each of the 32 deep-sequenced genes on chromosome 9, in 2 kb sub-bins more than 1 kb from any target. Share of sub-bins with no read: CDKN2B 73%, CDKN2A 71%, TEK 64% (TEK is inside the deleted segment); the other 29 genes 0–51%. Mean reads per sub-bin after dropping the top tenth: CDKN2A 0.53, TEK 0.59, CDKN2B 0.67; others 1.08–7.73. MTAP does not come out low on this measure (35% empty); its window holds read clusters at fixed spots (for example 208 reads in one 2 kb bin, 41 at one 200 bp position) that look like capture probes not listed in the target file, probably the vendor's SNP backbone. Away from those spots its introns hold 2–8 reads per 2 kb.
- **Is a two-copy depth near 5,000 plausible for CDKN2A?** Across 680 deep-sequenced genes genome-wide (`panel_gene_depth_genomewide.json`), median depth is 772, the 95th percentile 4,093, the maximum 6,525. TP53 reads 3,316, NF2 3,294, BAP1 3,989, MYC 4,035, CCND1 4,076. CDKN2A reads 1,136; if only normal-cell DNA remains (20–30% of the sample), its two-copy depth would be 3,800–5,700, in the range of those genes. Caris's probe design for CDKN2A was not seen.
- **RNA.** CDKN2A is 22.6 TPM in this tumour against 387 and 168 in the two tumours of known type on the same assay; among deep-sequenced genes within each sample it ranks at the 28th percentile here and the 74th and 60th there. MTAP: 5.5 against 67 and 63. CDKN2A expression varies widely between tumours for biological reasons, and there are two comparison tumours.
- **Allele split.** 565 / 492 at depth 1,057 rules out a single tumour copy. Two tumour copies with both parental versions would require both parental chromosomes to have kept CDKN2A while each lost its neighbours: 21.0–21.4 Mb is one-copy with loss of heterozygosity, MTAP at 21.8 Mb and the exons from 22.4 Mb are at the deleted level, and 29.5–40.8 Mb has lost one parental version.
- **Breakpoint reads.** No cluster of read pairs or split reads joining the two edges of the deletion was found; an exome rarely captures breakpoints.
- **Still unexplained:** the Brigham array's one-to-two-copy notation and the Brigham panel's "no copy-number variant".
