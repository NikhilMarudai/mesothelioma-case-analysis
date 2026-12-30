# What the library method does to this RNA, and how much of it can be undone — December 29, 2026

**No correction earned a new score for the patient.** Five families of correction were tested on tumours of known type, against rules written first. None brought both known tumours from the same Caris assay down to the level of an ordinary outside-laboratory sample. The mesothelioma map, the TEAD score and the other read-outs therefore stand exactly where the [December 28 note](assay-normalisation-2026-12-28.md) left them.

**The bias itself is now mostly describable.** About half of the Caris hybrid assay's gene-by-gene shift follows three ordinary properties of a gene: its length, its GC content and how strongly it is expressed. On top of that, the 720 panel genes read about 7 times too high. The rest is gene-specific and has no named cause yet.

**The capture kit matters far more than the fixation.** In 54 tumours sequenced three ways, capture alone moved 25% of genes more than two-fold. Fixation alone moved 2%.

**The older Caris samples are worth keeping.** They improved both hybrid controls, and did so better than 93% and 97% of random stand-ins from other laboratories. The gain is small: false signal fell from 45 to 42% and from 35 to 33%.

**Caris has already published part of the answer.** A Caris paper from 2025 includes a gene-by-gene conversion between TCGA and a Caris assay. It agrees with what I measured in open Caris samples (rank correlation 0.79), which is good independent support for the measured bias. It matches the *older* assay and has no panel boost, so it does not finish the job.

**The best lead is a curve fitted to each sample itself.** It needs no control samples and removed about half of the false signal in the two hybrid controls (48 to 25%, 40 to 20%). It missed two of its conditions, and I designed it after seeing early results, so it needs a fresh test.

Research analysis of one specimen. Not a diagnosis, a treatment recommendation or a predicted response.

## Words used here

- **PolyA RNA-seq**: the standard method, used for TCGA. It pulls out RNA by its polyA tail.
- **Capture**: probes fish out chosen genes. Caris, Tempus and BostonGene all do this, with different probes.
- **Extreme rate**: the share of 5,000 random gene sets that make a tumour look unusual for its own type. A perfect match gives about 10%. An ordinary polyA tumour from another laboratory gives **18%**, and that is the limit used here.
- **Hybrid controls**: two open tumours of known type, one pancreatic and one rectal, run on the patient's Caris assay.
- **Older Caris samples**: 11 open libraries on Caris's earlier assay, 8 thyroid and 3 prostate.

## The plan, written before running

Full rules, with dated additions: [`protocol.txt`](../results/platform-footprint/protocol.txt).

| Question | Pass rule | Result |
|---|---|---|
| 1. What does each platform change, and is it explainable? | named causes predict at least half the shift in unseen genes, and the same causes lead in an independent paired capture set | **partly**: 56%, but the other vendors differ |
| 2. Can the platform be recognised from expression? | tested on laboratories left out of training | **yes** |
| 3. Can same-kit pairs remove the shift? | error against the same tumour's polyA falls by a third, and the extreme rate reaches the limit | **just missed**: error fell 32.5% against 33.3% needed; the extreme rate passed (28 to 14%) |
| 4. Does a correction transfer to another kit? | error falls by a quarter in two of three outside sets, and rises in none | **no** |
| 5. Do older Caris samples help? | both hybrid controls improve, and beat 90% of random stand-ins | **yes, modestly** |
| 6. Do features chosen to be stable avoid the problem? | better on unseen sets, tumour type and NF2 signal kept | **two of four versions pass**, but not on the controls |
| 7. Is comparing capture with capture better? | both tests reach the limit | **no**: 46% and 31% |
| 8. May the patient be scored? | own rule passed, both controls at the limit, TEAD error at most 12 points with correlation 0.8 | **no method qualifies** |

## The model in plain units

> what we read = the tumour's biology + panel boost + length + GC + expression level + gene-specific remainder + noise

| Part of the Caris hybrid shift | Size | How well established |
|---|---|---|
| Panel boost, 720 genes | median 7 times; 1.3 to 47 times across the middle 80% of the 636 panel genes expressed well enough to measure | two controls agree closely (rank correlation 0.91) |
| Transcript length and exon count | 4.1-fold between a gene near the bottom and one near the top; long genes over-read | same direction in every Agilent-based set |
| GC content | 3.3-fold; GC-rich genes under-read | same |
| Expression level | 2.6-fold; strongly expressed genes under-read | same, and it dominates in Tempus |
| Coding and 3′UTR share | 1.8-fold | small once length is known |
| Share of the transcript under a probe | 1.2-fold | close to nothing |
| All of the above except the boost | **48% of the shift**, in genes held out of the fit | |
| Two-sample noise and tumour differences | about 10% | |
| Gene-specific remainder | about 40% | no named cause; only same-assay samples can measure it |

The folds compare genes at the 10th and 90th percentile of each fitted effect. They overlap, because long genes also tend to be GC-poor, so they should not be multiplied together.

In 75 pairs of patient tissue, 68% of the capture-to-polyA difference was the same in every pair, which makes it learnable in principle. Three shared quality patterns held 9%, counting noise 10%, and the remaining 13% was particular to the pair.

## 1. What the platforms change

**Read level.** The patient's library looks like the other Caris libraries. Ninety per cent of its bases are in coding sequence, and the last fifth of the transcript is almost never read, because the probes do not cover it.

![Where reads fall](../results/platform-footprint/fig1_reads.png)

**Gene level.** The Caris assays under-read ribosomal protein genes ten-fold and short genes about three-fold. They over-read GC-poor genes two- to three-fold.

![Gene classes](../results/platform-footprint/fig2_gene_classes.png)

\* SU2C's released values look already harmonised between methods, so it is an easy test and says little about raw capture. A dash means the source table does not list those genes. The Caris and outside-lab columns compare tumours with TCGA tumours of the same type; the others compare two libraries of one specimen.

![Explained share](../results/platform-footprint/fig3_explained.png)

**"Capture" is not one bias.** The Agilent-based sets, both Caris assays and even ribosomal-depletion FFPE bend largely the same genes. Tempus is unrelated to all of them (correlations near 0). A list of "capture-biased genes" from one vendor cannot be reused for another.

![Similarity](../results/platform-footprint/fig4_similarity.png)

Since ribosomal depletion uses no probes and still shares most of the pattern, part of this footprint probably belongs to the polyA reference rather than to capture. That is my inference and has not been tested directly.

**Platform is easy to recognise.** A simple classifier ranked capture above polyA almost perfectly in laboratories it had never seen (AUC 0.99 to 1.00), except SU2C (0.51). It called all 13 Caris libraries capture. Among capture sets, the source was named correctly 99% of the time, though source is partly mixed up with tumour type and laboratory. Its cut-off does not carry over (50% balanced accuracy in Tempus), so it is a detector and not a ruler.

## 2. What can be undone

![Corrections on known tumours](../results/platform-footprint/fig6_corrections.png)

| Correction | Pancreatic | Rectal | Older assay, median | Limit |
|---|---|---|---|---|
| None | 48% | 40% | 47% | 18% |
| BostonGene pairs (101 specimens) | 45% | 35% | 35% | 18% |
| + older Caris samples | 42% | 33% | – | 18% |
| + the other hybrid control | 34% | 30% | – | 18% |
| Caris's published conversion | 42% | 34% | 38% | 18% |
| Each sample's own curve | 25% | 20% | 30% | 16% |
| Published conversion, then own curve | 25% | 21% | 28% | 16% |

- **Pairs from the same kit work well for that kit.** In BostonGene tumours held out of training, the extreme rate fell from 28 to 14%. Applied to Tempus or TCGA FFPE, the same pairs barely moved the error.
- **Better extreme rates did not mean a better TEAD score.** Even with same-kit pairs, TEAD stayed about 14 percentile points away from the same tumour's polyA value. This is the main reason no TEAD score was unlocked.
- **The own-sample curve lost some biology.** Own-type neighbours fell from 82 to 75% in TCGA FFPE (4 of 51 tumours) and in BostonGene, and its TEAD error got worse in TCGA FFPE. The NF2 signal in mesothelioma held (AUC 0.77 to 0.75).
- **Counting only the exons Caris probes cover did not help.** I expected this to remove much of the bias. It changed nothing (54.4 against 54.5% for pancreatic), which fits the finding that probe coverage explains almost none of the shift.

![Same tumour, two libraries](../results/platform-footprint/fig7_truth.png)

### Caris's published conversion

[Richards 2025](https://doi.org/10.1101/2025.11.26.690779) released a model trained to make TCGA tumours resemble "Caris' clinical platform". I read its per-gene values directly.

![Published conversion](../results/platform-footprint/fig5_published_shift.png)

It correlates 0.79 with the older assay and 0.66 with the hybrid one, and its panel genes are raised only 1.3 times. It is therefore very likely the older assay; the paper does not say. Scrambling its values among genes of similar expression removed the benefit. Part of the agreement is expected, since both estimates use TCGA as the baseline.

## 3. The patient

Only one number was allowed: the extreme rate, as a quality measure, under the published conversion.

| | Patient | Ordinary mesothelioma, median | Ordinary, 95th percentile | Limit |
|---|---|---|---|---|
| Uncorrected | 37% | – | – | – |
| Published conversion | 33% | 11% | 22% | 18% |
| Then own curve | 22% | 11% | 18% | 16% |

The patient's distortion falls about as the known Caris tumours' does. It does not reach the limit. This says nothing for or against mesothelioma, and no map, TEAD, T-cell or epithelioid–sarcomatoid score was recomputed.

## What the literature says

"Opened" means I read the text, not only the title. Links go to the version read.

**Treehouse / CARE (UC Santa Cruz).** The third person is **Maryke L. Grobler**. The preprint is Grobler, Robinson, Ravishankar, Kim, Rottinghuis, Kephart, Lyle, van den Bout, Vaske and Beale, [bioRxiv, 7 December 2026](https://www.biorxiv.org/content/10.64898/2026.12.03.769225v1).

- It compares standard polyA RNA-seq (13,359 tumours) with ribosomal-depletion RNA-seq (2,079) in six diseases, plus one cell line sequenced both ways. It does **not** cover exome capture, which is what Caris uses.
- The two methods give distinct profiles. When two sarcomas were compared across methods, 8,951 and 4,894 genes looked different, against 3,921 and 4,622 within one method.
- Only 3.0% and 6.3% of affected genes were shared across diseases, so there was no fixed list of bad genes to drop.
- **They applied no correction.** Earlier Treehouse papers explain why: removing batch effects can also remove biology, so they keep a separate reference for each library type and review outliers by hand ([Vaske 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6822083/), [Vasquez 2025](https://doi.org/10.1038/s41698-025-00852-6)).
- [Beale 2021](https://doi.org/10.1093/gigascience/giab011) adds a depth rule. Only mapped, exonic, non-duplicate reads count, and these were a median of 50% of all reads, with a range of 0 to 79%.

**Caris has already solved the older-to-hybrid half of this problem.** [Richards 2025](https://doi.org/10.1101/2025.11.26.690779), written by Caris staff, adjusts one of Caris's two assays to match the other, gene by gene, for 383,331 tumours, and names the current one as MI Tumor Seek Hybrid. For a public benchmark they also pushed half of TCGA to look like "Caris' clinical platform" and released the fitted model under an open licence ([Zenodo 17154015](https://doi.org/10.5281/zenodo.17154015)). That file is used below.

**Closest published fix for one sample.** [Procrustes](https://doi.org/10.1038/s42003-024-06020-z) (BostonGene) learns, gene by gene, how to turn exome-capture values into polyA values from paired samples. Genes in good agreement rose from 26% to 61%. The authors say it should not be expected to work on another capture kit. Their raw reads are open and are used here. Their code and trained weights are licensed for academic use only, so I did not use them.

**Gene-pair scores are not automatically safe.** [Lee 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12819530/) ran an eight-pair pancreatic classifier on 79 tumours by standard RNA-seq and by Tempus capture. Agreement was 81%, and all 15 disagreements went the same way. These are probably the same 79 Tempus pairs used here; the count and assay match, but I did not confirm the accession.

**Kit or fixation?** [Li 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5976456/) found frozen and FFPE tissue agree closely (rank correlation 0.98) when both are captured, while capture and non-capture libraries of the same tissue agree much less. Our reanalysis below agrees.

| Method family | Needs | Why it does or does not fit one Caris sample | Source |
|---|---|---|---|
| ComBat, ComBat-seq, limma | several samples per batch, with tumour types balanced across batches | one sample is its own batch; unbalanced use can create false differences | [Nygaard 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4679072/), [Zhang 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7518324/) |
| ComBat-seq, trained once then applied | a large set on each assay | fits, if the owner of both assays trains it | Richards 2025, above |
| RUV-III | replicates across methods and genes that never change | tested below as M3 | [Molania 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9849124/) |
| Quantile, TDM, FSQN | a target distribution, or a cohort for FSQN | ranks already do the quantile step; per-gene shifts remain | [Foltz 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9968332/), [Skubleny 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11265146/) |
| Length and GC curves (cqn) | only the sample and gene annotation | fits one sample; the basis of M9 below | [Hansen 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3297825/) |
| Rank scores (singscore) | only the sample | removes scale, not per-gene shifts | [Foroutan 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6219008/) |
| Alignment of two datasets (Celligner) | many samples on both sides | not for one sample | [Warren 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7782593/) |

**Single-cell controls.** Spike-in RNA and spiked control cells work because they go through the tube with the sample ([Lun 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5668938/), [Marquina-Sanchez 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7201533/)). They cannot be added after the library is made. The bulk equivalent is a known sample run on the same kit, which is how the open Caris samples are used here.

## What this cannot establish

- **Whether the patient's TEAD score is truly high.** No method predicted TEAD from capture well enough on tumours where the answer is known.
- **That the own-sample curve works on the hybrid assay.** Two controls, both digestive cancers, are too few.
- **Which causes are physical.** Length, GC and expression level are associations. No experiment here varied one at a time.
- **How much of the "same tumour" error is the platform.** BostonGene's two libraries come from two pieces of a tumour, so real tissue differences are included.

## What would move this

1. **Ask Caris for the hybrid assay's per-gene conversion.** Their paper shows they have the older-to-hybrid model. It is one number per gene and contains no patient data. Alternatively, ask where this tumour's TEAD genes fall among Caris's own mesotheliomas. This is a request for a person to make; I contacted no one.
2. **Measure TEAD outside this assay.** One non-capture RNA library from the same tissue, or a YAP/TAZ stain, answers the question directly.
3. **Test the own-sample curve on new data, with everything fixed now.** Any new open tumour on the Caris hybrid assay will do. The earlier note estimated that about ten controls are needed before a control-based correction has a fair chance.

## Changes, errors and gaps

**Decided after seeing results.** The own-sample curve (M9) was added after a trial on 9 of the 101 BostonGene pairs. The published Caris conversion (M10) was found midway; its rules were written before the file was opened. A full dry run on 110 of 202 libraries, including the patient's one permitted number, was seen before the final run. No rule changed afterwards.

**My errors, all fixed before the final run.**
- Two download queues overwrote each other's files. All 202 final libraries were checked to contain exactly 10 million read pairs.
- One accession was cut short (SRR27874839) and was corrected against SRA.
- Genes missing from BostonGene's tables were first read as zero, which made them look perfectly stable. They are now left out.

**Differs from the December 28 note.** That note found that the older Caris samples barely helped (48 to 47.5%, 41 to 39%). Here, used alone, they helped more (48 to 42%, 41 to 33%). The estimate here gives each tumour type equal weight and shrinks uncertain values. I have not isolated which difference matters.

**Conflicting licence.** BostonGene's Zenodo deposit is marked CC BY 4.0, while its GitHub copy limits code to academic and government users. I used only the expression tables and the public raw reads.

**Not obtained or not read.**
- FFPE capture against frozen RNA-seq pairs from [Shohdy 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8360986/) (EGAS00001005255) are controlled access. A person could apply.
- The full texts of the original RUV paper (Risso 2014) and alpine (Love 2016) returned errors.
- The SEQC, GEUVADIS and GTEx protocol comparisons were not read, and nothing here relies on them.

## Files

- Analysis: `analysis/platform_footprint.py`, with helpers `platform_footprint_*.py` and the server scripts in `analysis/platform_footprint_spark/`. Two full runs gave identical tables. `pyarrow` was added to the project environment.
- Results: `results/platform-footprint/`, with input, code and output hashes in `manifest.json`.
- Sources: `references/platform-footprint/manifest.json` lists every URL, size, hash and date.
