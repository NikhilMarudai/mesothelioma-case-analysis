# Molecular classification of a brain metastasis of contested lineage

Code, notes, result tables and figures behind a single-case research report: tumour-only exome and RNA
sequencing of one specimen (Caris hybrid assay), re-analysed from raw reads against public reference cohorts.

Research support only. Not a diagnosis, a treatment recommendation, a prediction of response or a statement
about trial eligibility. Produced with AI agents; not yet reviewed by an expert.

## Start here

- **The short brief (start with this):** [`report/brief/tumour-type-brief.pdf`](report/brief/tumour-type-brief.pdf). What type of tumour
  this is, from the DNA, the RNA and the Caris classifier, with the pathway work as an example still in progress.
- **Narrated explanations** (MP4; each folder also has `script.md` and a browser version in `web/`):
  - where the tumour sits among known cancers, and the normalisation: [`results/report-figures/video-map/map_explained.mp4`](results/report-figures/video-map/map_explained.mp4)
  - the TEAD signature and the Hippo-YAP pathway: [`results/drug-pathways/tead-video/tead_explained.mp4`](results/drug-pathways/tead-video/tead_explained.mp4)
  - why CDKN2A reads as deleted despite thousands of reads: [`results/cdkn2a-check/video/cdkn2a_explained.mp4`](results/cdkn2a-check/video/cdkn2a_explained.mp4)
- **The report:** [`notes/evidence-report-2026-12-29.md`](notes/evidence-report-2026-12-29.md). Three questions:
  what type of tumour is it, which subtype if mesothelioma, and which alterations bear on treatment research.
  Every claim links to its figure, table, script and longer note.
- **The longer case report:** [`notes/case-report-2026-12-28.md`](notes/case-report-2026-12-28.md).
- **Figures for the report:** [`results/report-figures/`](results/report-figures/) with full legends in `captions.md`.
- **Chromosome 9p read view:** [`results/cdkn2a-check/chr9p_igv_view.html`](results/cdkn2a-check/chr9p_igv_view.html)
  and a narrated walkthrough in [`results/cdkn2a-check/walkthrough/`](results/cdkn2a-check/walkthrough/) (open `index.html`; made before the December 30 CDKN2A update).

## Layout

| Folder | Contents |
|---|---|
| `analysis/` | One script per analysis. Each writes to the matching folder in `results/` |
| `results/` | Tables, figures, manifests (inputs with hashes) and the rules written before results were seen (`protocol.txt`) |
| `notes/` | One note per analysis, dated. Notes from December 5–18 carry a banner where later work withdrew a statement |
| `report/` | `build_site.py` turns the report and everything it links to into a single web page; `export_repo.py` made this copy |
| `research/` | Notes on public methods |

## Which script made what

| Question | Script | Note |
|---|---|---|
| Neighbour map on assay-robust genes; subtype axis | `analysis/capture_robust_map.py` | `notes/capture-robust-map-2026-12-28.md` |
| Report figures (map, neighbours, subtype) | `analysis/report_figures.py` | `results/report-figures/captions.md` |
| Alternatives: unknown primary, meningioma, lung | `analysis/cup_meningioma_controls.py` | `notes/cup-meningioma-controls-2026-12-28.md` |
| Assay corrections and sensitivity remap | `analysis/assay_normalisation.py` | `notes/assay-normalisation-2026-12-28.md` |
| What the assay does to expression | `analysis/platform_footprint.py` | `notes/platform-footprint-2026-12-29.md` |
| Copy number, LOH, 9p21 read view | `analysis/loh_lineage.py`, `analysis/chr9p_reads_extract.py`, `analysis/plot_chr9p_igv.py` | `notes/copy-number-loh-2026-12-28.md`, `notes/loh-lineage-2026-12-28.md` |
| CDKN2A: off-target read density and matched genes | `analysis/chr9p_offtarget_depth.py`, `analysis/chr9_panel_gene_offtarget.py` | `notes/copy-number-loh-2026-12-28.md` (addenda 3, 4) |
| Narrated explanations | `analysis/build_map_video.py`, `analysis/build_tead_video.py`, `analysis/build_cdkn2a_video.py`, `analysis/narrate.py` | `script.md` beside each video |
| TEAD, PRMT5 and other pathway scores with random-set tests | `analysis/drug_pathways.py` | `notes/drug-pathways-2026-12-28.md` |
| Cell-line dependency context | `analysis/preclinical_response.py` | `notes/preclinical-response-2026-12-28.md` |

## What is not here

- **Raw sequencing data, clinical documents and correspondence.** The case number, names, private links and local
  paths have been replaced in every text file (`CASE`, `[name]`, `[private link removed]`).
- **Third-party reference data** (TCGA, mesothelioma cohorts, DepMap and others). Each `results/*/manifest.json`
  lists sources and file hashes; several sources carry licences that do not allow redistribution.

Scripts expect the tumour expression table at `inputs/RNA_CASE.geneTPM_nodup.csv` and reference data under
`references/`; they will not run from this copy alone.

## Limits

One specimen, one site, before treatment; tumour-only sequencing. Two same-assay control tumours, both digestive.
No mesothelioma sequenced on this assay is openly available. Trial response figures quoted in the notes come from
abstracts and reviews and have not all been checked against primary papers.
