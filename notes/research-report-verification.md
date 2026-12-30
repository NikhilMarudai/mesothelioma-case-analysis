# Expanded research PDF verification - December 13, 2026

Deliverable: `output/research-report/report/mesothelioma-rna-research-report.pdf`, 47 pages, approximately 2 MB. Nineteen pages cover findings, data, methods, validation, sensitivity, five large vector figures, the complete project key, interpretation and references. Twenty-eight pages contain the complete 500-gene classifier appendix, complete 2,000-gene atlas appendix and exact nearest-reference tables. The two-page family brief is preserved separately.

The user requested a more expansive research report with all classifier scores, gene provenance and reasons for selection, and large PCA/UMAP plots showing every cancer group and patient placement. Presentation choices added by the agent: dedicated landscape figure pages, patient-region enlargements with saved neighbor rings, a contents page, bookmarks, and machine-readable attachments plus a separate supplement archive. The 33-project atlas is explicitly distinguished from the four-class models. No all-cancer probability classifier was invented.

## What changed

- `analysis/export_research_appendices.py` reconstructs reference-only ANOVA statistics and class-rank summaries, preserving the exact saved primary 500-gene membership, contribution values and model scores. It does not fit an estimator. The atlas inventory preserves all 2,000 selected genes and their stored rank variances, with a full 17,733-gene availability/variance ledger as a supplement. The selected classifier/atlas panels overlap by 57 genes.
- `analysis/plot_research_atlas.py` renders all-project PCA and UMAP, two honest cropped enlargements, and both score types from saved coordinates/predictions. All five figures are vector PDFs and SVGs, with PNG previews. The same 33-project color key is used throughout. Patient rings use the saved 50-PC neighbors in PCA and the saved 2D neighbors in UMAP.
- `analysis/build_research_report.py` assembles the searchable PDF, mixed portrait/landscape pages, final contents, 47 bookmarks, six embedded source/table files, manifests and supplementary ZIP. No original numerical analysis output or model source was changed.

## Verification evidence

- Appendix membership is exact: 500 classifier genes and 2,000 atlas genes match saved selections. All 500 HGNC/Ensembl mappings resolve; the historical model symbol NOV is preserved and its approved CCN3 mapping recorded. Export scores/contributions are preserved, and the MESO-minus-LUAD margin reconstructs with the saved intercept. The separate sensitivity contrast is MESO-minus-LUSC and is not conflated with it.
- The exporter regenerated all six output files byte-for-byte. Reference ranks and case ranks were checked against the saved sensitivity audit. No new classifier, PCA or UMAP fit occurred.
- PDF inspection confirms 47 pages, 47 outline entries, six attachments and byte-identical attachment contents. Text extraction verifies every one of the 500 classifier genes across ten data pages and every one of the 2,000 atlas genes across thirteen data pages. Both integrated full-atlas figure pages contain all 33 project labels. Standard text extraction concatenates some spatially separated UMAP labels; layout-aware extraction recovers them correctly. This is an extraction-order issue, not missing plot labels.
- All five integrated figure pages contain zero raster image objects: plot markers, lines and text remain vector. Original figure checks confirmed dimensions, source identities, unique donors, 33 labels, all 15 marked neighbors inside each enlargement, SVG bounds and source hashes.
- All initial report pages were rendered with Poppler and inspected as contact sheets. The final contents page, denser 50-row classifier page and all four atlas/enlargement pages were inspected individually at 1600px. Final assembly enforces paragraph/table page bounds. Figure titles, labels, captions, appendices and footer text are unclipped.
- Original analysis provenance was rechecked without rerunning the analyses: all 25 classifier, 29 sensitivity and 20 atlas input/output hashes match their preserved manifests. Current report and appendix/figure manifests match their sources and outputs.
- Independent read-only review checked model implementation, formula/contrast definitions, validation failures, reference-switch reasoning, the clinical-report boundary and the distinction between a four-class classifier and the 33-project atlas. Final review found no actionable accuracy problems. Parent accepted the figures/tables, inspected the generation code and verified the integrated PDF. No duplicate numerical suites or unrelated viewer tests were run for this presentation-only extension.

The data and previous scientific test evidence remain unchanged. Local generation used the existing project environment and bundled PDF runtime. No FASTQs, Yuga Bio, Modal or patient uploads were used. Nothing was sent to the patient's family or posted externally. The workspace is not a Git repository, so no commit was made.

## Reproduction

1. Project environment: `.venv/bin/python analysis/export_research_appendices.py`.
2. Project environment: `.venv/bin/python analysis/plot_research_atlas.py`.
3. Bundled PDF runtime: `python3 analysis/build_research_report.py` (requires ReportLab and pypdf).

Report sources, output hashes and page index are in `output/research-report/report/`. Appendix metadata and exact source URLs are in `output/research-report/tables/methods.json`. Figure source identities and color/label keys are in `output/research-report/figures/atlas-metadata.json`.
