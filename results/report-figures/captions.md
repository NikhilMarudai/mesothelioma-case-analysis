# Figure captions

## Figure 1. Where this tumour falls among 33 cancer types (`fig_map_pancancer`)

**What is plotted.** Each point is one of 3,041 tumours from The Cancer Genome Atlas (TCGA), covering 33 cancer types, 36 to 100 tumours per type (counts in the key; large types were capped at 100). Mesothelioma (n = 87) is red. Nine other types relevant to this case have their own colour and shape. The remaining 23 are grey and named on the map; a type that forms two islands is named on both. The star is this tumour. Panel B enlarges the boxed area.

**How the map was made.** Expression values were converted to ranks within each tumour, using 10,749 genes left after removing those most affected by the sequencing assay. The gene filter came from external gene lists and reference cohorts, not from this tumour. The map (UMAP, 15 neighbours) was fitted to the TCGA tumours only. This tumour was then placed with the fitted map's own projection step, which starts from its 15 nearest TCGA tumours and leaves every other point where it was.

**What the rings mean.** Rings and lines mark the 15 TCGA tumours nearest to this one, measured across all 10,749 genes and not on the map. All 15 are mesotheliomas. Using the 2,000 most variable genes gives 15 of 15; using 50 principal components gives 14 of 15 (the other is a chromophobe kidney tumour). The sequencing vendor's own expression table gives the same three counts.

**Controls.** Run through the same method, each leaving itself out, 91% of TCGA tumours have their own type as the commonest neighbour (98% of mesotheliomas). Of 2,954 TCGA tumours of other types, 2 have mostly mesothelioma neighbours (8 or more of 15).

**Limits.**

- A two-dimensional map is an illustration. Distances, gaps and island shapes change with settings: across three random seeds, 14, 15 and 14 of the 15 points closest to the star on the map are mesotheliomas. The evidence is the neighbour count across all genes.
- This tumour is preserved in formalin and was sequenced by exome capture with extra depth on about 720 panel genes. TCGA tumours were fresh-frozen and sequenced by a different method. Even on the filtered genes, its distance to its 15th neighbour is 1.01 times the largest seen for any TCGA tumour.
- TCGA contains no meningiomas. On this reference, 77 of 185 and 225 of 279 meningiomas in two separate cohorts also have mostly mesothelioma neighbours. When meningiomas and cancers of unknown primary are added to the reference (3,563 tumours), this tumour's 15 nearest remain 15 of 15 mesothelioma, and the first meningioma is at rank 423.
- Nearest neighbours show resemblance. They are not a probability of diagnosis.

## Figure 2. Cancer types of the 15 most similar TCGA tumours (`fig_neighbours`)

**What is plotted.** Each square is one of the 15 TCGA tumours nearest to the sample named on the left, from the same 3,041-tumour reference. Colours group the squares; the labels give the type and count. The two controls are public tumours of known origin, one pancreatic and one rectal, run on the same hybrid assay as this tumour. Panel A uses the 10,740 assay-robust genes of the recorded control comparison (9 fewer than Figure 1). Panel B uses 17,710 genes with no assay filter.

**Result.** On assay-robust genes this tumour has 15 mesothelioma neighbours of 15, and neither control has any. The rectal control has only rectal and colon neighbours. The pancreatic control has 6 pancreatic and 5 bile duct neighbours; the other 4 are stomach and colon. With no filter, this tumour has 11 of 15, and the pancreatic control has 1 pancreatic neighbour of 15.

**Limits.**

- Two same-assay controls, both digestive-tract cancers, cannot show how often the assay misplaces other tumour types.
- Twelve further samples from an older assay of the same vendor also have no mesothelioma neighbours. Ten of them (eight thyroid, two prostate) have 15 of 15 neighbours of their own type. The other two, a neuroendocrine prostate brain metastasis and a lung tumour, have mixed neighbours.
- The count depends on how the assay is handled. Trial corrections were learned from the two controls; none passed its accuracy test, and they pull samples towards the tumour they were learned from. Applied to this tumour, the two-control correction gives 13 mesothelioma, 1 pancreatic adenocarcinoma, 1 bladder urothelial carcinoma. The pancreatic control alone gives 7 pancreatic adenocarcinoma, 7 mesothelioma, 1 bladder urothelial carcinoma. Over-applying the two-control correction twofold gives 10 pancreatic adenocarcinoma, 4 mesothelioma, 1 bladder urothelial carcinoma. A generic capture correction leaves 15 mesothelioma.
- Distance to the 15th neighbour, relative to the largest for any TCGA tumour: this tumour 1.01, pancreatic control 1.21, rectal control 0.94 (panel A).

## Figure 3. Position on the epithelioid–sarcomatoid axis of mesothelioma (`fig_subtype`)

**What is plotted.** Each point is one mesothelioma from TCGA, MESOMICS or GSE327166, grouped by its recorded histology (n under each group). Five TCGA mesotheliomas with no specified subtype are not shown. Black bars are medians. The star and dashed line mark this tumour (score -0.07). The counts at the bottom give how many tumours in each group score below it.

**The score.** Mean expression rank of 100 genes higher in epithelioid tumours, minus the mean rank of 100 genes lower in them, within 10,732 assay-robust genes. High means epithelioid-like. The genes were chosen in TCGA and MESOMICS. GSE327166 played no part in choosing them, and there the score separates epithelioid from biphasic plus sarcomatoid tumours with an AUC of 0.92 (0.5 is chance, 1 is perfect).

**Result.** Tumours scoring below this one, in the order TCGA, MESOMICS, GSE327166: epithelioid 1 of 57, 2 of 71, 0 of 40; biphasic 9 of 23, 7 of 25, 6 of 23; sarcomatoid 2 of 2, 12 of 13, 14 of 16. This tumour lies between the biphasic and sarcomatoid medians in all three cohorts. Resampling the score genes gives a 95% interval of -0.14 to 0.00.

**Would an arbitrary gene set do the same?** Each test drew 5,000 random gene sets of the same size and compared this tumour's weakest cohort with each set's weakest cohort. The p-values are 0.10 (size only), 0.12 (also matched for expression), 0.14 (also matched for assay shift) and 0.14 (the real genes with their two groups shuffled). The rule set beforehand was p ≤ 0.05 in the first three, and it was not met. The test could not have met it: the smallest p it could return for this tumour is 0.06 to 0.08.

**Limits.**

- The score does not identify mesothelioma. 37% of 2,954 TCGA tumours of other types score as low or lower, including 100% of sarcomas and 15% of lung adenocarcinomas.
- In the three cohorts, 12%, 18% and 15% of epithelioid tumours score below the same-assay pancreatic control, against 2%, 3% and 0% for this tumour. This is one control of a different cancer.
- The axis was learned from mesotheliomas sequenced by other methods, and this is a brain metastasis. The figure does not assign a pathology subtype.

## Data sources

TCGA expression: UCSC Treehouse/Toil RSEM values, log2(TPM + 1). MESOMICS: published gene FPKM matrix, rescaled to TPM. GSE327166: GEO bulk RNA TPM matrix. This tumour: RNA reads quantified with Salmon (GENCODE v23). Neighbour distance is Euclidean on within-sample ranks. Figures and captions are produced by `analysis/report_figures.py`, which stops if its neighbour counts or subtype scores differ from the recorded result tables.
