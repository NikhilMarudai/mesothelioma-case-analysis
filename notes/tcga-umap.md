# TCGA expression map and patient projection

Research checkpoint, December 12, 2026. **The patient projects beside the mesothelioma (MESO) group across all five UMAP runs. The underlying expression neighbors also favor MESO, but the patient's expression profile is unusually far from the references. This is a resemblance map, not a diagnosis.**

One dot represents one tumor sample from one donor, rather than one dot representing an entire cancer. The reference contains **3,041 distinct donors across all 33 TCGA projects**, sampled up to 100 donors per project. There is one patient point: the existing July pretreatment brain-specimen RNA matrix. No FASTQs, patient uploads, Yuga Bio or Modal were used.

## The labeled map

![TCGA UMAP with cancer labels and patient star](../results/tcga-umap/tcga_umap_labeled.png)

The red star is the patient. Other colors are known TCGA project labels. Text labels mark each project's median position, adjusted for readability; they are annotations, not the output of a supervised classifier. Related cancers can mix, and one cancer can form multiple islands. The map's orientation and distances between separated islands are arbitrary.

[Open the full-resolution image](../results/tcga-umap/tcga_umap_labeled.png) · [Download scalable SVG](../results/tcga-umap/tcga_umap_labeled.svg). The abbreviation key appears below.

## Where does the patient land?

| Representation used to find 15 nearest reference tumors | Neighbor labels |
|---|---|
| All 17,733 shared gene ranks | **13 MESO**, 1 ESCA, 1 UCEC |
| Selected 2,000 variable gene ranks | **15 MESO** |
| 50 principal components | **13 MESO**, 1 KICH, 1 ESCA |
| Main 2D UMAP | **15 MESO** |

MESO = mesothelioma; ESCA = esophageal carcinoma; UCEC = uterine endometrial carcinoma; KICH = kidney chromophobe. These are neighbor counts in a deliberately balanced reference, **not diagnostic probabilities, prevalence estimates or enrichment p-values**. The non-MESO neighbors do not establish those alternative diagnoses.

The main UMAP uses seed 41 and 30 neighbors. Repeating with seeds 7 and 123, and with neighborhood sizes 15 and 60, gives **15/15 MESO nearest 2D neighbors in every run**. These share the same underlying data and are sensitivity checks, not independent validation cohorts. Only **6 of the 15 nearest individual samples** are shared between PCA and 2D UMAP in each run, despite the broad label agreement. Thus PCA and UMAP disagree on exact neighbor identity even though they agree on the dominant cancer label; this overlap is not a UMAP-versus-UMAP comparison.

![Patient neighbors across representations](../results/tcga-umap/patient_neighbors.png)

**The important qualification:** the patient's distance to its 15th neighbor exceeds the corresponding leave-self-out distance of **every reference sample in the full gene-rank space**. It is at the **99.6th percentile** using the selected genes and **96.5th percentile** in PCA space. Its PCA reconstruction residual is also above every fitted reference's residual. These are descriptive outlier measures, not calibrated clinical rejection thresholds; residual comparisons to fitted references can be optimistic. They show that dimension reduction makes the patient look more ordinary than its complete profile does.

Therefore, the interpretation is **“nearest represented lineage: mesothelioma; substantial assay/biological/mixture mismatch unresolved.”** A 2D projection must place the patient somewhere even when the relevant class or measurement distribution is missing. TCGA has no dedicated meningioma project, so this map cannot exclude meningioma. Nor does it resolve the Caris–Brigham pathology disagreement or predict treatment response.

## How well do the groups match TCGA labels?

For each reference tumor, we counted how many of its 15 nearest other tumors share its TCGA project. The average agreement is:

| Space | Same-project neighbor agreement |
|---|---:|
| Full gene ranks | 84.6% |
| Selected gene ranks | 84.3% |
| PCA, 50 dimensions | **83.9%** |
| UMAP, two dimensions | **83.7%** |
| Random reference-neighbor baseline from actual class sizes | **3.1%** |

These are descriptive properties of the fitted reference map, **not held-out diagnostic accuracy**. Labels were not passed to PCA, UMAP or clustering. Labels did guide balanced reference sampling and are used afterward to assess and annotate the map.

Correspondence varies by cancer. In PCA space, MESO neighbors share the label **93.5%** of the time, LUAD **87.0%**, and LUSC **70.5%**. Colon and rectal cancers overlap substantially (COAD 50.1%, READ 53.6%); ESCA has 46.3% same-project neighbors. Some projects contain multiple histologies, and some biological programs cross organ boundaries. A perfect one-island-per-project map is neither obtained nor assumed.

We also ran **HDBSCAN**, which discovers dense groups without knowing there are 33 projects and can leave samples unassigned:

| Clustering space | Groups found | Samples assigned | ARI, including noise | AMI, including noise | ARI / AMI among assigned samples |
|---|---:|---:|---:|---:|---:|
| PCA50 — primary comparison | 22 | 82.0% | 0.423 | 0.775 | 0.656 / 0.895 |
| UMAP2D — visualization sensitivity | 31 | 97.7% | 0.607 | 0.846 | 0.620 / 0.863 |

ARI measures agreement in which pairs are grouped together; AMI measures shared label information after accounting for chance. One means perfect agreement; around zero means chance-level agreement. They are not percentages of correct diagnoses. The “including noise” calculation treats all unassigned samples as one category; the assigned-only calculation omits them and must be read with coverage.

The PCA MESO-dominant cluster contains **65 MESO tumors and no other labels**, capturing 65 of the 87 MESO references. The UMAP MESO-dominant cluster contains 79/87 MESO tumors, likewise without other labels. This describes reference clusters only: **the patient has not been formally assigned an HDBSCAN cluster or a calibrated confidence score**.

![HDBSCAN cluster labels and correspondence with TCGA](../results/tcga-umap/cluster_label_agreement.png)

Each cluster label gives its ID, most frequent TCGA project and that project's proportion. Gray points are unassigned. Cluster IDs are separate between panels; C21 in one panel is not necessarily C21 in the other. The patient star is shown for orientation only. UMAP can change density and split groups, so the larger number of 2D clusters is not proof of superior biological classification. [UMAP clustering guidance](https://umap-learn.readthedocs.io/en/latest/clustering.html).

Reference neighborhood trustworthiness from PCA to UMAP is **0.994** at 15 neighbors. That evaluates the reference map, not patient projection reliability.

## Data, compatibility and methods

**Public expression:** the Treehouse Tumor Compendium 25.01 PolyA matrix, `Tumor-25.01-Polya_hugo_log2tpm_58581genes_2025-02-27.tsv`, fetched from the UCSC Treehouse Xena hub. All reference samples use this common processed expression source. **Labels:** public GDC case-to-project mapping, joined by TCGA donor ID. This recovers official GBM versus LGG and the SARC project instead of confusing Treehouse's broader or finer disease names with official TCGA project labels. [Exact Treehouse 25.01 Xena dataset](https://xenabrowser.net/datapages/?dataset=Tumor-25.01-Polya_hugo_log2tpm_58581genes_2025-02-27.tsv&host=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu), [GDC project abbreviations](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tcga-study-abbreviations).

**Sampling:** one available tumor profile per donor, then deterministic seed-41 sampling of up to 100 donors per project. This is a subsample of available TCGA, not every TCGA case. It retains 2,861 primary solid-tumor specimens, 100 primary blood-derived cancer specimens, 77 metastatic specimens and 3 recurrent solid tumors; no normal samples. Metastases, particularly in melanoma, are not silently relabeled as primary tumors. Specimen codes are preserved in the download. Treatment histories and purity are not matched to the patient. [GDC specimen codes](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes).

**Features and fitting:**

1. Fetch 17,758 public protein-coding features available in the preceding reference-compatibility work; this is not the classifier's selected 500-gene panel. The inherited public gene catalog was restricted to HGNC-approved protein-coding genes present in Treehouse and both preceding public meningioma matrix catalogs, using gene availability rather than cancer labels or patient expression values. Exclude 25 gene symbols absent from the patient export rather than assigning them zero. All samples are ranked over the identical remaining **17,733 genes**, using average ranks for ties. Patient assay gene availability therefore defines part of the common universe, but patient expression values never influence reference variance selection or fitted PCA/UMAP parameters.
2. Select the **2,000 most variable genes using only TCGA reference ranks**, without cancer labels. Fit centered PCA on the references, retaining 50 components explaining **76.3%** of the selected-feature variation. No per-gene variance scaling is applied before PCA.
3. Fit unsupervised UMAP on the reference PCA coordinates: Euclidean metric, 30 neighbors, minimum distance 0.25, seed 41. The run uses **umap-learn 0.6.0's legacy compatibility layout**, explicitly fixed with `compatibility_layout=True` for reproducibility; changing layout algorithms could change coordinates.
4. Transform the patient with the fitted PCA and UMAP, without refitting either on the patient. Repeat the stated seed/neighborhood sensitivity runs. Fit HDBSCAN on reference PCA and separately reference 2D coordinates, with minimum cluster size 30 and minimum samples 10. Cluster parameters were not tuned to maximize agreement with TCGA labels.
5. Compute patient neighbors in native ranks, selected ranks, PCA and UMAP; remove each reference's own identity from its reference-neighbor comparison. Save exact neighbors, coordinates, cluster memberships and label-agreement tables.

Within-sample ranks remove simple monotonic scale differences, but do not correct gene-specific assay bias, library effects, tumor purity or the contribution of brain/immune/stromal cells. No batch correction or deconvolution was applied. The public reference gene-length processing is consistent within the chosen Treehouse matrix; the patient's vendor pipeline is still different. This map also reuses TCGA tumors contributing to prior analyses, so it is not an independent biological validation of their conclusions. [UMAP transform method and distribution assumptions](https://umap-learn.readthedocs.io/en/latest/transform.html).

## Cancer label key and reference counts

| Label | TCGA cancer project | Samples |
|---|---|---:|
| ACC | Adrenocortical carcinoma | 77 |
| BLCA | Bladder urothelial carcinoma | 100 |
| BRCA | Breast invasive carcinoma | 100 |
| CESC | Cervical cancer | 100 |
| CHOL | Cholangiocarcinoma | 36 |
| COAD | Colon adenocarcinoma | 100 |
| DLBC | Diffuse large B-cell lymphoma | 47 |
| ESCA | Esophageal carcinoma | 100 |
| GBM | Glioblastoma | 100 |
| HNSC | Head/neck squamous carcinoma | 100 |
| KICH | Kidney chromophobe | 66 |
| KIRC | Kidney clear cell carcinoma | 100 |
| KIRP | Kidney papillary carcinoma | 100 |
| LAML | Acute myeloid leukemia | 100 |
| LGG | Lower-grade glioma | 100 |
| LIHC | Liver hepatocellular carcinoma | 100 |
| LUAD | Lung adenocarcinoma | 100 |
| LUSC | Lung squamous carcinoma | 100 |
| MESO | Mesothelioma | 87 |
| OV | Ovarian serous carcinoma | 100 |
| PAAD | Pancreatic adenocarcinoma | 100 |
| PCPG | Pheochromocytoma/paraganglioma | 100 |
| PRAD | Prostate adenocarcinoma | 100 |
| READ | Rectum adenocarcinoma | 92 |
| SARC | Sarcoma | 100 |
| SKCM | Cutaneous melanoma | 100 |
| STAD | Stomach adenocarcinoma | 100 |
| TGCT | Testicular germ cell tumor | 100 |
| THCA | Thyroid carcinoma | 100 |
| THYM | Thymoma | 100 |
| UCEC | Uterine endometrial carcinoma | 100 |
| UCS | Uterine carcinosarcoma | 57 |
| UVM | Uveal melanoma | 79 |

## Files and reproduction

Public fetch: `.venv/bin/python analysis/fetch_tcga_umap.py`. Offline analysis: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python analysis/tcga_umap.py`. Installed umap-learn and adjustText in the existing local environment. Versions and hashes are recorded in the analysis manifest. Public network requests contained reference sample IDs and reference gene names only; patient values remained local.

- [Reference coordinates and clusters](../results/tcga-umap/reference_points.tsv) · [patient coordinates](../results/tcga-umap/patient_projection.tsv)
- [Exact patient neighbors](../results/tcga-umap/patient_neighbors.tsv) · [projection sensitivity](../results/tcga-umap/projection_sensitivity.tsv)
- [Per-project neighbor agreement](../results/tcga-umap/project_neighbor_agreement.tsv) · [cluster composition](../results/tcga-umap/cluster_composition.tsv)
- [Feature selection](../results/tcga-umap/gene_selection.tsv) · [summary](../results/tcga-umap/summary.json)
- [Selected samples and specimen codes](../references/tcga-umap/sample_selection.tsv) · [project counts](../references/tcga-umap/project_counts.tsv)
- [Public fetch provenance](../references/tcga-umap/fetch_manifest.json) · [analysis provenance](../results/tcga-umap/manifest.json)

The next useful validation would test comparable independent cohorts and assay-bridge samples, and investigate the patient's outlying expression dimensions. A stable 2D position is supporting resemblance evidence, not resolution of the diagnosis.
