"""Export existing classifier and TCGA atlas evidence without fitting models."""

import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
from urllib.parse import urlencode

import numpy as np
import pandas as pd
from sklearn.feature_selection import f_classif


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/research-report/tables"
LINEAGE = ROOT / "results/lineage"
ATLAS = ROOT / "results/tcga-umap"
LINEAGE_REFERENCES = ROOT / "references/lineage"
ATLAS_REFERENCES = ROOT / "references/tcga-umap"
UCSF_TPM = LINEAGE_REFERENCES / "GSE183653_meningioma_tpm.csv.gz"
UCSF_SOFT = LINEAGE_REFERENCES / "GSE183653_family.soft.gz"
CASE_TPM = ROOT / "inputs/RNA_CASE.geneTPM_nodup.csv"
ALIASES = ROOT / "results/hippo/provenance.json"
HGNC = ROOT / "references/hgnc_complete_set.txt"
MESOMICS_TREE = ROOT / "references/mesomics_tree.json"
CLASSES = ("LUAD", "LUSC", "MEN", "MESO")


def read_json(path):
    return json.loads(path.read_text())


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def classifier_gene_table(summary):
    genes = pd.read_csv(LINEAGE / "feature_universe.tsv", sep="\t")["gene"].to_numpy()
    aliases = read_json(ALIASES)["aliases"]
    selection = pd.read_csv(LINEAGE_REFERENCES / "treehouse_selection.tsv", sep="\t")
    development = selection.loc[selection["role"].eq("development")].set_index("th_dataset_id")
    treehouse = pd.read_csv(LINEAGE_REFERENCES / "treehouse_log2tpm1.tsv.gz", sep="\t", index_col=0)
    ucsf = pd.read_csv(UCSF_TPM, index_col=0)
    ucsf.index = ucsf.index.map(lambda gene: aliases.get(gene, gene))
    ucsf = ucsf.groupby(level=0).sum().T

    with gzip.open(UCSF_SOFT, "rt") as stream:
        blocks = stream.read().split("^SAMPLE = ")[1:]
    ages = {}
    for block in blocks:
        sample = re.search(r"^!Sample_description = (M\d+)\s*$", block, re.M)
        age = re.search(r"^!Sample_characteristics_ch1 = age: ([\d.]+)", block, re.M)
        if sample and age:
            ages[sample[1]] = float(age[1])
    adults = [sample for sample in ucsf.index if ages[sample] >= 18]
    ucsf_log = np.log2(ucsf.loc[adults, genes] + 1).add_prefix("UCSF_", axis="index")
    training = pd.concat([treehouse.loc[development.index, genes], ucsf_log])
    labels = np.r_[development["label"].to_numpy(), np.repeat("MEN", len(adults))]
    ranks = training.rank(axis=1, method="average", pct=True).to_numpy()
    assert training.index.is_unique and np.isfinite(ranks).all()
    assert len(genes) == summary["feature_universe"]
    assert pd.Series(labels).value_counts().to_dict() == summary["training_counts"]

    # Match original f_classif and NumPy argsort selection, without fitting either classifier.
    f_scores, _ = f_classif(ranks, labels)
    order = np.argsort(np.nan_to_num(f_scores, nan=-1, posinf=1e10))[::-1]
    chosen = order[:summary["selected_features"]]
    selected = pd.Index(genes[chosen], name="gene")
    contributions = pd.read_csv(
        LINEAGE / "feature_contributions.tsv", sep="\t", index_col="gene",
        dtype=str,
    )
    assert contributions.index.is_unique and set(selected) == set(contributions.index)
    contributions = contributions.loc[selected]

    raw = pd.read_csv(CASE_TPM).set_index("Gene")["TPM"]
    raw.index = raw.index.map(lambda gene: aliases.get(gene, gene))
    tpm = raw.groupby(level=0).sum().reindex(genes)
    assert np.isfinite(tpm).all() and (tpm >= 0).all()
    assert np.allclose(tpm.loc[selected], contributions["case_tpm"].to_numpy(dtype=float), rtol=0, atol=1e-12)
    result = pd.DataFrame({
        "anova_rank": np.arange(1, len(chosen) + 1),
        "anova_f": f_scores[chosen],
        "selected_for_primary_centroid": True,
        "selected_for_primary_logistic": True,
        "case_tpm": contributions["case_tpm"].to_numpy(),
        "case_rank": np.log2(tpm + 1).rank(method="average", pct=True).loc[selected],
    }, index=selected)
    assert np.isfinite(result["anova_f"]).all()
    class_means = []
    for label in CLASSES:
        class_ranks = ranks[labels == label][:, chosen]
        result[f"class_median_rank_{label}"] = np.median(class_ranks, axis=0)
        class_means.append(class_ranks.mean(axis=0))
    result["highest_mean_rank_class"] = np.array(CLASSES)[np.argmax(class_means, axis=0)]
    result["logistic_margin_contribution"] = contributions["logistic_margin_contribution"]
    result["contrast"] = "MESO-LUAD"
    result["reference_source_ids"] = "TREEHOUSE_TCGA|GEO_GSE183653"
    result["case_source_id"] = "CASE_PROCESSED_TPM"
    result["contribution_source_id"] = "SAVED_PRIMARY_LOGISTIC"

    identifiers = pd.read_csv(
        HGNC, sep="\t", usecols=["hgnc_id", "symbol", "status", "ensembl_gene_id"], dtype=str,
    )
    approved = identifiers.loc[identifiers["status"].eq("Approved")].rename(columns={"symbol": "hgnc_approved_symbol"})
    approved = approved.set_index("hgnc_approved_symbol", drop=False).drop(columns="status")
    assert approved.index.is_unique
    # Keep the exact original feature symbol. Resolve historical names to an
    # approved HGNC identifier only when the archived alias gives a unique match.
    by_model_symbol = approved.set_axis(approved.index.map(lambda gene: aliases.get(gene, gene)))
    unique_aliases = by_model_symbol.loc[~by_model_symbol.index.duplicated(keep=False)]
    mappings = approved.reindex(selected).combine_first(unique_aliases.reindex(selected))
    result = result.join(mappings[["hgnc_id", "ensembl_gene_id", "hgnc_approved_symbol"]])
    result.insert(1, "gene", result.index)
    return result.reset_index(drop=True)


def atlas_gene_tables(summary):
    # Retain the original saved variance strings. Convert a separate copy back to
    # float32 for ordering, matching the dtype used in the fitted atlas.
    ledger = pd.read_csv(ATLAS / "gene_selection.tsv", sep="\t", dtype={"reference_rank_variance": str})
    variances = ledger["reference_rank_variance"].to_numpy(dtype=np.float32)
    order = np.argsort(variances)[::-1]
    ranked = ledger.iloc[order].reset_index(drop=True)
    ranked.insert(0, "variance_rank", np.arange(1, len(ranked) + 1))
    ranked["reference_source_id"] = "TREEHOUSE_TCGA"
    chosen = ranked.loc[ranked["selected_for_PCA"]]
    assert ledger["gene"].is_unique and np.isfinite(variances).all()
    assert len(ranked) == summary["feature_universe"]
    assert chosen["variance_rank"].tolist() == list(range(1, summary["selected_features"] + 1))
    return chosen, ranked


def export_saved_scores(classifier, summary):
    original = LINEAGE / "case_scores.tsv"
    with original.open(newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        rows = list(reader)
        fields = reader.fieldnames
    assert fields == ["model", "label", "score", "score_type"]
    keys = {(row["model"], row["label"]) for row in rows}
    assert len(rows) == len(keys) == 8
    assert keys == {(model, label) for model in ("rank_centroid", "rank_logistic") for label in CLASSES}
    logistic = {row["label"]: float(row["score"]) for row in rows if row["model"] == "rank_logistic"}
    contrast = summary["margin_contrast"]
    assert sorted(logistic, key=logistic.get, reverse=True)[:2] == [contrast["winner"], contrast["runner_up"]]
    assert (contrast["winner"], contrast["runner_up"]) == ("MESO", "LUAD")
    reconstructed = classifier["logistic_margin_contribution"].to_numpy(dtype=float).sum() + contrast["intercept_difference"]
    assert np.isclose(reconstructed, logistic["MESO"] - logistic["LUAD"], rtol=0, atol=1e-12)
    shutil.copyfile(original, OUT / "case_scores.tsv")
    with (OUT / "case_scores.csv").open("w", newline="") as target:
        writer = csv.DictWriter(target, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return float(reconstructed)


def source_methods():
    lineage_fetch = read_json(LINEAGE_REFERENCES / "fetch_manifest.json")
    atlas_fetch = read_json(ATLAS_REFERENCES / "fetch_manifest.json")
    dataset = urlencode({"dataset": lineage_fetch["dataset"], "host": lineage_fetch["host"]})
    mesomics_commit = read_json(MESOMICS_TREE)["sha"]
    mesomics_base = f"https://raw.githubusercontent.com/IARCbioinfo/MESOMICS_data/{mesomics_commit}/phenotypic_map/MESOMICS/"
    mesomics_files = [
        "gene_FPKM_matrix_1_50.csv", "gene_FPKM_matrix_51_100.csv", "gene_FPKM_matrix_101_129.csv",
        "TableS2-3_SamplesOverview.xlsx",
    ]
    return {
        "TREEHOUSE_TCGA": {
            "dataset": lineage_fetch["dataset"],
            "url": "https://xenabrowser.net/datapages/?" + dataset,
            "matrix_units": "log2(TPM+1) from Treehouse Tumor Compendium 25.01 PolyA",
            "classifier": "Development TCGA subset uses 160 LUAD, 160 LUSC and all 87 MESO profiles, one per donor.",
            "atlas": "3,041 tumor profiles from 33 TCGA projects, up to 100 per project and one per donor, seed 41.",
            "local_paths": [
                "references/lineage/treehouse_log2tpm1.tsv.gz", "references/lineage/treehouse_selection.tsv",
                "references/tcga-umap/reference_log2tpm1.tsv.gz", "references/tcga-umap/sample_selection.tsv",
                "references/clinical_Treehouse-Tumor-Compendium-25.01-PolyA_20250131v1.tsv",
            ],
        },
        "GDC_TCGA_PROJECT_LABELS": {
            "url": "https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tcga-study-abbreviations",
            "api_url": atlas_fetch["gdc_url"],
            "local_paths": ["references/tcga-umap/gdc_tcga_project_mapping.json"],
            "role": "Atlas project labels joined by TCGA donor. Labels guide reference sampling and annotation.",
        },
        "GEO_GSE183653": {
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183653",
            "downloads": {name: lineage_fetch["source_urls"][name] for name in (UCSF_TPM.name, UCSF_SOFT.name)},
            "local_paths": [str(path.relative_to(ROOT)) for path in (UCSF_TPM, UCSF_SOFT)],
            "role": "UCSF MEN development reference includes 183 samples aged at least 18 out of 185 available.",
            "matrix_units": "Linear gene TPM. Canonical duplicate symbols are summed, then log2(TPM+1).",
        },
        "GEO_GSE252291": {
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252291",
            "downloads": {name: url for name, url in lineage_fetch["source_urls"].items() if name.startswith("GSE252291")},
            "local_paths": ["references/lineage/GSE252291_UWFHCC_log2tpm_122823.txt.gz"],
            "role": "279 UW/Fred Hutch stress-test samples and symbol eligibility before primary fitting.",
            "matrix_units": "log2(TPM+1) using genomic-span gene lengths. Batch correction of the exact file remains unverified.",
            "methods_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11228955/",
            "archived_tpm_code_url": "https://github.com/FredHutch/MeningiomaLandscape-HollandLab/blob/44d167de3f/code/Fig1_CombineDatasets_batchcorrection.R",
        },
        "MESOMICS": {
            "url": "https://www.nature.com/articles/s41588-023-01321-1",
            "downloads": {name: mesomics_base + name for name in mesomics_files},
            "local_paths": ["references/MESOMICS_" + name for name in mesomics_files],
            "role": "109 external MESO donors and symbol eligibility before primary fitting.",
            "matrix_units": "FPKM rescaled to TPM using each full matrix column before symbol mapping.",
        },
        "CASE_PROCESSED_TPM": {
            "local_paths": [str(CASE_TPM.relative_to(ROOT))],
            "role": "Vendor bulk gene TPM from the July brain specimen, read from the local case export.",
        },
        "HGNC": {
            "url": "https://www.genenames.org/download/statistics-and-files/",
            "local_paths": [str(HGNC.relative_to(ROOT)), str(ALIASES.relative_to(ROOT))],
            "role": "Approved protein-coding gene identifiers and previously applied aliases.",
        },
        "SAVED_PRIMARY_LOGISTIC": {
            "local_paths": ["results/lineage/case_scores.tsv", "results/lineage/feature_contributions.tsv",
                            "results/lineage/summary.json"],
            "role": "Original December 11 classifier scores and exact MESO-minus-LUAD contribution contrast.",
        },
    }


def main():
    classifier_summary = read_json(LINEAGE / "summary.json")
    atlas_summary = read_json(ATLAS / "summary.json")
    classifier = classifier_gene_table(classifier_summary)
    atlas, universe = atlas_gene_tables(atlas_summary)
    atlas_filenames = ("atlas_genes.csv", "atlas_gene_universe.csv")
    OUT.mkdir(parents=True, exist_ok=True)
    contrast = export_saved_scores(classifier, classifier_summary)
    classifier.to_csv(OUT / "classifier_genes.csv", index=False, lineterminator="\n")
    atlas.to_csv(OUT / atlas_filenames[0], index=False, lineterminator="\n")
    universe.to_csv(OUT / atlas_filenames[1], index=False, lineterminator="\n")

    classifier_columns = {
        "anova_rank": "One-based descending order after the original NumPy ANOVA feature sort.",
        "gene": "Canonical gene symbol used by the original model.",
        "anova_f": "Newly reconstructed one-way ANOVA F statistic across four development-reference classes.",
        "selected_for_primary_centroid": "Exact membership in the saved 500-gene primary classifier set.",
        "selected_for_primary_logistic": "Exact membership in the same saved 500-gene primary classifier set.",
        "case_tpm": "Original saved patient TPM after canonical symbol grouping.",
        "case_rank": "Newly derived within-case fractional expression rank over 17,719 genes, with average ties.",
        "highest_mean_rank_class": "Class with highest newly derived mean within-sample gene rank. Fixed class order breaks ties.",
        "logistic_margin_contribution": "Original saved gene term in the MESO-minus-LUAD decision margin.",
        "contrast": "MESO-LUAD. Positive gene terms increase the MESO-minus-LUAD margin.",
        "reference_source_ids": "Development expression sources used in the ANOVA and reference summaries, delimited by |.",
        "case_source_id": "Source of case gene TPM and fractional rank.",
        "contribution_source_id": "Source of the original saved gene term.",
        "hgnc_id": "HGNC identifier in the cached HGNC table, matched by exact approved symbol or unique archived alias.",
        "ensembl_gene_id": "Ensembl gene identifier for the HGNC match. Blank means unavailable.",
        "hgnc_approved_symbol": "Approved HGNC symbol in the cached table, which can differ from the historical model feature symbol.",
    }
    for label in CLASSES:
        classifier_columns[f"class_median_rank_{label}"] = (
            f"Newly derived median fractional expression rank across the {label} development profiles."
        )
    atlas_columns = {
        "variance_rank": "One-based descending reference-rank variance order using the original float32 sort.",
        "gene": "Gene symbol from the saved common atlas feature universe.",
        "reference_rank_variance": "Exact saved population variance of each gene's fractional expression ranks over TCGA references.",
        "selected_for_PCA": "True for the exact 2,000 genes selected by the saved atlas. UMAP receives PCA coordinates.",
        "reference_source_id": "Source of the reference expression used to select atlas features.",
    }
    score_columns = {
        "model": "rank_centroid or rank_logistic.",
        "label": "One of the four represented training/reference classes.",
        "score": "Present in original full precision. Centroid correlations and logistic decision scores use separate scales.",
        "score_type": "Original score units. Neither model was clinically calibrated to produce diagnosis probabilities.",
    }
    source_files = [
        Path(__file__), ALIASES, CASE_TPM, UCSF_TPM, UCSF_SOFT, HGNC, MESOMICS_TREE,
        *(LINEAGE / name for name in ("case_scores.tsv", "feature_contributions.tsv",
                                     "feature_universe.tsv", "summary.json", "manifest.json")),
        *(ATLAS / name for name in ("gene_selection.tsv", "summary.json", "manifest.json")),
        *(LINEAGE_REFERENCES / name for name in ("treehouse_selection.tsv", "treehouse_log2tpm1.tsv.gz",
                                                "fetch_manifest.json")),
        ATLAS_REFERENCES / "fetch_manifest.json",
        ROOT / "analysis/classify_lineage.py", ROOT / "analysis/tcga_umap.py",
    ]
    output_names = (*atlas_filenames, "classifier_genes.csv", "case_scores.csv", "case_scores.tsv")
    metadata = {
        "scope": "Export and descriptive reconstruction, no classifier, PCA, or UMAP fitting.",
        "sources": source_methods(),
        "tables": {
            "classifier_genes.csv": {"rows": len(classifier), "columns": classifier_columns},
            atlas_filenames[0]: {"rows": len(atlas), "columns": atlas_columns},
            atlas_filenames[1]: {"rows": len(universe), "columns": atlas_columns},
            "case_scores.csv": {"rows": 8, "columns": score_columns},
            "case_scores.tsv": {"rows": 8, "columns": score_columns, "byte_identical_to": "results/lineage/case_scores.tsv"},
        },
        "classifier": {
            "training_counts": classifier_summary["training_counts"],
            "feature_universe": classifier_summary["feature_universe"],
            "feature_selection": "ANOVA ranks relative expression across four development reference labels. The two final classifiers share a 500-gene panel. Cross-validation selected features inside each training fold.",
            "universe_definition": "Common approved protein-coding features across the public Treehouse and two meningioma source catalogs, then MESOMICS-mappable features and symbols available from the case assay.",
            "margin_contrast": classifier_summary["margin_contrast"],
            "reconstructed_logistic_margin": contrast,
            "caveats": [
                "Assay gene availability restricts the shared feature universe. Case expression values and all validation expression values are excluded from ANOVA.",
                "ANOVA measures between-class expression relative to within-class variation. Gene function, clinical marker status, sensitivity and specificity require separate evidence.",
                "Class and assay source are partly confounded. Median class ranks are descriptive and do not imply tumor-cell localization.",
                "The original contribution uses a standardized case feature times the MESO-minus-LUAD coefficient difference. The subsequent reference-sensitivity analysis instead uses an anchored MESO-minus-LUSC contrast.",
                "The internal case similarity gate failed and cross-study calibration was inadequate.",
            ],
        },
        "atlas": {
            "features": atlas_summary["feature_universe"], "selected": atlas_summary["selected_features"],
            "reference_profiles": atlas_summary["reference_samples"], "project_count": atlas_summary["projects"],
            "feature_selection": "Highest reference-only population variance of within-sample fractional ranks over the 17,733-feature common universe. Average ties.",
            "rationale": "Retain genes that vary across the references for centered, unscaled PCA. UMAP uses the first 50 PCs. The patient is transformed with the fitted models.",
            "caveats": [
                "Project labels guide balanced reference sampling. Neither labels nor patient expression values enter variance selection, PCA fitting, or UMAP fitting.",
                "The atlas inherits its public gene catalog from the preceding compatibility work, including availability in meningioma sources. No meningioma samples participate in the TCGA embedding.",
                "Rank variance does not establish lineage specificity or a biological role. This atlas has no dedicated meningioma project.",
            ],
        },
        "classifier_atlas_selected_gene_overlap": len(set(classifier["gene"]) & set(atlas["gene"])),
        "input_sha256": {str(path.relative_to(ROOT)): sha256(path) for path in source_files},
        "output_sha256": {name: sha256(OUT / name) for name in output_names},
    }
    (OUT / "methods.json").write_text(json.dumps(metadata, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(f"Exported {len(classifier)} classifier genes, {len(atlas)} atlas genes, {len(universe)} atlas universe genes, and 8 original scores.")


if __name__ == "__main__":
    main()
