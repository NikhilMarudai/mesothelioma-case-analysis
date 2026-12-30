"""Fetch only public processed reference slices. No patient data is read or sent.

Run from the workspace: .venv/bin/python analysis/fetch_normal_cerebellum.py
"""
from pathlib import Path
import gzip
import hashlib
import json
import os
from datetime import datetime, timezone

import certifi
import numpy as np
import pandas as pd
import requests

os.environ['SSL_CERT_FILE'] = certifi.where()
import xenaPython as xena

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'references/normal-cerebellum'
HOST = 'https://toil.xenahubs.net'
DATASET = 'TcgaTargetGtex_rsem_gene_tpm'
REGIONS = ['Brain - Cerebellum', 'Brain - Cerebellar Hemisphere', 'Mesothelioma']


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    OUT.mkdir(exist_ok=True)
    sources = {
        DATASET + '.json': HOST + '/download/' + DATASET + '.json',
        'TcgaTargetGTEX_phenotype.txt.json': HOST + '/download/TcgaTargetGTEX_phenotype.txt.json',
        'TcgaTargetGTEX_phenotype.txt.gz': HOST + '/download/TcgaTargetGTEX_phenotype.txt.gz',
        'gencode.v23.annotation.gene.probemap': HOST + '/download/probeMap/gencode.v23.annotation.gene.probemap',
    }
    for name, url in sources.items():
        path = OUT / name
        if not path.exists():
            response = requests.get(url, timeout=90)
            response.raise_for_status()
            path.write_bytes(response.content)
    phenotype = OUT / 'TcgaTargetGTEX_phenotype.txt'
    phenotype.write_bytes(gzip.decompress((OUT / (phenotype.name + '.gz')).read_bytes()))
    assert json.loads((OUT / (DATASET + '.json')).read_text())['unit'] == 'log2(tpm+0.001)'
    # Original phenotype contains non-UTF8 text outside the selected samples.
    metadata = pd.read_csv(phenotype, sep='\t', encoding='latin1')
    candidates = metadata.loc[
        ((metadata['_study'] == 'GTEX') & metadata.detailed_category.isin(REGIONS[:2]) &
         (metadata['_sample_type'] == 'Normal Tissue')) |
        ((metadata['_study'] == 'TCGA') & (metadata.detailed_category == 'Mesothelioma') &
         (metadata['_sample_type'] == 'Primary Tumor'))
    ].copy()
    candidates['donor'] = candidates['sample'].map(
        lambda s: '-'.join(s.split('-')[:2 if s.startswith('GTEX-') else 3]))
    candidates = candidates.sort_values(['detailed_category', 'donor', 'sample'])
    # No sample-quality covariates in this export; deterministic selection before scores.
    candidates['selected'] = ~candidates.duplicated(['detailed_category', 'donor'])
    candidates.to_csv(OUT / 'sample_selection.tsv', sep='\t', index=False)
    selected = candidates[candidates.selected].copy()
    aliases = json.loads((ROOT / 'results/hippo/provenance.json').read_text())['aliases']
    signatures = json.loads((ROOT / 'references/signatures.json').read_text())
    genes = sorted({aliases.get(g, g) for values in signatures.values() for g in values})
    mapping = pd.read_csv(OUT / 'gencode.v23.annotation.gene.probemap', sep='\t')
    mapping['canonical'] = mapping.gene.map(lambda g: aliases.get(g, g))
    mapping = mapping[mapping.canonical.isin(genes)].copy()
    assert set(genes) == set(mapping.canonical), 'Missing reference gene mapping'
    assert mapping.id.is_unique
    mapping.to_csv(OUT / 'gene_mapping.tsv', sep='\t', index=False)
    samples, probes = selected['sample'].tolist(), mapping.id.tolist()
    expression_path = OUT / 'public_panel_log2tpm001.tsv.gz'
    if expression_path.exists():
        expression = pd.read_csv(expression_path, sep='\t', index_col=0)
        assert expression.index.tolist() == samples and expression.columns.tolist() == probes
    else:
        parts = []
        for start in range(0, len(probes), 80):
            batch = probes[start:start + 80]
            _, values = xena.dataset_probe_values(HOST, DATASET, samples, batch)
            part = pd.DataFrame(values, index=batch, columns=samples).T.apply(pd.to_numeric)
            assert np.isfinite(part.to_numpy()).all()
            parts.append(part)
            print(f'Public reference features: {start + len(batch)}/{len(probes)}', flush=True)
        expression = pd.concat(parts, axis=1)
        expression.index.name = 'sample'
        expression.to_csv(expression_path, sep='\t')
    files = [OUT / name for name in sources] + [phenotype, expression_path,
             OUT / 'sample_selection.tsv', OUT / 'gene_mapping.tsv']
    manifest = {
        'retrieved_utc': datetime.now(timezone.utc).isoformat(), 'host': HOST, 'dataset': DATASET,
        'expression_unit': 'log2(TPM+0.001)', 'urls': sources,
        'selected_samples': len(samples), 'features': len(probes), 'symbols': len(genes),
        'selection': 'GTEx normal cerebellar regions and TCGA primary MESO; lexicographically first sample per donor per category, before scoring',
        'network_payload': 'Public reference sample IDs and Ensembl feature IDs only; no patient file read',
        'sha256': {str(p.relative_to(ROOT)): digest(p) for p in files + [Path(__file__)]},
    }
    (OUT / 'fetch_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(selected.groupby('detailed_category').size().to_string())


if __name__ == '__main__':
    main()
