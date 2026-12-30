"""Descriptive audit only: no pathway activation or diagnosis is inferred."""
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
source = ROOT / 'inputs/RNA_CASE.geneTPM_nodup.csv'
expected = 'd79d9f534e22ed9ccbcbb734e243baba52dc38307a652b956767469fb67baa20'
assert hashlib.sha256(source.read_bytes()).hexdigest() == expected
with source.open() as handle:
    rows = list(csv.DictReader(handle))
assert len({r['Gene'] for r in rows}) == len(rows)
for row in rows:
    for key in ('TPM', 'NumReads'):
        row[key] = float(row[key])
        assert math.isfinite(row[key]) and row[key] >= 0
by_gene = {r['Gene']: r for r in rows}
panels = {
    'Hippo machinery (not activity score)': 'NF2 LATS1 LATS2 STK3 STK4 SAV1 MOB1A MOB1B YAP1 WWTR1 TEAD1 TEAD2 TEAD3 TEAD4',
    'Candidate output readouts (not a validated signature)': 'CCN2 CCN1 ANKRD1 AMOTL2 AXL BIRC5 CCND1 MYC SERPINE1 F3 NUAK2',
    'Lineage context (not classifier)': 'MSLN CALB2 WT1 PDPN KRT5 KRT6A KRT7 KRT8 KRT18 KRT19 EPCAM CLDN4 NKX2-1 NAPSA GATA3',
    'Mixture context (not cell fraction estimates)': 'COL1A1 COL1A2 DCN LUM PTPRC GFAP AQP4 RBFOX3',
    'Other case context': 'BAP1 MTAP',
}
out = ROOT / 'results'
out.mkdir(exist_ok=True)
with (out / 'rna_descriptive_panel.tsv').open('w') as handle:
    writer = csv.DictWriter(handle, fieldnames=['context', 'Gene', 'TPM', 'NumReads', 'status'], delimiter='\t')
    writer.writeheader()
    for context, genes in panels.items():
        for gene in genes.split():
            record = by_gene.get(gene)
            writer.writerow({'context': context, 'Gene': gene,
                             'TPM': record['TPM'] if record else '',
                             'NumReads': record['NumReads'] if record else '',
                             'status': 'present' if record else 'missing'})
summary = {
    'input_sha256': expected,
    'upstream_commit': 'aa799a7d22a5c03faffce5e6807d851449ac0a9d',
    'rows': len(rows), 'duplicate_symbols': 0,
    'sum_TPM': math.fsum(r['TPM'] for r in rows),
    'genes_TPM_positive': sum(r['TPM'] > 0 for r in rows),
    'genes_TPM_at_least_1': sum(r['TPM'] >= 1 for r in rows),
    'noninteger_NumReads_rows': sum(not r['NumReads'].is_integer() for r in rows),
    'aliases': {'CTGF': 'CCN2', 'CYR61': 'CCN1', 'TAZ': 'WWTR1'},
    'limitations': ['Descriptive TPM extraction only; no reference cohort or activation cutoff.',
                    'NumReads contains fractional values; do not silently treat as raw integer counts.',
                    'Cellular source, protein activity, diagnosis and drug response are not inferred.'],
}
assert abs(summary['sum_TPM'] - 1_000_000) < 0.1
(out / 'rna_qc.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2))
