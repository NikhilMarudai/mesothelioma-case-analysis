"""Provenance of everything in references/platform-footprint: source, bytes, SHA-256, date."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import hashlib, json, subprocess
D = Path(__file__).resolve().parents[1] / 'references/platform-footprint'; SP = 'https://static-content.springer.com/esm/art%3A10.1038%2Fs42003-024-06020-z/MediaObjects/'; ZP = 'https://zenodo.org/records/10552676 (member of Procrustes-1.0.0.zip, table only; the deposit is CC BY 4.0 while the GitHub copy restricts "Code" to academic and government users, so no code or trained weights were kept or used)'
ZC = 'https://zenodo.org/records/17154015 (member of caris_combatseq_ms_data.zip, fetched by HTTP range), CC BY 4.0'; RC = 'https://recount-opendata.s3.amazonaws.com/recount3/release/human'
SRC = [('caris_combatseq/', ZC), ('procrustes/V7', ZP), ('procrustes/FFPE_FF', ZP), ('procrustes/4200', SP + ' (Kotlov et al. 2024, CC BY 4.0)'), ('nci/', 'https://pmc-oa-opendata.s3.amazonaws.com/PMC9975319.1/ (Cell Rep Med 2023, 10.1016/j.xcrm.2023.100938; CC BY-NC-ND 4.0)'), ('GSE355383', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE355nnn/GSE355383/suppl/'),
       ('procrustes_pairs', 'derived from SRA RunInfo for PRJNA1073545 and Supplementary Data of Kotlov et al. 2024'), ('spark/tcga_territory', f'derived: {RC}/data_sources/tcga/exon_sums (33 projects, G026) by platform_footprint_spark/recount.py and platform_footprint_territory_table.py'), ('spark/exonset', f'derived: GENCODE v23, {RC}/annotations/exon_sums/human.exon_sums.G026.gtf.gz, Caris KAPA_WES_720G bed, SureSelect V7+UTR bed; exonset.py'),
       ('spark/gene_covariates', 'derived: GENCODE v23 and the two probe maps; readlevel.py ref'), ('spark/read/', 'derived: STAR on the first 10 M pairs, then readlevel.py; align.sh'), ('spark/', 'derived: Salmon with the patient\'s index and flags on the first 10 M pairs of PRJNA1073545 (s3://sra-pub-run-odp) and on the Caris libraries held on the Spark; quant_pairs.sh, aggregate.py')]
ACCESS = dict(date='2026-12-29', public_runs='PRJNA1073545, run list in procrustes_pairs.tsv', controlled_access_requested=False)
F = []
for p in sorted(D.rglob('*')):
    r = str(p.relative_to(D))
    if p.is_file() and r != 'manifest.json' and not p.name.startswith('.'): F.append(dict(file=r, source=next(s for k, s in SRC if r.startswith(k)), bytes=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest(), obtained='2026-12-29'))
(D / 'manifest.json').write_text(json.dumps(dict(**ACCESS, files=F), indent=1)); print(len(F), 'files')
