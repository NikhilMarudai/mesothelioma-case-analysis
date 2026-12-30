"""Run ON THE DGX (spark). Reduce DepMap 24Q4 Public + PRISM to compact per-gene tables.
Writes to ~/data/public-refs/depmap-24q4/extract/ ; nothing patient-derived is read or written."""
import os, re, json, hashlib, sys
import numpy as np, pandas as pd

D = os.path.expanduser('~/data/public-refs/depmap-24q4')
O = os.path.join(D, 'extract'); os.makedirs(O, exist_ok=True)

GENES = """PRMT5 MAT2A WDR77 RIOK1 CLNS1A MTAP CDKN2A CDKN2B PRMT1 PRMT7 AHCY AMD1 SRM SMS ADI1 APIP MTR MAT2B
YAP1 WWTR1 TEAD1 TEAD2 TEAD3 TEAD4 VGLL1 VGLL2 VGLL3 VGLL4 NF2 LATS1 LATS2 SAV1 MOB1A MOB1B STK3 STK4
AMOTL1 AMOTL2 AMOT CCN1 CCN2 ANKRD1 AJUBA
BAP1 ASXL1 ASXL2 TP53 MDM2 RB1 CDK4 CDK6 CCND1 CCNE1 NF1 MET HGF KRAS SETD2 PBRM1 ARID1A SMARCB1 SMARCA4 ATRX
TYMS SLC19A1 FPGS GGH DHFR ERCC1 SLC43A2 SF3B1 SRSF2 U2AF1 EZH2 ATM CHEK1""".split()
GENES = sorted(set(GENES))

def gene_cols(path, genes):
    """DepMap omics headers are 'SYMBOL (ENTREZ)'. Return {symbol: column_name}."""
    hdr = pd.read_csv(path, nrows=0)
    out = {}
    for c in hdr.columns:
        s = c.split(' (')[0]
        if s in genes:
            out[s] = c
    return out

def grab(path, genes, label):
    if not os.path.exists(path):
        print('MISSING', path); return None
    cm = gene_cols(path, set(genes))
    idx = pd.read_csv(path, nrows=0).columns[0]
    df = pd.read_csv(path, usecols=[idx] + list(cm.values()), index_col=0, low_memory=False)
    df.columns = [c.split(' (')[0] for c in df.columns]
    df.index.name = 'ModelID'
    df.to_csv(os.path.join(O, label + '.tsv'), sep='\t')
    print(label, df.shape, 'missing genes:', sorted(set(genes) - set(df.columns)))
    return df

print('== CRISPR gene effect (24Q4) ==')
grab(os.path.join(D, 'CRISPRGeneEffect.csv'), GENES, 'crispr_gene_effect_24q4')
print('== Expression log2(TPM+1) ==')
grab(os.path.join(D, 'OmicsExpressionProteinCodingGenesTPMLogp1.csv'), GENES, 'expression_log2tpm1')
print('== Relative CN ==')
grab(os.path.join(D, 'OmicsCNGene.csv'), GENES, 'cn_relative')
print('== Absolute CN ==')
grab(os.path.join(D, 'OmicsAbsoluteCNGene.csv'), GENES, 'cn_absolute')
print('== LoH ==')
grab(os.path.join(D, 'OmicsLoH.csv'), GENES, 'loh')

print('== Chronos 26Q3 gene effect (robustness check) ==')
p = os.path.join(D, 'chronos26q3_gene_effect.csv')
if os.path.exists(p):
    hdr = pd.read_csv(p, nrows=0)
    print('26Q3 first 5 cols:', list(hdr.columns[:5]))
    cm = {}
    for c in hdr.columns:
        s = c.split(' (')[0]
        if s in set(GENES):
            cm[s] = c
    if cm:
        df = pd.read_csv(p, usecols=[hdr.columns[0]] + list(cm.values()), index_col=0, low_memory=False)
        df.columns = [c.split(' (')[0] for c in df.columns]
        df.index.name = 'ModelID'
        df.to_csv(os.path.join(O, 'crispr_gene_effect_26q3.tsv'), sep='\t')
        print('26Q3', df.shape)
    else:
        print('26Q3 header has no matching gene columns; wrote nothing')

print('== Somatic mutations (rows for genes of interest) ==')
p = os.path.join(D, 'OmicsSomaticMutations.csv')
if os.path.exists(p):
    keep = []
    cols = None
    for chunk in pd.read_csv(p, chunksize=200000, low_memory=False):
        if cols is None:
            cols = list(chunk.columns); print('mut cols:', cols)
        sym = 'HugoSymbol' if 'HugoSymbol' in chunk.columns else chunk.columns[0]
        keep.append(chunk[chunk[sym].isin(GENES)])
    mut = pd.concat(keep, ignore_index=True)
    mut.to_csv(os.path.join(O, 'mutations_genes_of_interest.tsv'), sep='\t', index=False)
    print('mutations', mut.shape)

print('== PRISM Repurposing 24Q2: collapse to per-line AUC-like LFC for selected compounds ==')
tm = os.path.join(D, 'Repurposing_Public_24Q2_Treatment_Meta_Data.csv')
lf = os.path.join(D, 'Repurposing_Public_24Q2_LFC_COLLAPSED.csv')
if os.path.exists(tm) and os.path.exists(lf):
    t = pd.read_csv(tm, low_memory=False)
    print('LFC_COLLAPSED header:', pd.read_csv(lf, nrows=2).columns.tolist()[:12])
    head = pd.read_csv(lf, nrows=5, low_memory=False)
    head.to_csv(os.path.join(O, 'prism_lfc_head.tsv'), sep='\t', index=False)
    t.to_csv(os.path.join(O, 'prism_treatment_meta.tsv'), sep='\t', index=False)

# checksums of the raw downloads
man = {}
for f in sorted(os.listdir(D)):
    fp = os.path.join(D, f)
    if os.path.isfile(fp) and not f.endswith('.part'):
        h = hashlib.sha256()
        with open(fp, 'rb') as fh:
            for b in iter(lambda: fh.read(1 << 22), b''):
                h.update(b)
        man[f] = {'bytes': os.path.getsize(fp), 'sha256': h.hexdigest()}
        print('SHA', f, man[f]['bytes'], man[f]['sha256'][:16])
json.dump(man, open(os.path.join(O, 'raw_checksums.json'), 'w'), indent=1)
print('DONE')
