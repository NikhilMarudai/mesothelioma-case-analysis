"""Data assembly for platform_footprint.py: every library on one gene list, plus the gene covariates that could explain a platform's bias.

Reads tables already held for the earlier normalisation work, and tables made on the Spark by the scripts listed in references/platform-footprint/manifest.json.
The patient's column is loaded but handed back separately, so that nothing that learns can see it.
"""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import os, pickle, re
import numpy as np, pandas as pd
import assay_normalisation as AN

ROOT, R = AN.ROOT, AN.R
D, O = R / 'platform-footprint', ROOT / 'results/platform-footprint'
USED = []
def use(p): USED.append(Path(p)); return p

TYPE = {'breast cancer': 'BRCA', 'tnbc': 'BRCA', 'ov': 'OV', 'ovarian cancer': 'OV', 'nsclc': 'LUAD/LUSC', 'luad': 'LUAD', 'adenocarcinoma of lung bronchioloalveolar mucinous': 'LUAD', 'melanoma': 'SKCM', 'ccrcc': 'KIRC', 'renal cell carcinoma': 'KIRC',
        'papillary renal cell carcinoma': 'KIRP', 'gastric': 'STAD', 'gastric carcinoma': 'STAD', 'prad': 'PRAD', 'prostate': 'PRAD', 'hcc': 'LIHC', 'endometrial adenocarcinoma': 'UCEC', 'colorectal adenocarcinoma': 'COAD/READ',
        'squamous cell carcinoma': 'HNSC', 'glioblastoma': 'GBM', 'lymphoma': 'DLBC', 'soft tissue sarcoma': 'SARC', 'liposarcoma, nos': 'SARC', 'sarcoma': 'SARC'}


def load():
    c = os.environ.get('PF_CACHE')
    if c and Path(c).exists(): return pickle.loads(Path(c).read_bytes())
    W = AN.load(); genes, al = W['genes'], W['al']; USED.extend(AN.INPUTS)
    rd = lambda n: pd.read_csv(use(D / 'spark' / n), sep='\t', index_col=0)
    t, n = rd('tpm.tsv.gz'), rd('counts.tsv.gz')
    W['alias'] = {g: al(g) for g in t.index}
    fold = lambda d: d.groupby([al(g) for g in d.index]).sum().reindex(genes).fillna(0)
    t, n = fold(t), fold(n)
    p = pd.read_csv(use(D / 'procrustes_pairs.tsv'), sep='\t'); p = p[(p.Storage == 'FFPE') & p.capture.isin(t.columns) & p.polyA.isin(t.columns)].reset_index(drop=True)
    tum = p.Tumor_normal.str.lower().eq('tumor') & p.Sample_origin.eq('Patient'); p['type'] = [TYPE.get(str(d).strip().lower(), '') if k else '' for d, k in zip(p.Diagnosis, tum)]
    W['BG'] = dict(pairs=p, cap=t[p.capture].T.to_numpy(float), pol=t[p.polyA].T.to_numpy(float), ncap=n[p.capture].T.to_numpy(float), npol=n[p.polyA].T.to_numpy(float))
    th = [c for c in t if c.startswith('thyroid') and not c.endswith('SRR13448234')]; pr = ['prostate_SRR30758321', 'prostate_SRR30758319', 'prostate_SRR30758317']      # 34 is a second lane of 33
    W['CARIS'] = dict(names=th + pr + ['pancreatic', 'rectal'], tpm=t[th + pr + ['pancreatic', 'rectal']].T.to_numpy(float), type=['THCA'] * len(th) + ['PRAD'] * 3 + ['PAAD', 'COAD/READ'], assay=['older'] * (len(th) + 3) + ['hybrid'] * 2)
    W['lanes'] = t[['thyroid_SRR13448233', 'thyroid_SRR13448234']].T.to_numpy(float); W['lanes_n'] = n[['thyroid_SRR13448233', 'thyroid_SRR13448234']].T.to_numpy(float)
    W['case'] = t['case'].to_numpy(float)[None]; W['case_n'] = n['case'].to_numpy(float)[None]
    W['CARIS']['counts'] = n[W['CARIS']['names']].T.to_numpy(float)
    # one cell line, polyA and ribo-depleted, three libraries each (Grobler et al. 2026)
    g = pd.read_csv(use(D / 'GSE355383_rsem_ensembl_log2TPM1_THR13_0970_S12-S17.tsv.gz'), sep='\t'); g['sym'] = g.HugoID.map(lambda x: al(x) if isinstance(x, str) else None)
    g = g.dropna(subset=['sym']).groupby(['sym', 'lib_prep', 'sample']).TPM.sum().unstack([1, 2]).reindex(genes).fillna(0); W['RD'] = {'polyA' if 'oly' in k else 'RiboD': g[k].T.to_numpy(float) for k in g.columns.levels[0]}
    # unmodified SureSelect V7, the bait set of the older Caris assay: 28 specimens by V7, V7+UTR and polyA (kallisto, vendor-computed)
    v = pd.read_csv(use(D / 'procrustes/V7_non_UTR_Table_S2.tsv.gz'), sep='\t', index_col=0); s = pd.read_excel(use(D / 'procrustes/42003_2024_6020_MOESM4_ESM.xlsx'), sheet_name='S2 - alignment rates', header=2).dropna(subset=['Case_ID']); s = s[s.Sample.isin(v.columns)]
    v = v.groupby([al(x) for x in v.index]).sum().reindex(genes); s = s.pivot_table(index='Case_ID', columns='Library prep kit', values='Sample', aggfunc='first').dropna(); W['V7'] = dict(cases=list(s.index.astype(str)), **{k: v[s[k]].T.to_numpy(float) for k in s})
    # 54 specimens three ways: frozen polyA, frozen capture, FFPE capture. This separates the kit from the fixation
    v = pd.read_csv(use(D / 'procrustes/FFPE_FF_polyA_Table_S4.tsv.gz'), sep='\t', index_col=0); s = pd.read_excel(D / 'procrustes/42003_2024_6020_MOESM4_ESM.xlsx', sheet_name='S4 - FF and FFPE replicate info', header=2).dropna(subset=['Sample_name']); s = s[s.Sample_name.isin(v.columns)]
    s['k'] = s['Library prep kit'].map({'mRNA_prep': 'polyA', 'XTHS2_V7_UTR': 'cap'}) + '_' + s['Input material type']; s = s.pivot_table(index='Patient BG_ID', columns='k', values='Sample_name', aggfunc='first').dropna(); v = v.groupby([al(q) for q in v.index]).sum().reindex(genes); W['TRI'] = {k: v[s[k]].T.to_numpy(float) for k in s}
    x = pd.read_excel(use(D / 'nci/mmc4.xlsx'), sheet_name='a_expr_count', header=3); x['s'] = x.common_gene_name.map(lambda q: al(q) if isinstance(q, str) else None); x = x.dropna(subset=['s']).set_index('s').iloc[:, 2:].apply(pd.to_numeric)
    W['NCI_counts'] = x.groupby(level=0).sum().reindex(genes).T.to_numpy(float)
    # Caris's own TCGA -> Caris shift, one number per gene, from the published model of Richards et al. 2025 (natural log of the mean-count ratio, balanced by cancer type)
    q = pd.read_parquet(use(D / 'caris_combatseq/gamma_hat.pq')); b = list(pd.read_parquet(use(D / 'caris_combatseq/batch.pq')).iloc[:, 0]); n_ = pd.read_parquet(use(D / 'caris_combatseq/gene_names.pq')).iloc[:, 0]
    W['M10'] = pd.Series(q.to_numpy()[:, b.index('TCGA-Synthetic')] / np.log(2), index=[al(x) for x in n_]).groupby(level=0).first().reindex(genes).to_numpy(float)
    # ---- gene covariates
    q = pd.read_csv(use(D / 'spark/gene_covariates.tsv'), sep='\t'); q['g'] = q.gene.map(al); q = q.drop_duplicates('g').set_index('g').reindex(genes); cv = W['cov'].copy()
    for k in ['tx_len', 'cds_len', 'utr3_len', 'exons', 'v7utr_cov', 'caris_cov', 'caris_last500_cov']: cv[k] = q[k].to_numpy(float)
    cv['cds_share'] = cv.cds_len / cv.tx_len; cv['utr3_share'] = cv.utr3_len / cv.tx_len; cv['mean_level'] = np.log2(W['T'] + 1).mean(0)
    s7 = pd.read_excel(use(D / 'procrustes/42003_2024_6020_MOESM4_ESM.xlsx'), sheet_name='S7 - Gene group definition', header=2); s7['g'] = s7.Gene.map(al); s7 = s7.drop_duplicates('g').set_index('g').reindex(genes)
    cv['non_polyA'] = s7.Non_polya.eq('Yes').to_numpy(); cv['short_polyA_tail'] = s7.Short_polya_tail.eq('Yes').to_numpy(); cv['histone'] = W['fl'].histone.reindex(genes).to_numpy(bool)
    gmt = {l.split('\t')[0]: l.rstrip('\n').split('\t')[2:] for l in open(use(R / 'h.all.v2025.1.Hs.symbols.gmt'))}; W['hallmark'] = {k: [al(g) for g in v] for k, v in gmt.items()}
    W['gcov'] = cv; W['used'] = list(USED); W.pop('byens', None)
    keep = {k: v for k, v in W.items() if not callable(v)}
    if c: Path(c).write_bytes(pickle.dumps(keep))
    return keep
