"""Why is the patient so far from every TCGA tumour, and does the MESO neighbour label survive?

Stage A (network, cached): public references only -> references/outlier/. No patient value or
identifier is read in that stage. Stage B is offline. Run from anywhere:
    .venv/bin/python analysis/outlier_decomposition.py
Everything that is fitted or selected (gene sets, PCA, signatures, marker lists) uses references
only; the patient is scored afterwards. Resemblance, not diagnosis.
"""
from pathlib import Path
from itertools import combinations
from math import factorial
from concurrent.futures import ThreadPoolExecutor
import gzip, hashlib, io, json, os, re, sys, time, warnings
for _v in ['OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS']:
    os.environ.setdefault(_v, '8')
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, scipy, sklearn
from scipy.stats import rankdata
from scipy.optimize import nnls
from sklearn.decomposition import PCA

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / 'references'; X = R / 'outlier'; O = ROOT / 'results/outlier-decomposition'
SEED, K = 41, 15
FRACTIONS = [0, .02, .05, .10, .15, .20, .30, .40, .50, .60, .70, .80]
N_SIM, N_SIM_MESO = 15, 40              # simulated tumours per project
NEURAL = ['GBM', 'LGG', 'PCPG']         # excluded where "non-neural tumour" is needed
REGIONS = {'cerebellum': ['Brain - Cerebellum', 'Brain - Cerebellar Hemisphere'],
           'cortex': ['Brain - Cortex'], 'spinal_cord': ['Brain - Spinal Cord (Cervical C-1)']}
HOST, DATASET = 'https://toil.xenahubs.net', 'TcgaTargetGtex_rsem_gene_tpm'
INPUTS = []


def track(p):
    p = Path(p)
    if p not in INPUTS: INPUTS.append(p)
    return p


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ---------------------------------------------------------------- Stage A: public fetch
def fetch():
    X.mkdir(exist_ok=True, parents=True)
    need = ['toil_reference_log2tpm001.tsv.gz', 'toil_samples.tsv', 'ensembl_gc.tsv', 'oncokb_cancer_gene_list.json']
    if all((X / n).exists() for n in need): return
    import certifi, requests
    os.environ['SSL_CERT_FILE'] = certifi.where()
    import xenaPython as xena
    aliases = json.loads((ROOT / 'results/hippo/provenance.json').read_text())['aliases']
    feats = set(json.loads((R / 'lineage/features.json').read_text()))
    pm = pd.read_csv(R / 'normal-cerebellum/gencode.v23.annotation.gene.probemap', sep='\t')
    pm['canonical'] = pm.gene.map(lambda g: aliases.get(g, g)); pm = pm[pm.canonical.isin(feats)]
    ph = pd.read_csv(R / 'normal-cerebellum/TcgaTargetGTEX_phenotype.txt', sep='\t', encoding='latin1')
    cats = sum(REGIONS.values(), [])
    s = ph[(ph['_study'].eq('GTEX') & ph.detailed_category.isin(cats)) |
           (ph['_study'].eq('TCGA') & ph.detailed_category.eq('Mesothelioma') & ph['_sample_type'].eq('Primary Tumor'))].copy()
    s['donor'] = [('-'.join(v.split('-')[:2 if v.startswith('GTEX-') else 3])) for v in s['sample']]
    s = s.sort_values(['detailed_category', 'donor', 'sample']).drop_duplicates(['detailed_category', 'donor'])
    s = s[['sample', 'donor', 'detailed_category']]
    ids, probes = s['sample'].tolist(), pm.id.tolist()

    def one(start):
        b = probes[start:start + 300]
        for attempt in range(4):
            try:
                _, v = xena.dataset_probe_values(HOST, DATASET, ids, b)
                f = pd.DataFrame(v, index=b, columns=ids).apply(pd.to_numeric)
                assert np.isfinite(f.to_numpy()).all(); return f
            except Exception:
                if attempt == 3: raise
                time.sleep(5)
    with ThreadPoolExecutor(3) as pool:
        parts = list(pool.map(one, range(0, len(probes), 300)))
    pd.concat(parts).round(4).rename_axis('id').to_csv(X / need[0], sep='\t')
    s.to_csv(X / need[1], sep='\t', index=False)
    q = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" '
         'uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default">'
         '<Attribute name="ensembl_gene_id"/><Attribute name="percentage_gene_gc_content"/></Dataset></Query>')
    r = requests.get('https://www.ensembl.org/biomart/martservice', params={'query': q}, timeout=170); r.raise_for_status()
    assert r.text.count('\n') > 50000; (X / need[2]).write_text(r.text)
    r = requests.get('https://www.oncokb.org/api/v1/utils/cancerGeneList', timeout=60); r.raise_for_status()
    assert len(r.json()) > 500; (X / need[3]).write_text(json.dumps(r.json()))
    (X / 'fetch_manifest.json').write_text(json.dumps(dict(
        retrieved_utc=pd.Timestamp.now('UTC').isoformat(), xena_host=HOST, xena_dataset=DATASET, samples=len(ids), probes=len(probes),
        gc='Ensembl BioMart hsapiens_gene_ensembl percentage_gene_gc_content (current release)',
        cancer_genes='https://www.oncokb.org/api/v1/utils/cancerGeneList',
        network_payload='Public reference sample IDs and public gene IDs only; no patient file read',
        sha256={n: sha(X / n) for n in need}), indent=2))


# ---------------------------------------------------------------- helpers
def ranks(t):
    """Within-sample average fractional rank (project convention)."""
    return (rankdata(t, axis=1) / t.shape[1]).astype(np.float32)


def sqd(A, B):
    c = B.mean(0); A = (A - c).astype(np.float64); B = (B - c).astype(np.float64)
    return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)


class Space:
    """A reference space (all / top-2000-variance / PCA50 ranks) fitted on references only."""
    def __init__(self, ref_tpm, genes_mask, labels):
        self.mask, self.labels = genes_mask, labels
        x = ranks(ref_tpm[:, genes_mask]); v = x.var(0)
        self.use = np.argsort(v)[-min(2000, x.shape[1]):]
        self.pca = PCA(50, svd_solver='randomized', random_state=SEED).fit(x[:, self.use])
        self.ref = self.project_ranks(x)
        self.cen = {k: a.mean(0) for k, a in self.ref.items()}
        self.cr = {k: (a - self.cen[k]).astype(np.float64) for k, a in self.ref.items()}; self.n2 = {k: (a * a).sum(1) for k, a in self.cr.items()}
        self.loo = {}
        for k, a in self.ref.items():
            d = self.dist(a, k); np.fill_diagonal(d, np.inf); self.loo[k] = np.sqrt(np.partition(d, K - 1, axis=1)[:, K - 1])

    def dist(self, q, k):
        q = (q - self.cen[k]).astype(np.float64)
        return np.maximum((q * q).sum(1)[:, None] + self.n2[k][None] - 2 * q @ self.cr[k].T, 0)

    def project_ranks(self, x): return {'all': x, 'var2000': x[:, self.use], 'pca50': self.pca.transform(x[:, self.use])}

    def query(self, tpm, exclude=None, spaces=('all', 'var2000', 'pca50')):
        q = self.project_ranks(ranks(tpm[:, self.mask])); out = {}
        for k in spaces:
            d = self.dist(q[k], k)
            if exclude is not None: d[np.arange(len(d)), exclude] = np.inf
            o = np.argsort(d, axis=1)[:, :K]
            lab = self.labels[o]; d15 = np.sqrt(d[np.arange(len(d)), o[:, -1]])
            top = [pd.Series(l).value_counts().index[0] for l in lab]
            out[k] = dict(lab=lab, d15=d15, pct=np.array([100 * np.mean(self.loo[k] <= v) for v in d15]),
                          n_meso=(lab == 'MESO').sum(1), top=np.array(top))
        return out


def counts(lab): return ', '.join(f'{n} {l}' for l, n in pd.Series(lab).value_counts().items())
def mix(t, b, f): return (1 - f) * t + f * b


def crossing(fr, med, target):
    """First brain fraction at which the median curve reaches target (linear interpolation)."""
    for i in range(len(fr)):
        if med[i] >= target:
            if i == 0: return float(fr[0])
            return float(fr[i - 1] + (target - med[i - 1]) / (med[i] - med[i - 1]) * (fr[i] - fr[i - 1]))
    return np.nan


# ---------------------------------------------------------------- load
def load():
    aliases = json.loads(track(ROOT / 'results/hippo/provenance.json').read_text())['aliases']
    al = lambda g: aliases.get(g, g)
    meta = pd.read_csv(track(R / 'tcga-umap/sample_selection.tsv'), sep='\t').set_index('th_dataset_id')
    ref = pd.read_csv(track(R / 'tcga-umap/reference_log2tpm1.tsv.gz'), sep='\t', index_col=0).loc[meta.index]
    raw = pd.read_csv(track(ROOT / 'inputs/RNA_CASE.geneTPM_nodup.csv')).set_index('Gene').TPM
    raw.index = [al(g) for g in raw.index]; raw = raw.groupby(level=0).sum()
    genes = np.array(sorted(set(ref.columns) & set(raw.index)))      # patient gene *availability* only
    labels = meta.project.str.replace('TCGA-', '', regex=False).to_numpy()
    T = np.maximum(np.exp2(ref[genes].to_numpy()) - 1, 0)
    # Toil normals (and Toil MESO as a pipeline bridge)
    ts = pd.read_csv(track(X / 'toil_samples.tsv'), sep='\t').set_index('sample')
    tl = pd.read_csv(track(X / 'toil_reference_log2tpm001.tsv.gz'), sep='\t', index_col=0)[ts.index]
    pm = pd.read_csv(track(R / 'normal-cerebellum/gencode.v23.annotation.gene.probemap'), sep='\t').set_index('id')
    lin = np.exp2(tl) - 0.001; zero = (tl - np.log2(.001)).abs() <= .0005
    assert (lin.mask(zero, 0) >= 0).all().all()
    N = lin.mask(zero, 0).groupby(pm.gene.reindex(tl.index).map(al)).sum().T[genes]
    ext = {}
    h = pd.read_csv(track(R / 'hgnc_complete_set.txt'), sep='\t', low_memory=False).dropna(subset=['ensembl_gene_id'])
    e2s = dict(zip(h.ensembl_gene_id, h.symbol))
    def sym(df):
        s = pd.Series([al(e2s[g.split('.')[0]]) if g.split('.')[0] in e2s else None for g in df.index], index=df.index)
        return df[s.notna().values].groupby(s.dropna().values).sum().T
    m = pd.concat([pd.read_csv(track(R / f'MESOMICS_gene_FPKM_matrix_{q}.csv'), index_col=0) for q in ['1_50', '51_100', '101_129']], axis=1)
    m.columns = m.columns.str.replace('FPKM.', '', regex=False)
    clin = pd.read_excel(track(R / 'MESOMICS_TableS2-3_SamplesOverview.xlsx'), header=2).set_index('Sample')
    m = m[[v for v in clin.index if v in m and v != 'MESO_054_T']]
    ext['MESOMICS (MESO)'] = sym(m / m.sum() * 1e6)
    g = pd.read_csv(track(R / 'meso-extra/GSE327166_bulkRNA_TPM_matrix.tsv.gz'), sep='\t', index_col=0)
    gm = pd.read_csv(track(R / 'meso-extra/GSE327166_bulkRNA_sample_metadata.tsv.gz'), sep='\t').set_index('dbgap_id')
    keep = gm.index[gm.case_diagnosis.str.startswith('Mesothelioma', na=False) & gm.prox_slide_histology.isin(['Epithelioid', 'Biphasic', 'Sarcomatoid'])]
    ext['GSE327166 (MESO)'] = sym(g[[c for c in g.columns if c in set(keep)]])
    can = lambda f: f.groupby([al(i) for i in f.index]).sum().T
    ext['GSE183653 (meningioma)'] = can(pd.read_csv(track(R / 'lineage/GSE183653_meningioma_tpm.csv.gz'), index_col=0))
    ext['GSE252291 (meningioma)'] = can(np.exp2(pd.read_csv(track(R / 'lineage/GSE252291_UWFHCC_log2tpm_122823.txt.gz'), sep='\t', index_col=0)) - 1)
    absent = {k: sorted(set(genes) - set(v.columns)) for k, v in ext.items()}
    # Absent symbols in an external matrix: dropped for every sample whenever that cohort is scored.
    ext = {k: v.reindex(columns=genes) for k, v in ext.items()}
    return meta, labels, genes, T, raw.reindex(genes).to_numpy()[None], ts, N, ext, absent, pm, al, raw


def covariates(genes, pm, al):
    ln = pd.read_csv(track(ROOT / 'results/lineage-sensitivity/reference_gene_lengths.tsv'), sep='\t')
    ln['g'] = ln.gene.map(al); ln = ln.sort_values('exon_union').drop_duplicates('g', keep='last').set_index('g').reindex(genes)
    gc = pd.read_csv(track(X / 'ensembl_gc.tsv'), sep='\t').set_axis(['id', 'gc'], axis=1).set_index('id').gc
    p = pm.copy(); p['g'] = p.gene.map(al); p['gc'] = [gc.get(i.split('.')[0], np.nan) for i in p.index]
    gcg = p.groupby('g').gc.mean().reindex(genes)
    okb = {al(d['hugoSymbol']): d for d in json.loads(track(X / 'oncokb_cancer_gene_list.json').read_text())}
    cov = pd.DataFrame({'exon_union': ln.exon_union.to_numpy(float), 'genomic_span': ln.genomic_span.to_numpy(float), 'gc': gcg.to_numpy()}, index=genes)
    cov['cancer_gene'] = [g in okb for g in genes]
    cov['targeted_panel_gene'] = [g in okb and (okb[g]['mSKImpact'] or okb[g]['foundation']) for g in genes]
    cov['cancer_gene_type'] = [okb[g]['geneType'] if g in okb else '' for g in genes]
    return cov


def dummies(v, q=10):
    """Quantile-bin indicators; missing covariate gets its own bin."""
    b = pd.qcut(pd.Series(v), q, labels=False, duplicates='drop').fillna(-1).astype(int)
    return pd.get_dummies(b).to_numpy(float)


def shapley(blocks, Y):
    """Order-averaged share of squared deviation explained by each block (uncentred R2)."""
    names = list(blocks); tot = (Y ** 2).sum(0); r2 = {(): np.zeros(Y.shape[1])}
    for k in range(1, len(names) + 1):
        for c in combinations(names, k):
            U, s, _ = np.linalg.svd(np.column_stack([blocks[n] for n in c]), full_matrices=False)
            U = U[:, s > 1e-8 * s[0]]; r2[c] = ((U.T @ Y) ** 2).sum(0) / tot
    out = {}; n = len(names)
    for a in names:
        rest = [b for b in names if b != a]; v = 0
        for k in range(n):
            w = factorial(k) * factorial(n - k - 1) / factorial(n)
            for c in combinations(rest, k):
                v = v + w * (r2[tuple(x for x in names if x in c or x == a)] - r2[c])
        out[a] = v
    return pd.DataFrame(out), r2[tuple(names)], {a: r2[(a,)] for a in names}


# canonical cell-class genes, fixed a priori from textbook markers (not selected on any data here)
CELL_CLASSES = {
    'granule / cerebellar neuron': ['RBFOX3', 'NEUROD1', 'ZIC1', 'ZIC2', 'GABRA6', 'CBLN1', 'CBLN3', 'PCP2', 'CALB1'],
    'pan-neuronal': ['SNAP25', 'SYT1', 'SYN1', 'STMN2', 'GAD1', 'SLC17A7', 'NRXN1', 'GRIN1'],
    'astrocyte / Bergmann glia': ['GFAP', 'AQP4', 'SLC1A3', 'SLC1A2', 'GJA1', 'ALDH1L1', 'S100B'],
    'oligodendrocyte / myelin': ['MBP', 'PLP1', 'MOG', 'MOBP', 'MAG', 'CNP', 'OPALIN']}


def main():
    O.mkdir(exist_ok=True, parents=True); fetch(); track(Path(__file__)); track(X / 'fetch_manifest.json')
    meta, labels, genes, T, P, ts, N, ext, absent, pm, al, raw = load()
    G = len(genes); projects = sorted(set(labels)); rng = np.random.default_rng(SEED); S = {}   # S = summary
    save = lambda df, n: df.to_csv(O / f'{n}.tsv', sep='\t', index=False, float_format='%.6g')
    cov = covariates(genes, pm, al); is_mt = np.char.startswith(genes.astype(str), 'MT-')
    refmed = np.median(T, axis=0)
    ext = {k: np.where(np.isnan(v.to_numpy()), refmed, v.to_numpy()) for k, v in ext.items()}
    S['external_absent_genes_set_to_TCGA_median'] = {k: len(v) for k, v in absent.items()}

    # --- pipeline bridge: identical donors in Treehouse and Toil
    b = ts[ts.detailed_category.eq('Mesothelioma')]; pos = pd.Series(range(len(meta)), index=meta.study_donor_id)
    dlt = np.abs(np.log2(T[pos[b.donor]] + 1) - np.log2(N.loc[b.index].to_numpy() + 1))
    S['toil_treehouse_bridge'] = dict(n_donors=len(b), genes=G, max_abs_log2_difference=float(dlt.max()))
    assert dlt.max() < .05, 'Tumour and normal references are not on one scale'

    # --- donor split of normal brain; tumour split into signature and simulation sets
    donors = np.array(sorted(ts.donor[ts.detailed_category.str.startswith('Brain')].unique())); rng.shuffle(donors)
    setA = set(donors[:len(donors) // 2])
    brain = {}
    for r, cats in REGIONS.items():
        q = ts[ts.detailed_category.isin(cats)]
        brain[r] = {'A': N.loc[q.index[q.donor.isin(setA)]].to_numpy(), 'B': N.loc[q.index[~q.donor.isin(setA)]].to_numpy()}
    S['normal_brain_samples'] = {r: {k: len(v) for k, v in d.items()} for r, d in brain.items()}
    cbA, cbB = brain['cerebellum']['A'], brain['cerebellum']['B']; cbmean, cbmed = cbA.mean(0), np.median(cbA, axis=0)
    sim = np.concatenate([rng.choice(np.flatnonzero(labels == c), N_SIM_MESO if c == 'MESO' else N_SIM, replace=False) for c in projects])
    slab = labels[sim]; sbr = rng.integers(0, len(cbB), len(sim)); sig = np.setdiff1d(np.arange(len(labels)), sim)
    S['simulated_tumours'] = {'total': len(sim), 'MESO': int((slab == 'MESO').sum()), 'other_projects': 32, 'per_other_project': N_SIM}

    # --- base map: reproduce the published statistic
    allm = np.ones(G, bool); base = Space(T, allm, labels); pat = base.query(P)
    old = json.loads(track(ROOT / 'results/tcga-umap/summary.json').read_text())['spaces']
    for k, o in [('all', 'all_gene_ranks'), ('var2000', 'selected_gene_ranks'), ('pca50', 'PCA50')]:
        assert abs(pat[k]['d15'][0] - old[o]['patient_15th_neighbor_distance']) < 1e-2, k
        assert abs(pat[k]['pct'][0] - old[o]['patient_15th_distance_percentile']) < .2, k
    S['patient_base'] = {k: dict(d15=float(v['d15'][0]), percentile=float(v['pct'][0]), neighbours=counts(v['lab'][0]),
                                 reference_max=float(base.loo[k].max()), reference_median=float(np.median(base.loo[k]))) for k, v in pat.items()}
    print('base', S['patient_base'], flush=True)

    # --- external cohorts on the same map: how far does an ordinary assay change push a known tumour?
    rows = []
    for k, v in ext.items():
        q = base.query(v)
        for s in q: rows.append(dict(cohort=k, space=s, n=len(v), median_d15=np.median(q[s]['d15']), max_d15=q[s]['d15'].max(),
            median_percentile=np.median(q[s]['pct']), share_beyond_every_TCGA=np.mean(q[s]['d15'] > base.loo[s].max()),
            share_at_or_beyond_patient=np.mean(q[s]['d15'] >= pat[s]['d15'][0]), share_MESO_majority=np.mean(q[s]['n_meso'] >= 8),
            share_15of15_MESO=np.mean(q[s]['n_meso'] == 15), patient_MESO_neighbours=int(pat[s]['n_meso'][0]), share_with_at_least_patient_MESO_neighbours=np.mean(q[s]['n_meso'] >= pat[s]['n_meso'][0]), most_common_top_label=pd.Series(q[s]['top']).value_counts().index[0]))
    save(pd.DataFrame(rows), 'external_cohorts_on_map'); print(pd.DataFrame(rows).to_string(), flush=True)

    # ============ 1. distance decomposition
    xr, pr = base.ref['all'].astype(float), ranks(P).astype(float)[0]; M = np.flatnonzero(labels == 'MESO'); xm = xr[M]
    d = sqd(xm, xm); np.fill_diagonal(d, np.inf); nn = np.argsort(d, axis=1)[:, :K]
    typical = np.mean([((xm[i] - xm[nn[i]]) ** 2).mean(0) for i in range(len(M))], axis=0)
    pn = np.argsort(sqd(pr[None], xm)[0])[:K]; pdv = ((pr - xm[pn]) ** 2).mean(0); excess = pdv - typical
    cen = xm.mean(0); delta = pr - cen; loo_cen = (xm.sum(0) - xm) / (len(M) - 1); dm = xm - loo_cen
    cenex = delta ** 2 - (dm ** 2).mean(0)
    pmed = np.array([np.log2(np.median(T[labels == c], axis=0) + 1) for c in projects if c not in NEURAL])
    cov['cerebellum_minus_tumour_log2'] = np.log2(cbmed + 1) - np.median(pmed, axis=0)
    cov['brain_high'] = (cov.cerebellum_minus_tumour_log2 >= 2) & (cbmed >= 5)
    er = {k: ranks(v).astype(float) for k, v in ext.items()}
    shifts = {'GSE327166 minus TCGA (MESO)': er['GSE327166 (MESO)'].mean(0) - cen, 'MESOMICS minus TCGA (MESO)': er['MESOMICS (MESO)'].mean(0) - cen,
              'GSE252291 minus GSE183653 (meningioma)': er['GSE252291 (meningioma)'].mean(0) - er['GSE183653 (meningioma)'].mean(0)}
    ms = np.max([np.abs(v) for v in shifts.values()], axis=0); cov['cross_assay_shift'] = ms
    cov['cross_assay_unstable'] = ms >= np.quantile(ms, .75)
    ext_ = lambda c: (cov[c] <= cov[c].quantile(.1)) | (cov[c] >= cov[c].quantile(.9)) | cov[c].isna()
    cov['length_GC_extreme'] = ext_('exon_union') | ext_('gc')
    assay = cov.cancer_gene | cov.cross_assay_unstable | cov.length_GC_extreme
    cats = {'(i) brain-high': cov.brain_high, '(ii) assay-prone, not brain-high': ~cov.brain_high & assay, '(iii) everything else': ~cov.brain_high & ~assay,
            'overlapping: cancer-gene list': cov.cancer_gene, 'overlapping: cross-assay unstable': cov.cross_assay_unstable,
            'overlapping: length/GC extreme': cov.length_GC_extreme, 'overlapping: assay-prone incl. brain-high': assay,
            'brain-high, patient above MESO': cov.brain_high & (delta > 0), 'brain-high, patient below MESO': cov.brain_high & (delta <= 0)}
    dec = pd.DataFrame([dict(category=k, genes=int(m.sum()), gene_share=m.mean(), excess_share_vs_15_nearest_MESO=excess[m].sum() / excess.sum(),
                             excess_share_vs_MESO_centroid=cenex[m].sum() / cenex.sum(), fold_over_gene_share=excess[m].sum() / excess.sum() / m.mean(),
                             mean_signed_rank_deviation=delta[m].mean()) for k, m in cats.items()])
    save(dec, 'distance_excess_by_category'); print(dec.to_string(), flush=True)
    so = np.sort(excess)[::-1]
    S['excess'] = dict(patient_mean_sq_distance_to_15_nearest_MESO=float(pdv.sum()), typical_MESO_value=float(typical.sum()), excess=float(excess.sum()),
                       share_from_top_100_genes=float(so[:100].sum() / excess.sum()), share_from_top_1000_genes=float(so[:1000].sum() / excess.sum()),
                       n_genes_for_half=int(np.argmax(np.cumsum(so) >= excess.sum() / 2) + 1))
    gt = cov.copy(); gt.insert(0, 'gene', genes); gt['patient_tpm'] = P[0]; gt['patient_rank'] = pr; gt['MESO_mean_rank'] = cen; gt['signed_rank_deviation'] = delta
    gt['excess_sq_distance'] = excess; gt['cerebellum_median_tpm'] = cbmed; gt['MESO_median_tpm'] = np.median(T[M], axis=0)
    gt.sort_values('excess_sq_distance', ascending=False).to_csv(O / 'gene_contributions.tsv.gz', sep='\t', index=False, float_format='%.5g')
    save(gt.sort_values('excess_sq_distance', ascending=False).head(200), 'top200_genes')

    # order-averaged regression of the signed deviation on covariate blocks
    mm = ranks(T[M]).mean(0); brainblock = np.column_stack([ranks(mix(T[M], cbmean, f)).mean(0) - mm for f in (.1, .3, .5)])
    def blocks(skip=()):
        return {'brain mixing': brainblock, 'gene length and GC': np.column_stack([dummies(cov.exon_union), dummies(cov.genomic_span), dummies(cov.gc)]),
                'cancer-gene list': cov.cancer_gene.to_numpy(float)[:, None], 'cross-assay shift': np.column_stack([v for k, v in shifts.items() if not any(s in k for s in skip)]),
                'expression level (noise / compression)': dummies(cen, 20)}
    groups = [('Patient', delta[None], ()), ('TCGA MESO (leave-one-out)', dm, ()), ('GSE327166 MESO', er['GSE327166 (MESO)'] - cen, ('GSE327166',)), ('MESOMICS MESO', er['MESOMICS (MESO)'] - cen, ('MESOMICS',))]
    rows = []
    for n, Y, skip in groups:
        sh, full, alone = shapley(blocks(skip), Y.T); tot = (Y ** 2).sum(1)
        for a in sh: rows.append(dict(group=n, n=len(Y), block=a, median_share=sh[a].median(), q05=sh[a].quantile(.05), q95=sh[a].quantile(.95), median_alone=np.median(alone[a])))
        rows.append(dict(group=n, n=len(Y), block='unexplained', median_share=np.median(1 - full), q05=np.quantile(1 - full, .05), q95=np.quantile(1 - full, .95)))
        rows.append(dict(group=n, n=len(Y), block='total squared distance to MESO centroid', median_share=np.median(tot), q05=np.quantile(tot, .05), q95=np.quantile(tot, .95)))
    shap = pd.DataFrame(rows); save(shap, 'deviation_regression_shares'); print(shap.to_string(), flush=True)

    # Is a cancer-gene probe set over-represented? List is external; signal is adjusted for expression level.
    lev = pd.qcut(pd.Series(cen).rank(method='first'), 20, labels=False).to_numpy(); rows = []
    ctype = cov.cancer_gene_type.fillna('').to_numpy()
    tests = {'all cancer genes': cov.cancer_gene.to_numpy(), 'oncogenes': ctype == 'ONCOGENE', 'tumour suppressors': ctype == 'TSG', 'targeted-panel genes': cov.targeted_panel_gene.to_numpy()}
    def panel(Y, m):
        r = Y - np.column_stack([Y[:, (lev == l) & ~cov.cancer_gene.to_numpy()].mean(1) for l in range(20)])[:, lev]; return r[:, m].mean(1)
    for t, m in tests.items():
        ps = panel(delta[None], m)[0]
        for n, Y, _ in groups[1:] + [('All TCGA tumours', xr - cen, ()), ('GSE183653 meningioma', er['GSE183653 (meningioma)'] - cen, ()), ('GSE252291 meningioma', er['GSE252291 (meningioma)'] - cen, ())]:
            v = panel(Y, m); rows.append(dict(gene_set=t, genes=int(m.sum()), patient=ps, comparison=n, n=len(v), median=np.median(v), max=v.max(), n_at_or_above_patient=int((v >= ps).sum())))
    pan = pd.DataFrame(rows); save(pan, 'cancer_gene_elevation'); print(pan.to_string(), flush=True)
    nbr = np.quantile(np.vstack([brain[r]['A'] for r in REGIONS]), .95, axis=0)
    silent = (nbr < 1) & (np.max([np.quantile(T[labels == c], .95, axis=0) for c in projects], axis=0) < 1); S['silent_genes'] = int(silent.sum())
    qc = []
    for n, v in [('Patient', P), ('TCGA (all)', T), ('TCGA MESO', T[M])] + list(ext.items()):
        qc.append(dict(group=n, n=len(v), median_zero_genes=np.median((v == 0).sum(1)), min_zero_genes=(v == 0).sum(1).min(), max_zero_genes=(v == 0).sum(1).max(),
                       median_MT_share=np.median(v[:, is_mt].sum(1) / v.sum(1)), median_cancer_gene_share=np.median(v[:, cov.cancer_gene].sum(1) / v.sum(1)), max_cancer_gene_share=(v[:, cov.cancer_gene].sum(1) / v.sum(1)).max(),
                       silent_genes=int(silent.sum()), median_share_silent_genes_over_1TPM=np.median((v[:, silent] > 1).mean(1)), max_share_silent_genes_over_1TPM=(v[:, silent] > 1).mean(1).max()))
    save(pd.DataFrame(qc), 'profile_qc'); print(pd.DataFrame(qc).to_string(), flush=True)

    # ============ 2. mixtures
    rows, curves, conf, d_by = [], [], [], {}
    for f in FRACTIONS:
        q = base.query(mix(T[sim], cbB[sbr], f), exclude=sim)
        for s in q:
            v = q[s]
            for i in range(len(sim)): rows.append(dict(space=s, brain_fraction=f, tumour=meta.index[sim[i]], project=slab[i], d15=v['d15'][i], percentile=v['pct'][i],
                                                       top_label=v['top'][i], n_same=int((v['lab'][i] == slab[i]).sum()), n_MESO=int(v['n_meso'][i])))
    mx = pd.DataFrame(rows); mx.to_csv(O / 'mixture_samples.tsv.gz', sep='\t', index=False, float_format='%.6g')
    nonm = [c for c in projects if c != 'MESO']
    for (s, f), q in mx.groupby(['space', 'brain_fraction']):
        t = pat[s]['d15'][0]
        for g, w in [('MESO', q.project.eq('MESO')), ('non-MESO, non-neural', ~q.project.isin(['MESO'] + NEURAL)), ('neural (GBM, LGG, PCPG)', q.project.isin(NEURAL))]:
            z = q[w]; lost = z[z.top_label != z.project]
            curves.append(dict(space=s, group=g, brain_fraction=f, n=len(z), median_d15=z.d15.median(), q05_d15=z.d15.quantile(.05), q95_d15=z.d15.quantile(.95), patient_d15=t,
                share_reaching_patient_d15=(z.d15 >= t).mean(), top_label_correct=(z.top_label == z.project).mean(), median_same_label_neighbours=z.n_same.median(),
                share_MESO_majority=(z.n_MESO >= 8).mean(), share_13plus_MESO=(z.n_MESO >= 13).mean(), share_15of15_MESO=(z.n_MESO == 15).mean(),
                most_common_wrong_labels='; '.join(f'{a}:{b}' for a, b in lost.top_label.value_counts().head(4).items())))
    cur = pd.DataFrame(curves); save(cur, 'mixture_curves'); print(cur[cur.space != 'var2000'].drop(columns=['q05_d15', 'q95_d15']).to_string(), flush=True)
    cr = []
    for (s, c), q in mx.groupby(['space', 'project']):
        med = q.groupby('brain_fraction').d15.median(); acc = (q.top_label == q.project).groupby(q.brain_fraction).mean()
        cr.append(dict(space=s, project=c, n=int(q.tumour.nunique()), median_d15_f0=med.iloc[0], patient_d15=pat[s]['d15'][0], fraction_where_median_reaches_patient=crossing(FRACTIONS, med.to_numpy(), pat[s]['d15'][0]),
                       max_fraction_with_top_label_correct_ge_80pct=max([f for f in FRACTIONS if (acc[[g for g in FRACTIONS if g <= f]] >= .8).all()], default=np.nan)))
    save(pd.DataFrame(cr), 'mixture_crossing_by_project')
    # already-cross-assay mesotheliomas plus brain (cross-pipeline sum: indicative only)
    rows = []
    for k in ['GSE327166 (MESO)', 'MESOMICS (MESO)']:
        v = ext[k] * (T.sum(1).mean() / ext[k].sum(1, keepdims=True)); br = cbB[rng.integers(0, len(cbB), len(v))]
        for f in FRACTIONS:
            q = base.query(mix(v, br, f))
            for s in q: rows.append(dict(cohort=k, space=s, brain_fraction=f, n=len(v), median_d15=np.median(q[s]['d15']), share_reaching_patient_d15=np.mean(q[s]['d15'] >= pat[s]['d15'][0]), share_MESO_majority=np.mean(q[s]['n_meso'] >= 8)))
    xmix = pd.DataFrame(rows); save(xmix, 'external_meso_mixture_curves'); print(xmix[xmix.space == 'all'].to_string(), flush=True)

    # ============ 3. brain fraction
    use = ~is_mt & ~cov.cancer_gene.to_numpy()          # denominators exclude mitochondrial and cancer-list genes
    nz = lambda v, u=use: v / v[:, u].sum(1, keepdims=True) * 1e6
    p95 = np.max([np.quantile(nz(T[sig])[labels[sig] == c], .95, axis=0) for c in projects if c not in NEURAL], axis=0)
    marks = {}
    for r in REGIONS:
        md = np.median(nz(brain[r]['A']), axis=0); marks[r] = (np.flatnonzero(use & (md >= 20) & (p95 <= .02 * md)), md)
    def ratio(v, r='cerebellum'):
        i, md = marks[r]; return nz(v)[:, i] / md[i]
    sigm = np.column_stack([nz(cbA).mean(0)] + [nz(T[sig][labels[sig] == c]).mean(0) for c in projects])
    w = 1 / (sigm.max(1) + 10); A = (sigm * w[:, None])[use]; Q_, R_ = np.linalg.qr(A)
    def nn_est(v):
        y = (nz(v) * w)[:, use]; out = []
        for a in y: c, _ = nnls(R_, Q_.T @ a); out.append(c[0] / c.sum())
        return np.array(out)
    sig3 = np.column_stack([nz(brain[r]['A']).mean(0) for r in REGIONS] + [sigm[:, 1:]]); w3 = 1 / (sig3.max(1) + 10)
    Q3, R3 = np.linalg.qr((sig3 * w3[:, None])[use])
    def nn3(v): return np.array([(lambda c: c / c.sum())(nnls(R3, Q3.T @ a)[0])[:3] for a in (nz(v) * w3)[:, use]])
    cmd = marks['cerebellum'][1]; loose = np.flatnonzero(use & (cmd >= 20) & (p95 <= .10 * cmd))
    ests = {'marker ratio': lambda v: np.median(ratio(v), axis=1), 'marker ratio, loose rule': lambda v: np.median(nz(v)[:, loose] / cmd[loose], axis=1),
            'NNLS, 33 tumour centroids + cerebellum': nn_est, 'NNLS, 33 centroids + 3 brain regions (sum)': lambda v: nn3(v).sum(1)}
    rows = []
    for f in FRACTIONS:
        for src, pool in [('cerebellum', cbB), ('spinal_cord', brain['spinal_cord']['B']), ('cortex', brain['cortex']['B'])]:
            if src != 'cerebellum' and f not in (0, .1, .3, .5): continue
            v = mix(T[sim], pool[sbr % len(pool)], f)
            for e, fn in ests.items(): rows += [dict(mixed_tissue=src, true_fraction=f, estimator=e, project=c, estimate=z) for c, z in zip(slab, fn(v))]
    ev = pd.DataFrame(rows); ev.to_csv(O / 'brain_estimator_samples.tsv.gz', sep='\t', index=False, float_format='%.5g')
    ev['neural'] = ev.project.isin(NEURAL)
    es = ev.groupby(['mixed_tissue', 'estimator', 'neural', 'true_fraction']).estimate.agg(n='size', median='median', q05=lambda z: z.quantile(.05), q95=lambda z: z.quantile(.95)).reset_index()
    es['bias'] = es['median'] - es.true_fraction; save(es, 'brain_estimator_validation'); print(es.to_string(), flush=True)
    rows = []; bt = np.random.default_rng(SEED)
    for r in REGIONS:
        z = ratio(P, r)[0]; bs = np.median(z[bt.integers(0, len(z), (4000, len(z)))], axis=1)
        rows.append(dict(estimator=f'marker ratio, {r} markers', n_markers=len(z), estimate=np.median(z), boot_lo=np.quantile(bs, .025), boot_hi=np.quantile(bs, .975),
                         marker_q10=np.quantile(z, .1), marker_q25=np.quantile(z, .25), marker_q75=np.quantile(z, .75), marker_q90=np.quantile(z, .9), aggregate_ratio=(nz(P)[0, marks[r][0]].sum() / marks[r][1][marks[r][0]].sum())))
    rows.append(dict(estimator='NNLS, 33 tumour centroids + cerebellum', n_markers=int(use.sum()), estimate=nn_est(P)[0]))
    z = (nz(P)[:, loose] / cmd[loose])[0]; bs = np.median(z[bt.integers(0, len(z), (4000, len(z)))], axis=1)
    rows.append(dict(estimator='marker ratio, cerebellum markers, loose rule', n_markers=len(z), estimate=np.median(z), boot_lo=np.quantile(bs, .025), boot_hi=np.quantile(bs, .975),
                     marker_q10=np.quantile(z, .1), marker_q25=np.quantile(z, .25), marker_q75=np.quantile(z, .75), marker_q90=np.quantile(z, .9), aggregate_ratio=nz(P)[0, loose].sum() / cmd[loose].sum()))
    n3 = nn3(P)[0]; rows.append(dict(estimator='NNLS, 33 centroids + 3 brain regions (sum)', n_markers=int(use.sum()), estimate=n3.sum()))
    S['patient_NNLS_by_region'] = dict(zip(REGIONS, map(float, n3)))
    pe = pd.DataFrame(rows)
    rows = []
    for c, gs in CELL_CLASSES.items():
        for g in gs:
            if g not in set(genes): continue
            i = int(np.flatnonzero(genes == g)[0]); rows.append(dict(cell_class=c, gene=g, patient_tpm=P[0, i], **{f'{r}_median_tpm': np.median(brain[r]['A'][:, i]) for r in REGIONS},
                ratio_to_cerebellum=nz(P)[0, i] / marks['cerebellum'][1][i] if marks['cerebellum'][1][i] >= 5 else np.nan, TCGA_MESO_q95_tpm=np.quantile(T[M][:, i], .95)))
    cc = pd.DataFrame(rows); save(cc, 'cell_class_markers'); print(cc.to_string(), flush=True)
    mk = pd.DataFrame({'gene': genes[marks['cerebellum'][0]], 'cerebellum_median_tpm': marks['cerebellum'][1][marks['cerebellum'][0]], 'patient_ratio': ratio(P)[0]}); save(mk, 'cerebellum_marker_ratios')

    # ============ 4. ask again
    # brain-matched references: every TCGA tumour mixed with the mean cerebellum profile
    prof = []
    for f in [0, .01, .02, .03, .05, .075, .1, .15, .2, .3, .4, .5]:
        rf = ranks(mix(T, cbmean, f)); sd = sqd(pr[None], rf)[0]; dd = np.sqrt(sd)
        for c in projects: prof.append(dict(brain_fraction=f, project=c, n=int((labels == c).sum()), distance_to_centroid=float(np.sqrt(((pr - rf[labels == c].mean(0)) ** 2).sum())), median_of_5_nearest=float(np.median(np.sort(dd[labels == c])[:5]))))
    prof = pd.DataFrame(prof); save(prof, 'brain_matched_centroid_profile')
    bestf = prof[prof.project == 'MESO'].set_index('brain_fraction').distance_to_centroid.idxmin()
    pe = pd.concat([pe, pd.DataFrame([dict(estimator='best-fitting fraction, MESO centroid + cerebellum (rank distance)', estimate=bestf)])]); save(pe, 'patient_brain_fraction'); print(pe.to_string(), flush=True)
    f_hat = float(pe.estimate.iloc[0]); f_hi = float(np.nanmax([pe.estimate.max(), pe.marker_q90.max()]))
    f_c = max(.05, round(f_hat, 2)); f_u = min(.5, max(round(f_hi, 2), f_c + .05)); S['control_fractions'] = dict(central=f_c, upper=f_u)

    neg = nbr < 1
    # added after the first run, when 'brain-negligible' proved to be mostly tumour-silent genes; definition still uses references only
    expressed = np.max([np.median(T[labels == c], axis=0) for c in projects if c not in NEURAL], axis=0) >= 10
    na = ~cov.cancer_gene.to_numpy(); st = ~cov.cross_assay_unstable.to_numpy(); lg = ~cov.length_GC_extreme.to_numpy(); nb = ~cov.brain_high.to_numpy()
    scen = {'all genes': (allm, 0), 'no brain-high genes': (nb, 0), 'brain-negligible genes only': (neg, 0), 'brain-negligible, tumour-expressed genes (post hoc)': (neg & expressed, 0), 'brain-matched references (central)': (allm, f_c), 'brain-matched references (upper)': (allm, f_u),
            'no cancer-list genes': (na, 0), 'cross-assay-stable genes': (st, 0), 'mid length and GC': (lg, 0), 'all assay filters': (na & st & lg, 0),
            'all assay filters + brain-matched (central)': (na & st & lg, f_c), 'all assay filters + brain-negligible': (na & st & lg & neg, 0)}
    for i in range(3): scen[f'random genes, size of all assay filters #{i + 1}'] = (np.isin(np.arange(G), rng.choice(G, int((na & st & lg).sum()), replace=False)), 0)
    rows, ctr, cent = [], [], []
    for name, (m, f) in scen.items():
        sp = base if name == 'all genes' else Space(mix(T, cbmean, f) if f else T, m, labels)
        if name == 'brain-negligible genes only': sp_neg = sp
        q = sp.query(P); r_ = sp.ref['all'].astype(float); pp = ranks(P[:, m]).astype(float)[0]
        cs = np.array([r_[labels == c].mean(0) for c in projects]); dc = np.sqrt(((pp - cs) ** 2).sum(1)); o = np.argsort(dc); im = projects.index('MESO')
        for j, a in enumerate(o[:6]): cent.append(dict(scenario=name, genes=int(m.sum()), rank=j + 1, project=projects[a], distance=dc[a]))
        margin = (np.delete(dc, im).min() - dc[im]) / dc[im]
        for s in q: rows.append(dict(scenario=name, genes=int(m.sum()), space=s, neighbours=counts(q[s]['lab'][0]), n_MESO=int(q[s]['n_meso'][0]), d15=q[s]['d15'][0], d15_percentile=q[s]['pct'][0],
                d15_over_reference_median=q[s]['d15'][0] / np.median(sp.loo[s]), d15_over_reference_max=q[s]['d15'][0] / sp.loo[s].max(), nearest_centroid=projects[o[0]], nearest_non_MESO_centroid=[projects[a] for a in o if a != im][0], MESO_centroid_margin=margin))
        if name.startswith('random'): continue
        for tag, v, truth, ex in [(f'tumour + {f_c:.0%} cerebellum', mix(T[sim], cbB[sbr], f_c), slab, sim), (f'tumour + {f_u:.0%} cerebellum', mix(T[sim], cbB[sbr], f_u), slab, sim)] + [(k, v, np.repeat(k, len(v)), None) for k, v in ext.items()]:
            qq = sp.query(v, exclude=ex); vr = ranks(v[:, m]).astype(float); dcs = np.sqrt(sqd(vr, cs)); mg = (np.delete(dcs, im, 1).min(1) - dcs[:, im]) / dcs[:, im]
            for g, w in ([('MESO', truth == 'MESO'), ('non-MESO, non-neural', ~np.isin(truth, ['MESO'] + NEURAL)), ('neural', np.isin(truth, NEURAL))] if ex is not None else [(tag, np.ones(len(v), bool))]):
                for s in qq: ctr.append(dict(scenario=name, sample_set=tag, group=g, space=s, n=int(w.sum()), true_label_top=np.mean(qq[s]['top'][w] == truth[w]) if ex is not None else np.nan, median_percentile=np.median(qq[s]['pct'][w]),
                        n_MESO_majority=int((qq[s]['n_meso'][w] >= 8).sum()), n_13plus_MESO=int((qq[s]['n_meso'][w] >= 13).sum()), max_MESO_neighbours=int(qq[s]['n_meso'][w].max()),
                        n_centroid_margin_at_or_above_patient=int((mg[w] >= margin).sum()), median_centroid_margin=np.median(mg[w])))
        print(name, int(m.sum()), {s: (counts(q[s]['lab'][0]), round(float(q[s]['pct'][0]), 1)) for s in q}, 'margin %.3f' % margin, flush=True)
    res = pd.DataFrame(rows); save(res, 'patient_neighbours_by_scenario'); save(pd.DataFrame(cent), 'nearest_centroids_by_scenario'); ctr = pd.DataFrame(ctr); save(ctr, 'controls_by_scenario')
    print(ctr[ctr.space == 'all'].to_string(), flush=True)

    # stress test: does pushing a non-MESO tumour off the map make it look like MESO?
    L = lambda v: np.log2(v + 1); un = lambda l: np.maximum(np.exp2(l) - 1, 0)
    sh_meso = L(ext['GSE327166 (MESO)']).mean(0) - L(T[M]).mean(0); sh_men = L(ext['GSE252291 (meningioma)']).mean(0) - L(ext['GSE183653 (meningioma)']).mean(0)
    bl = L(mix(T[sim], cbB[sbr], f_c)); eps = rng.standard_normal(bl.shape); cg = cov.cancer_gene.to_numpy(float); common = rng.standard_normal(G)
    pert = {'none': 0 * bl}
    for s in (1, 2, 3, 4): pert[f'independent noise, SD {s} log2'] = s * eps
    for s in (1, 2, 3, 4): pert[f'one shared random gene bias, SD {s} log2'] = s * common[None]
    for s in (1, 2, 4): pert[f'meningioma between-study shift x{s}'] = s * sh_men[None]; pert[f'mesothelioma between-study shift x{s}'] = s * sh_meso[None]
    for s in (2, 4): pert[f'cancer-list genes x{2 ** s}'] = s * cg[None]
    pert = {n: un(np.where(bl > 0, bl + e, 0)) for n, e in pert.items()}
    # background floor: every gene receives log-normal signal (as from genomic DNA or mis-assigned reads); composite adds the rest
    floor = np.exp2(rng.normal(0, 1.5, bl.shape))
    for s in (.3, 1, 3): pert[f'background floor, median {s:g} TPM'] = un(bl) + s * floor
    for s in (1, 2, 3): pert[f'composite: floor 1 TPM + cancer-list x8 + independent noise SD {s}'] = un(L(un(bl) + floor) + 3 * cg[None] + s * eps)
    rows = []; pneg = sp_neg.query(P)
    runs = [(n, e, 'all genes', base, pat) for n, e in pert.items()] + [(n, e, 'brain-negligible genes only', sp_neg, pneg) for n, e in pert.items() if n == 'none' or 'floor' in n]
    for n, e, gs, sp, pt in runs:
        q = sp.query(e, exclude=sim)
        for s in q:
            for g, w in [('MESO', slab == 'MESO'), ('non-MESO', slab != 'MESO')]:
                v = q[s]; rows.append(dict(gene_set=gs, perturbation=n, space=s, group=g, n=int(w.sum()), median_d15=np.median(v['d15'][w]), d15_over_patient=np.median(v['d15'][w]) / pt[s]['d15'][0], true_label_top=np.mean(v['top'][w] == slab[w]),
                    n_MESO_majority=int((v['n_meso'][w] >= 8).sum()), n_13plus_MESO=int((v['n_meso'][w] >= 13).sum()), common_wrong='; '.join(f'{a}:{b}' for a, b in pd.Series(v['top'][w & (v['top'] != slab)]).value_counts().head(4).items()),
                    projects_called_MESO='; '.join(f'{a}:{b}' for a, b in pd.Series(slab[w & (v['n_meso'] >= 8)]).value_counts().head(5).items())))
    stress = pd.DataFrame(rows); save(stress, 'off_map_stress_test'); print(stress[(stress.space == 'all')].to_string(), flush=True)

    plots(S, pat, dec, shap, mx, cur, xmix, es, ev, pe, mk, cc, res, ctr, stress, f_c, f_u)
    (O / 'summary.json').write_text(json.dumps(S, indent=2, default=float))
    man = dict(date='2026-12-28', seed=SEED, neighbours=K, fractions=FRACTIONS, python=sys.version, numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__, sklearn=sklearn.__version__,
               network='Stage A only, public references; skipped when references/outlier/ is populated', patient_used_for_fitting_or_selection=False, input_sha256={str(p.relative_to(ROOT)): sha(p) for p in INPUTS},
               output_sha256={p.name: sha(p) for p in sorted(O.iterdir()) if p.name != 'manifest.json'})
    (O / 'manifest.json').write_text(json.dumps(man, indent=2)); print('done', flush=True)


def plots(S, pat, dec, shap, mx, cur, xmix, es, ev, pe, mk, cc, res, ctr, stress, f_c, f_u):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    BL, OR, AQ, INK, MUT, GR = '#257de0', '#f47230', '#00b894', '#191919', '#666666', '#e7e7e7'
    plt.rcParams.update({'font.size': 9.5, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': MUT,
                         'axes.titlesize': 10.5, 'axes.titlelocation': 'left', 'axes.titlecolor': INK, 'legend.frameon': False, 'text.color': INK, 'svg.fonttype': 'none'})
    def end(fig, n, cap): fig.text(.01, .005, cap, fontsize=8, color=MUT, va='bottom'); fig.savefig(O / n, dpi=170); plt.close(fig)
    # 1 decomposition
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.4)); d = dec.iloc[:6].iloc[::-1]; y = np.arange(len(d)); a = ax[0]
    a.barh(y + .19, d.excess_share_vs_15_nearest_MESO * 100, .34, color=BL, label='share of excess squared distance'); a.barh(y - .19, d.gene_share * 100, .34, color='#c2c2c2', label='share of genes (expected if no enrichment)')
    for i, (e, g) in enumerate(zip(d.excess_share_vs_15_nearest_MESO, d.gene_share)): a.text(e * 100 + .8, i + .19, f'{e:.0%}', va='center', fontsize=9); a.text(g * 100 + .8, i - .19, f'{g:.0%}', va='center', fontsize=9, color=MUT)
    a.set_yticks(y, [c.replace('overlapping: ', 'subset: ') for c in d.category]); a.set_xlabel('percent'); a.set_xlim(0, 70); a.legend(loc='upper center', bbox_to_anchor=(.45, -.12), ncol=2, fontsize=8.5)
    a.set_title(f'A. Which genes carry the excess distance? (17,733 genes)\nRows (i)-(iii) partition the genes; subsets overlap')
    a = ax[1]; bl = [b for b in shap.block.unique() if not b.startswith('total')]; gs = list(shap.group.unique()); cols = dict(zip(bl, [BL, OR, AQ, '#f2a600', '#ee7fac', '#e7e7e7'])); left = np.zeros(len(gs))
    tot = [float(shap[(shap.group == g) & shap.block.str.startswith('total')].median_share.iloc[0]) for g in gs]
    for b in bl:
        v = np.array([float(shap[(shap.group == g) & (shap.block == b)].median_share.iloc[0]) for g in gs]) * tot; a.barh(np.arange(len(gs))[::-1], v, .55, left=left, color=cols[b], edgecolor='white', linewidth=1.2, label=b); left += v
    a.set_yticks(np.arange(len(gs))[::-1], [f'{g}\n(n={int(shap[shap.group == g].n.iloc[0])})' for g in gs]); a.set_xlabel('squared rank distance to the TCGA MESO centroid (cohort rows: medians)'); a.legend(fontsize=8.5, loc='upper center', bbox_to_anchor=(.42, -.12), ncol=3)
    a.set_title('B. Deviation from the MESO centroid\nOrder-averaged regression shares'); fig.tight_layout(rect=(0, .04, 1, 1))
    end(fig, 'distance_decomposition.png', 'Gene categories come from references and external lists only. Cohort rows omit their own cohort shift from the cross-assay block. Component medians need not add exactly to the median total.')
    # 2 mixtures
    fig, ax = plt.subplots(1, 3, figsize=(16, 5.2)); C = {'MESO': BL, 'non-MESO, non-neural': OR}
    for a, s, t in [(ax[0], 'all', 'A. All 17,733 gene ranks'), (ax[1], 'pca50', 'B. 50 principal components')]:
        for g, c in C.items():
            q = cur[(cur.space == s) & (cur.group == g)]; a.plot(q.brain_fraction, q.median_d15, color=c, lw=2, label=f'{g} (n={q.n.iloc[0]})'); a.fill_between(q.brain_fraction, q.q05_d15, q.q95_d15, color=c, alpha=.15, lw=0)
        a.axhline(pat[s]['d15'][0], color=INK, lw=1.6, ls='--'); a.text(.8, pat[s]['d15'][0], 'patient', ha='right', va='bottom', fontweight='bold'); a.set_ylim(0, None); a.grid(axis='y', color=GR); a.set_axisbelow(True)
        a.set_xlabel('cerebellum fraction of RNA (linear TPM)'); a.set_ylabel('distance to 15th nearest reference tumour'); a.set_title(t + '\nmedian, 5th-95th percentile'); a.legend(loc='lower right', fontsize=8.5)
    a = ax[2]; q = cur[(cur.space == 'all')]; z = q[q.group == 'MESO']; w = q[q.group == 'non-MESO, non-neural']
    a.plot(z.brain_fraction, z.top_label_correct * 100, color=BL, lw=2, label='MESO: top label still MESO'); a.plot(w.brain_fraction, w.top_label_correct * 100, color=OR, lw=2, label='non-MESO: top label still correct')
    a.plot(w.brain_fraction, w.share_MESO_majority * 100, color=OR, lw=2, ls=':', label='non-MESO: MESO majority (false MESO)'); a.grid(axis='y', color=GR); a.set_axisbelow(True); a.legend(fontsize=8.5, loc='center left', bbox_to_anchor=(0, .3))
    a.set_xlabel('cerebellum fraction of RNA (linear TPM)'); a.set_ylabel('percent of simulated tumours'); a.set_title('C. Do neighbours keep the true label? (all genes)\nErrors go to glioma, not to MESO'); fig.tight_layout(rect=(0, .04, 1, 1))
    end(fig, 'brain_mixture_control.png', 'Real TCGA tumours (40 MESO, 15 from each other project) mixed with real GTEx cerebellum from held-out donors; each source tumour is removed from its own neighbour search. GBM, LGG and PCPG not shown.')
    # 3 brain fraction
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.2)); a = ax[0]; a.plot([0, .8], [0, .8], color='#c2c2c2', lw=1)
    for (e, c) in [('marker ratio', BL), ('marker ratio, loose rule', AQ), ('NNLS, 33 tumour centroids + cerebellum', OR)]:
        q = es[(es.mixed_tissue == 'cerebellum') & (es.estimator == e) & ~es.neural]; a.plot(q.true_fraction, q['median'], color=c, lw=2, label=e); a.fill_between(q.true_fraction, q.q05, q.q95, color=c, alpha=.13, lw=0)
    a.set_xlabel('true cerebellum fraction'); a.set_ylabel('estimated fraction'); a.legend(fontsize=8.5); a.grid(color=GR); a.set_axisbelow(True); a.set_title(f'A. Estimators on simulated mixtures\nmedian, 5th-95th percentile; n={int(es[(es.mixed_tissue == "cerebellum") & ~es.neural].n.iloc[0])} non-neural tumours per fraction')
    a = ax[1]; k = cc.dropna(subset=['ratio_to_cerebellum']); cl = list(CELL_CLASSES)
    for i, c in enumerate(cl):
        v = k[k.cell_class == c]; yy = len(cl) - 1 - i; a.scatter(v.ratio_to_cerebellum * 100, yy + np.linspace(-.36, .36, len(v)), s=42, color=BL, edgecolor='white', zorder=3)
        for x_, y_, g in zip(v.ratio_to_cerebellum * 100, yy + np.linspace(-.36, .36, len(v)), v.gene): a.text(x_ * 1.09, y_, g, fontsize=7.5, va='center', color=MUT)
        a.plot([v.ratio_to_cerebellum.median() * 100] * 2, [yy - .42, yy + .42], color=INK, lw=2)
    a.set_xscale('log'); a.set_xticks([.3, 1, 3, 10, 30, 100], ['0.3%', '1%', '3%', '10%', '30%', '100%']); a.set_yticks(range(len(cl)), [f'{c}\n(n={int((k.cell_class == c).sum())})' for c in cl[::-1]]); a.grid(axis='x', color=GR); a.set_axisbelow(True)
    a.set_xlabel('patient level as percent of normal cerebellum'); a.set_title('B. Patient: neurons low, glia and myelin higher\nBlack bars are medians; glial genes are not brain-exclusive'); fig.tight_layout(rect=(0, .04, 1, 1))
    end(fig, 'brain_fraction.png', 'Fractions are shares of RNA, not of cells. TPM denominators exclude mitochondrial and cancer-list genes. Cell-class genes were fixed from textbook markers.')
    # 4 specificity: MESO centroid margin / votes for patient versus controls
    fig, ax = plt.subplots(1, 2, figsize=(15, 6.2), gridspec_kw={'width_ratios': [1, 1.15]}); sc = [x for x in res.scenario.unique() if not x.startswith('random')]; a = ax[0]; yy = np.arange(len(sc))[::-1]
    for s, c, m in [('all', BL, 'o'), ('var2000', OR, 's'), ('pca50', AQ, '^')]:
        a.scatter([int(res[(res.scenario == x) & (res.space == s)].n_MESO.iloc[0]) for x in sc], yy + {'all': .2, 'var2000': 0, 'pca50': -.2}[s], s=52, color=c, marker=m, edgecolor='white', label={'all': 'all genes in set', 'var2000': 'top 2,000 variable', 'pca50': '50 PCs'}[s], zorder=3)
    a.set_yticks(yy, [f'{x}\n({int(res[res.scenario == x].genes.iloc[0]):,} genes)' for x in sc], fontsize=8.5); a.set_xlim(-.5, 15.5); a.set_xticks([0, 5, 10, 15]); a.grid(axis='x', color=GR); a.set_axisbelow(True); a.set_xlabel('MESO among the patient\'s 15 nearest references'); a.legend(fontsize=8.5, loc='upper center', bbox_to_anchor=(.45, -.1), ncol=3)
    a.set_title('A. Patient neighbours under each correction')
    a = ax[1]; sets = [(f'tumour + {f_c:.0%} cerebellum', 'MESO', 'TCGA MESO + brain'), ('MESOMICS (MESO)',) * 2 + ('MESOMICS MESO, other lab',), ('GSE327166 (MESO)',) * 2 + ('GSE327166 MESO, other lab',), (f'tumour + {f_c:.0%} cerebellum', 'non-MESO, non-neural', 'Other TCGA cancers + brain'), ('GSE183653 (meningioma)',) * 2 + ('GSE183653 meningioma',), ('GSE252291 (meningioma)',) * 2 + ('GSE252291 meningioma',)]
    yy = np.arange(len(sets))[::-1]
    for s, c, off in [('all', BL, .26), ('var2000', OR, 0), ('pca50', AQ, -.26)]:
        v = []
        for t, g, _ in sets:
            z = ctr[(ctr.scenario == 'all genes') & (ctr.sample_set == t) & (ctr.group == g) & (ctr.space == s)].iloc[0]; v.append(100 * z.n_MESO_majority / z.n)
        a.barh(yy + off, v, .23, color=c, label={'all': 'all genes', 'var2000': 'top 2,000 variable', 'pca50': '50 PCs'}[s])
        for y_, x_ in zip(yy + off, v): a.text(x_ + 1, y_, f'{x_:.0f}%', va='center', fontsize=8.5)
    a.set_yticks(yy, [f'{l}\n(n={int(ctr[(ctr.sample_set == t) & (ctr.group == g)].n.iloc[0])})' for t, g, l in sets]); a.set_xlim(0, 108); a.set_xlabel('percent of samples with a MESO majority among 15 neighbours'); a.set_title('B. Who else lands on MESO? (uncorrected map)\nMeningioma has no TCGA class of its own'); a.legend(fontsize=8.5, loc='upper center', bbox_to_anchor=(.45, -.1), ncol=3)
    fig.tight_layout(rect=(0, .03, 1, 1)); end(fig, 'neighbours_and_controls.png', 'One patient specimen. Neighbour counts are resemblance in a balanced reference, not diagnostic probabilities.')


if __name__ == '__main__': main()
