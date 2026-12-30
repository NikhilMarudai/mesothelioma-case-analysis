"""Does the mesothelioma resemblance survive when meningioma (BAP1-altered included) and carcinoma of unknown primary (CUP) are available answers?

1  neighbours of the patient and own-class recovery with the new labelled classes, cross-cohort recovery, batch checks
2  mesothelioma-versus-meningioma contrast, genes chosen and tested across cohorts, off-panel assay-robust genes only
3  mesothelioma-versus-carcinoma contrast (TCGA-derived, tested on other cohorts), CUP comparison, keratin-high / CLDN4-absent pattern
4  non-small-cell lung cancer as a candidate: neighbours, contrasts tested both ways, random-set and other-type nulls, hard subtypes, markers
   (`... cup_meningioma_controls.py nsclc` runs section 4 alone, without writing the manifest)
Stage 1 (network, cached) fetches public files into references/cup-meningioma/; no patient file is opened in it. Stage 2 is offline.
Patient values never select genes, thresholds, scaling or PCA. All thresholds are constants below. Resemblance, not diagnosis.
    .venv/bin/python analysis/cup_meningioma_controls.py
"""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import gc, gzip, hashlib, itertools, json, re, time
sys.path.insert(0, str(Path(__file__).resolve().parent))
import outlier_decomposition as OD
import numpy as np, pandas as pd, scipy, sklearn
from scipy.stats import rankdata

ROOT, R = OD.ROOT, OD.R
CM, CC = R / 'cup-meningioma', R / 'capture-calibration'; O = ROOT / 'results/cup-meningioma-controls'; SEED, K = OD.SEED, OD.K
SP = ['all', 'var2000', 'pca50']
AUC_MIN, N_SIDE, N_SIDE_SENS = .90, 50, [25, 100, 200]      # contrast genes: smallest training-pair AUC, genes per direction
CARC_AUC, CARC_TYPES = .80, 18                              # carcinoma contrast: AUC at least this in at least this many of 22 TCGA types
CLDN4_NEAR0, KER_Q = [1, 2, 5], [.10, .25, .50]             # TPM cut-offs; keratin cut-off = this quantile of TCGA carcinomas (primary: 1 TPM, 0.25)
KERATINS = ['KRT7', 'KRT8', 'KRT18', 'KRT19']               # simple-epithelial keratins, fixed in advance
CARC = ['ACC', 'BLCA', 'BRCA', 'CESC', 'CHOL', 'COAD', 'ESCA', 'HNSC', 'KICH', 'KIRC', 'KIRP', 'LIHC', 'LUAD', 'LUSC', 'OV', 'PAAD', 'PRAD', 'READ', 'STAD', 'THCA', 'THYM', 'UCEC']
MARKERS = {'meningioma-associated': ['SSTR2', 'PTGDS', 'ALPL', 'SFRP1', 'MN1', 'PGR', 'OGN', 'LEPR', 'SLC47A1', 'FOXC2'],
           'mesothelial': ['MSLN', 'CALB2', 'UPK3B', 'LRRN4', 'BNC1', 'KRT5', 'PDPN', 'HEG1', 'THBD', 'ITLN1', 'WT1'],
           'simple keratin': KERATINS, 'carcinoma / tight junction': ['CLDN4', 'CLDN3', 'CLDN7', 'ESRP1', 'GRHL2', 'ELF3', 'ST14', 'EPCAM', 'CDH1']}
LOWQ, EMTQ, NNULL = .25, .90, 2000                         # lung subgroups: 'low' = lower quartile, mesenchymal-like = top tenth; random gene sets for the null
EMT_UP, EMT_DN = ['VIM', 'ZEB1', 'CDH2', 'FN1'], ['CDH1', 'EPCAM', 'ESRP1', 'GRHL2']
HALF = ['NSCLC contrast, mesothelioma genes only', 'NSCLC contrast, lung genes only']
LUNG_MARKERS = ['NKX2-1', 'NAPSA', 'SFTPB', 'SFTPC', 'SFTPA1', 'SFTPA2', 'KRT5', 'TP63', 'KRT7', 'CLDN4', 'MSLN', 'CALB2', 'UPK3B', 'WT1']
MEN = ['MEN GSE183653', 'MEN GSE252291', 'MEN-NF2', 'MEN-BAP1', 'MEN-H3K27me3loss']


# ------------------------------------------------------------------ stage 1
def get(url, n, params=None):
    p = CM / n; mf = CM / 'manifest.json'; man = json.loads(mf.read_text()) if mf.exists() else {}
    if p.exists() and n in man and man[n]['sha256'] == OD.sha(p): return p
    import requests
    for a in range(10):
        try:
            r = requests.get(url, params=params, timeout=(10, 40), headers={'User-Agent': 'python-requests'}); r.raise_for_status(); assert len(r.content) > 300; break
        except Exception:
            if a == 9: raise
            time.sleep(2 * (a + 1))
    p.parent.mkdir(exist_ok=True, parents=True); p.write_bytes(r.content)
    man[n] = dict(url=r.url, bytes=len(r.content), sha256=hashlib.sha256(r.content).hexdigest(), retrieved_utc=pd.Timestamp.now('UTC').isoformat())
    mf.write_text(json.dumps(man, indent=2, sort_keys=True)); print('fetched', n, len(r.content), flush=True); return p


def fetch():
    G, A = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287322/', 'https://api.gdc.cancer.gov/'
    for d, n in [('suppl', 'GSE287322_RAW_COUNTS_allsamples.txt.gz'), ('soft', 'GSE287322_family.soft.gz'), ('matrix', 'GSE287322_series_matrix.txt.gz')]: get(f'{G}{d}/{n}', n)
    q = lambda f, v: {'op': 'in', 'content': {'field': f, 'value': [v]}}; P = q('cases.project.project_id', 'CCG-CUPP')
    flt = lambda t: json.dumps({'op': 'and', 'content': [P, q('data_type', t)]})
    ex = get(A + 'files', 'CCG-CUPP_expression_files.json', dict(filters=flt('Gene Expression Quantification'), size=500, fields='file_id,file_name,access,file_size,md5sum,analysis.workflow_type,cases.submitter_id,cases.case_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.preservation_method'))
    cf = get(A + 'files', 'CCG-CUPP_clinical_files.json', dict(filters=flt('Clinical Supplement'), size=2000, fields='file_id,file_name,access,cases.submitter_id'))
    get(A + 'cases', 'CCG-CUPP_cases.json', dict(filters=json.dumps(q('project.project_id', 'CCG-CUPP')), size=1000, expand='diagnoses,diagnoses.pathology_details,demographic,samples,samples.portions,samples.portions.slides'))
    cl = {x['cases'][0]['submitter_id']: x['file_id'] for x in json.loads(cf.read_text())['data']['hits']}
    for h in json.loads(ex.read_text())['data']['hits']:
        s = h['cases'][0]['submitter_id']; assert h['access'] == 'open'
        p = get(A + 'data/' + h['file_id'], f'cupp_expression/{s}.star_gene_counts.tsv'); assert hashlib.md5(p.read_bytes()).hexdigest() == h['md5sum']
        get(A + 'data/' + cl[s], f'cupp_clinical/{s}.json')


def fetch_lung():
    """Public lung cohorts for the NSCLC question (section 4). TCGA ids are public; nothing about the patient is sent."""
    G = 'https://ftp.ncbi.nlm.nih.gov/geo/'
    for u in ['series/GSE110nnn/GSE110205/suppl/GSE110205_raw_counts.bcmatrix.txt.gz', 'series/GSE110nnn/GSE110205/soft/GSE110205_family.soft.gz', 'series/GSE248nnn/GSE248378/suppl/GSE248378_Durva_Post_FPKMs.txt.gz', 'series/GSE248nnn/GSE248378/soft/GSE248378_family.soft.gz',
              'series/GSE253nnn/GSE253564/suppl/GSE253564_Pre-treatment_Samples_Pubs_FPKMs.txt.gz', 'series/GSE253nnn/GSE253564/soft/GSE253564_family.soft.gz', 'series/GSE289nnn/GSE289483/suppl/GSE289483_processed_q3norm_gene_expr.csv.gz', 'series/GSE289nnn/GSE289483/soft/GSE289483_family.soft.gz',
              'series/GSE37nnn/GSE37745/matrix/GSE37745_series_matrix.txt.gz', 'series/GSE51nnn/GSE51024/matrix/GSE51024_series_matrix.txt.gz', 'series/GSE41nnn/GSE41271/matrix/GSE41271_series_matrix.txt.gz', 'platforms/GPLnnn/GPL570/annot/GPL570.annot.gz', 'platforms/GPL6nnn/GPL6884/annot/GPL6884.annot.gz']: get(G + u, 'lung/' + u.split('/')[-1])
    for s in ['luad', 'lusc']:
        st = f'{s}_tcga_pan_can_atlas_2018'; B = 'https://www.cbioportal.org/api/'
        get(f'{B}molecular-profiles/{st}_gistic/molecular-data', f'lung/{s}_CDKN2A_gistic.json', dict(sampleListId=f'{st}_cna', entrezGeneId=1029, projection='SUMMARY'))
        get(f'{B}studies/{st}/clinical-data', f'lung/{s}_icdo3.json', dict(attributeId='ICD_O_3_HISTOLOGY', clinicalDataType='PATIENT', pageSize=100000))
    # every other TCGA LUAD/LUSC donor from the same matrix as the 33-type map (the map holds a random 100 of each)
    p = CM / 'lung/tcga_lung_other_donors_log2tpm1.tsv.gz'; mf = CM / 'manifest.json'; man = json.loads(mf.read_text()); n = 'lung/' + p.name
    if p.exists() and n in man and man[n]['sha256'] == OD.sha(p): return
    import os, certifi; os.environ['SSL_CERT_FILE'] = certifi.where(); import xenaPython as xp
    from concurrent.futures import ThreadPoolExecutor
    H, D = 'https://xena.treehouse.gi.ucsc.edu', 'Tumor-25.01-Polya_hugo_log2tpm_58581genes_2025-02-27.tsv'; e = pd.read_csv(R / 'tcga-umap/eligible_donors.tsv', sep='\t'); have = set(pd.read_csv(R / 'tcga-umap/sample_selection.tsv', sep='\t').th_dataset_id)
    ids = sorted(e[e.project.isin(['TCGA-LUAD', 'TCGA-LUSC']) & ~e.th_dataset_id.isin(have)].th_dataset_id); gs = json.loads((R / 'lineage/features.json').read_text())
    def one(a):
        for t in range(6):
            try: f = pd.DataFrame(xp.dataset_probe_values(H, D, ids, gs[a:a + 300])[1], index=gs[a:a + 300], columns=ids).T.apply(pd.to_numeric); assert np.isfinite(f.to_numpy()).all(); return f
            except Exception:
                if t == 5: raise
                time.sleep(3 * (t + 1))
    with ThreadPoolExecutor(3) as ex: f = pd.concat(list(ex.map(one, range(0, len(gs), 300))), axis=1)
    p.write_bytes(gzip.compress(f.to_csv(sep='\t').encode(), mtime=0)); man[n] = dict(url=f'{H} dataset {D} (xenaPython dataset_probe_values, {len(ids)} samples, {len(gs)} genes)', bytes=p.stat().st_size, sha256=OD.sha(p), retrieved_utc=pd.Timestamp.now('UTC').isoformat()); mf.write_text(json.dumps(man, indent=2, sort_keys=True)); print('fetched', n, f.shape, flush=True)


# ------------------------------------------------------------------ helpers
def vote(lab):
    """Most common label among neighbours ordered by distance; ties go to the nearer label."""
    out = []
    for l in lab:
        c = {}
        for x in l: c[x] = c.get(x, 0) + 1
        out.append(max(c, key=lambda x: (c[x], -list(l).index(x))))
    return np.array(out)


coarse = lambda a: np.where(np.char.startswith(np.asarray(a).astype(str), 'MEN'), 'MENINGIOMA', np.asarray(a).astype(str)).astype(object)


def order(sp, k, loo=False, q=None):
    d = sp.dist(sp.ref[k] if loo else q, k)
    if loo: np.fill_diagonal(d, np.inf)
    o = np.argsort(d, axis=1, kind='stable'); return o, np.sqrt(np.take_along_axis(d, o[:, :K], 1))


def aucs(a, b):
    """Per-gene AUC that a value from a exceeds one from b (columns = genes)."""
    r = rankdata(np.concatenate([a, b]), axis=0)[:len(a)].sum(0); return (r - len(a) * (len(a) + 1) / 2) / (len(a) * len(b))


def auc1(a, b): return float(aucs(np.asarray(a)[:, None], np.asarray(b)[:, None])[0])


class Contrast:
    """Mean rank of N genes up in class A minus N genes up in class B; scaled on training cohorts so the class medians sit at +1 and -1."""
    def __init__(self, A, B, n=N_SIDE, pair=None, stable=False):
        P = np.array([pair[i, j] if pair else aucs(a, b) for i, a in A.items() for j, b in B.items()]); lo, hi = P.min(0), P.max(0)
        if stable:        # drop the half of genes that differ most between training laboratories studying the same disease
            sh = np.max([np.abs(a.mean(0) - b.mean(0)) for s in (A, B) for a, b in itertools.combinations(s.values(), 2)], axis=0); bad = sh > np.median(sh); lo, hi = np.where(bad, 0, lo), np.where(bad, 1, hi)
        u, d = np.argsort(-lo, kind='stable')[:n], np.argsort(hi, kind='stable')[:n]
        self.up, self.dn = u[lo[u] >= AUC_MIN], d[hi[d] <= 1 - AUC_MIN]; self.n_pass = int((lo >= AUC_MIN).sum()), int((hi <= 1 - AUC_MIN).sum()); self.lo, self.hi = lo, hi
        self.fit(A, B)

    def fit(self, A, B):
        m = [np.mean([np.median(self.raw(v)) for v in s.values()]) for s in (A, B)]; self.mid, self.half = (m[0] + m[1]) / 2, (m[0] - m[1]) / 2

    def raw(self, x): return x[:, self.up].mean(1) - x[:, self.dn].mean(1)
    def __call__(self, x): return (self.raw(x) - self.mid) / self.half


class Half(Contrast):
    """One side of a contrast on its own (+1 = class A median, -1 = class B median): did the sample gain A's genes, or only lose B's?"""
    def raw(self, x): return x[:, self.up].mean(1) if self.part == 'up' else -x[:, self.dn].mean(1)


def cup_annotation():
    ex = json.loads((CM / 'CCG-CUPP_expression_files.json').read_text())['data']['hits']; cs = {c['submitter_id']: c for c in json.loads((CM / 'CCG-CUPP_cases.json').read_text())['data']['hits']}; rows = []
    for h in ex:
        s = h['cases'][0]['submitter_id']; it = {}
        def walk(o):
            if isinstance(o, dict):
                if '@ItemOID' in o and o.get('@Value'): it.setdefault(o['@ItemOID'], []).append(o['@Value'])
                for v in o.values(): walk(v)
            elif isinstance(o, list):
                for v in o: walk(v)
        walk(json.loads((CM / f'cupp_clinical/{s}.json').read_text())); g = lambda k: '; '.join(dict.fromkeys(it.get(k, [])))
        dx = cs[s]['diagnoses']; prim = [d for d in dx if d.get('diagnosis_is_primary_disease')] or dx
        rows.append(dict(case=s, biopsy_site=g('AnatomicSiteTumorSample'), biopsy_site_detail=g('AnatomicSiteTumorSampleOtherSpecify'), first_non_nodal_site=g('FirstNonNodalSite'), first_non_nodal_site_detail=g('FirstNonNodalSiteOtherSpecify'),
            icdo3_sample=g('ICDO3HistologyCodeSample'), gdc_primary_diagnosis='; '.join(str(d.get('primary_diagnosis')) for d in prim), other_malignancy='; '.join(f"{d.get('primary_diagnosis')} ({d.get('tissue_or_organ_of_origin')}, {d.get('classification_of_tumor')})" for d in dx if d not in prim and d.get('primary_diagnosis') not in (None, 'Not Reported')) or g('OtherMalignancyPrimarySite'),
            preservation=h['cases'][0]['samples'][0].get('preservation_method'), sex=g('PatientSex'), year=g('YearOfPathologicalDiagnosis')))
    return pd.DataFrame(rows).sort_values('case').reset_index(drop=True)


# ------------------------------------------------------------------ stage 2
# ------------------------------------------------------------------ 4. non-small-cell lung cancer as a candidate
def lung_tcga(genes):
    """All TCGA LUAD/LUSC donors: the 200 in the map plus the other 811, with subgroup labels fixed from TCGA alone."""
    e = pd.read_csv(OD.track(R / 'tcga-umap/eligible_donors.tsv'), sep='\t').set_index('th_dataset_id'); x = pd.read_csv(CM / 'lung/tcga_lung_other_donors_log2tpm1.tsv.gz', sep='\t', index_col=0); return e, x.index, np.maximum(np.exp2(x[genes].to_numpy(float)) - 1, 0)


def nsclc(d, S, save):
    genes, T, labels, meta, X, U, meas0, lev5, onp, UN, hist, noneR, PT, bmt, cup, align, bysym, byens, al, lab_, onfull = (d[k] for k in ['genes', 'T', 'labels', 'meta', 'X', 'U', 'measd', 'lev5', 'onp', 'UN', 'hist', 'noneR', 'PT', 'bmt', 'cup', 'align', 'bysym', 'byens', 'al', 'lab_', 'meas'])
    G, L_ = len(genes), CM / 'lung'; gi = pd.Series(range(G), index=genes); lu = np.isin(labels, ['LUAD', 'LUSC']); M = np.flatnonzero(labels == 'MESO'); rk = lambda v, m: OD.ranks(v[:, m]).astype(np.float64); S4 = S['nsclc'] = {}
    # ---- subgroups of TCGA lung cancer, defined before any patient value is used
    e, xi, xv = lung_tcga(genes); TL = np.concatenate([T[lu], xv]); li = np.concatenate([meta.index[lu], xi]); typ = e.project.reindex(li).str[5:].to_numpy(object); don = e.study_donor_id.reindex(li).to_numpy(object); inmap = np.arange(len(li)) < lu.sum(); lg = np.log2(TL + 1); g1 = lambda g: lg[:, gi[g]]
    low = lambda g, t: g1(g) <= np.quantile(g1(g)[typ == t], LOWQ); z = lambda gs: np.mean([(g1(g) - g1(g).mean()) / g1(g).std() for g in gs], axis=0); emt = z(EMT_UP) - z(EMT_DN)
    adl, sql = low('NKX2-1', 'LUAD') & low('NAPSA', 'LUAD'), low('KRT5', 'LUSC') & low('TP63', 'LUSC'); mes = np.zeros(len(li), bool)
    for t in ['LUAD', 'LUSC']: mes |= (typ == t) & (emt >= np.quantile(emt[typ == t], EMTQ))
    icd = {x['patientId']: x['value'] for s in ['luad', 'lusc'] for x in json.loads((L_ / f'{s}_icdo3.json').read_text())}; cn = {x['patientId']: x['value'] for s in ['luad', 'lusc'] for x in json.loads((L_ / f'{s}_CDKN2A_gistic.json').read_text())}
    mu = pd.read_csv(OD.track(R / 'loh/cbioportal_mutations.tsv'), sep='\t'); mu = mu[(mu.gene == 'BAP1') & mu.study.isin(['luad', 'lusc'])]; sq = pd.read_csv(OD.track(R / 'loh/cbioportal_sequenced.tsv'), sep='\t'); sq = set(sq[sq.study.isin(['luad', 'lusc'])]['sample'].str[:12]); trunc = mu.type.str.contains('Nonsense|Frame_Shift|Splice'); bm, bt = set(mu['sample'].str[:12]), set(mu[trunc]['sample'].str[:12])
    has = lambda s: np.array([q in s for q in don]); icv = np.array([icd.get(q, '') for q in don]); cdk = np.array([cn.get(q, np.nan) for q in don], float); hard = mes | (adl & sql) | ((typ == 'LUAD') & adl) | ((typ == 'LUSC') & sql)
    SUB = {'LUAD, all': typ == 'LUAD', 'LUSC, all': typ == 'LUSC', 'LUAD, ordinary (no hard flag)': (typ == 'LUAD') & ~hard, 'LUSC, ordinary (no hard flag)': (typ == 'LUSC') & ~hard, 'LUAD, NKX2-1 and NAPSA low': (typ == 'LUAD') & adl, 'LUSC, KRT5 and TP63 low': (typ == 'LUSC') & sql, 'marker-null (all four low)': adl & sql,
           'mesenchymal-like, top 10%': mes, 'marker-null and mesenchymal-like': adl & sql & mes, 'any hard flag': hard, 'solid LUAD (ICD-O 8230)': icv == '8230/3', 'basaloid LUSC (ICD-O 8083)': icv == '8083/3', 'BAP1 mutated (any)': has(bm), 'BAP1 truncating': has(bt), 'CDKN2A deep deletion': cdk == -2, 'CDKN2A deep deletion and mesenchymal-like': (cdk == -2) & mes}
    S4['subgroup_rules'] = dict(low='at or below the lower quartile of LUAD (NKX2-1, NAPSA) or LUSC (KRT5, TP63), log2(TPM+1)', mesenchymal=f'mean z({EMT_UP}) minus mean z({EMT_DN}), top {round(100 * (1 - EMTQ))}% within LUAD and within LUSC', annotated='ICD-O-3 from cBioPortal; no TCGA lung case is coded sarcomatoid, pleomorphic, giant-cell or large-cell', copy_number='GISTIC -2 at CDKN2A', n=len(li), n_sequenced=int(has(sq).sum()), n_copy_number=int(np.isfinite(cdk).sum()), sizes={k: int(v.sum()) for k, v in SUB.items()}, BAP1_cases=[f'{q} {t}' for q, t in zip(don[has(bm)], typ[has(bm)])])

    # ---- external cohorts; NaN = not measured
    ex = {}; soft = lambda g: gzip.open(L_ / f'{g}_family.soft.gz', 'rt').read().split('^SAMPLE = ')[1:]; f1 = lambda p, s: re.search(p, s)[1].strip()
    for g, f in [('GSE253564', 'GSE253564_Pre-treatment_Samples_Pubs_FPKMs.txt.gz'), ('GSE248378', 'GSE248378_Durva_Post_FPKMs.txt.gz')]:
        q = pd.read_csv(L_ / f, sep='\t').set_index('gene').drop(columns=['Entrez.ID'], errors='ignore'); h = {f1('title = (.*)', s): f1('cell type: (.*)', s) for s in soft(g)}; assert set(h) == set(q.columns); ex[g] = (align(q, bysym), np.array([{'Adenocarcinoma': 'adenocarcinoma', 'Squamous': 'squamous', 'Sarcomatoid': 'sarcomatoid', 'NOS': 'NOS'}[h[c]] for c in q.columns], object), np.array(q.columns, object))
    q = pd.read_csv(L_ / 'GSE110205_raw_counts.bcmatrix.txt.gz', sep='\t').drop(columns='Target').set_index('Gene'); h = {f1('title = (.*)', s): f1('histology: (.*)', s) for s in soft('GSE110205')}; ex['GSE110205'] = (align(q.astype(float), bysym), np.array([h[c] for c in q.columns], object), np.array(q.columns, object))
    q = pd.read_excel(OD.track(CC / 'GSE271259_processed_data.xlsx'), sheet_name='Table2').set_index('Gene'); ex['GSE271259'] = (align(np.exp2(q), lambda g: byens(g.split('!')[1]), True), np.repeat('lung adenocarcinoma brain metastasis', q.shape[1]).astype(object), np.array(q.columns, object))
    w = bmt == 'lung'; bx = X['BM GSE245467'][w].copy(); bx[:, ~meas0['BM GSE245467']] = np.nan; ex['GSE245467'] = (bx, np.repeat('lung brain metastasis', w.sum()).astype(object), np.array([f'lung {i + 1}' for i in range(w.sum())], object))
    q = pd.read_csv(OD.track(CC / 'MET500_meta.txt'), sep='\t').set_index('Sample_id'); q = q[(q.cohort == 'LUNG') & q.index.str.contains('-capt-')]; m5 = pd.read_csv(OD.track(CC / 'MET500_log2fpkm.txt.gz'), sep='\t', usecols=lambda c: c in set(q.index) or 'ample' in c or 'ene' in c, index_col=0)[q.index]; ex['MET500'] = (align(np.maximum(np.exp2(m5) - .001, 0), byens), np.where(q.biopsy_tissue == 'brain', 'filed as lung, brain', 'filed as lung, other site').astype(object), np.array(q.sample_source, object))
    AN = R / 'assay-normalisation'; q = pd.read_csv(OD.track(AN / 'gdc_files.tsv'), sep='\t'); q = q[(q.project == 'EXCEPTIONAL_RESPONDERS-ER') & (q.site == 'Bronchus and lung') & q.diagnosis.str.startswith('Adenocarcinoma') & (q.preservation == 'FFPE')].sort_values('file_id').drop_duplicates('case'); m5 = pd.read_csv(OD.track(AN / 'gdc_star_tpm.tsv.gz'), sep='\t', usecols=['gene_id'] + q.file_id.tolist()).set_index('gene_id')[q.file_id]; ex['GDC ER'] = (align(m5[~m5.index.str.contains('_PAR_Y')], byens), np.repeat('adenocarcinoma, FFPE', len(q)).astype(object), q.case.to_numpy(object))
    lp = cup[['case']].copy(); ex['CUP'] = (X['CUP'], np.repeat('CUP', len(lp)).astype(object), lp.case.to_numpy(object))
    q = pd.read_csv(OD.track(AN / 'GSM8146597_caris_lung_TPM.csv.gz')).set_index('Gene')[['TPM']]; ex['Caris lung'] = (align(q, bysym), np.array(['Caris lung case'], object), np.array(['GSM8146597'], object)); q = pd.read_csv(OD.track(AN / 'same_vendor_salmon_v23.tsv.gz'), sep='\t').set_index('sym')
    for c, n in [('rectal_youngcrc', 'Caris rectal case'), ('pancreatic_TN25', 'Caris pancreatic case')]: ex[n[:-5]] = (align(q[[c]], bysym), np.array([n], object), np.array([c], object))
    for k in ['MESOMICS', 'GSE327166']: ex[k] = (X[k], np.array(['mesothelioma, ' + str(h_).lower() for h_ in hist[k]], object), lab_[k])
    cov = lambda v: ~np.isnan(v).any(0); S4['external_cohorts'] = {k: dict(n=len(v[0]), genes_of_primary_set=int((cov(v[0]) & U).sum()), groups=pd.Series(v[1]).value_counts().to_dict()) for k, v in ex.items()}; print(json.dumps({**S4['subgroup_rules'], **S4['external_cohorts']}, indent=1), flush=True)

    # ---- contrasts. LUAD/LUSC/NSCLC: genes and scale from TCGA (MESO vs the 200 map tumours); other TCGA lung tumours and every other cohort unseen.
    class Fz:
        """Genes fixed on the primary set; ranks and scale are recomputed on TCGA whenever a cohort lacks some genes."""
        def __init__(s, A, B, part=None, given=None):       # A, B: dict name -> TPM; genes need AUC_MIN in every A x B pair
            s.A, s.B, s.c, s.part = A, B, {}, part
            if given: s.up, s.dn = given; return
            c = Contrast({k: rk(v, U) for k, v in A.items()}, {k: rk(v, U) for k, v in B.items()}); ix = np.flatnonzero(U); s.up, s.dn, s.n_pass = ix[c.up], ix[c.dn], c.n_pass
        def at(s, m):
            k = m.tobytes()
            if k not in s.c:
                p = np.cumsum(m) - 1; c = Contrast.__new__(Half if s.part else Contrast); c.part = s.part; c.up, c.dn = p[s.up[m[s.up]]], p[s.dn[m[s.dn]]]; c.fit({k_: rk(v, m) for k_, v in s.A.items()}, {k_: rk(v, m) for k_, v in s.B.items()}); s.c[k] = c
            return s.c[k]
        def __call__(s, v, m=U): return s.at(m)(rk(v, m))
    ML, hd = T[M], hard & (mes | (adl & sql)); rng = np.random.default_rng(SEED); fold = lambda n: rng.permutation(n) % 5
    SPEC = {'MESO vs LUAD': lambda a, b: ({'t': ML[a]}, {'A': TL[b & inmap & (typ == 'LUAD')]}), 'MESO vs LUSC': lambda a, b: ({'t': ML[a]}, {'S': TL[b & inmap & (typ == 'LUSC')]}), 'MESO vs NSCLC': lambda a, b: ({'t': ML[a]}, {'A': TL[b & inmap & (typ == 'LUAD')], 'S': TL[b & inmap & (typ == 'LUSC')]}), 'MESO vs hard NSCLC': lambda a, b: ({'t': ML[a]}, {'H': TL[b & hd]})}
    for k_, q_ in [('up', HALF[0]), ('down', HALF[1])]: SPEC[q_] = lambda a, b, k_=k_: (*SPEC['MESO vs NSCLC'](a, b), k_)      # added after the first run: the two sides of the combined contrast separately
    fa, fb = fold(len(ML)), fold(len(li)); CT, TS, MS = {}, {}, {}
    for n, f in SPEC.items():          # final model for unseen samples; 5-fold cross-fitting for samples that took part in training
        CT[n] = f(np.ones(len(ML), bool), np.ones(len(li), bool)); CT[n] = Fz(*CT[n]); used = hd if 'hard' in n else inmap & ((typ == n[-4:]) | (n not in ('MESO vs LUAD', 'MESO vs LUSC'))); TS[n] = CT[n](TL); MS[n] = np.zeros(len(ML))
        for i in range(5): c = Fz(*f(fa != i, fb != i)); w = used & (fb == i); TS[n][w] = c(TL[w]); MS[n][fa == i] = c(ML[fa == i])
    # several laboratories on both sides, whole laboratories held out in turn
    lm = U & np.all([cov(ex[k][0]) for k in ['GSE253564', 'GSE271259', 'GSE245467']], axis=0); mlA = {'TCGA': ML, 'MESOMICS': X['MESOMICS'], 'GSE327166': X['GSE327166']}; nsc = np.isin(ex['GSE253564'][1], ['adenocarcinoma', 'squamous']); mlB = {'TCGA': TL[inmap], 'GSE253564': ex['GSE253564'][0][nsc], 'GSE271259': ex['GSE271259'][0], 'GSE245467': ex['GSE245467'][0]}
    rA, rB = {k: rk(v, lm) for k, v in mlA.items()}, {k: rk(v, lm) for k, v in mlB.items()}; pr = {(i, j): aucs(rA[i], rB[j]) for i in rA for j in rB}; ho, fo, PR = [], {}, {t: rk(v, lm) for t, v in PT.items()}
    for i in rA:
        for j in rB:
            c = Contrast({k: v for k, v in rA.items() if k != i}, {k: v for k, v in rB.items() if k != j}, N_SIDE, pr); fo[i, j] = c; a, b = c(rA[i]), c(rB[j]); p = {t: float(c(v)[0]) for t, v in PR.items()}; ho.append(dict(heldout_MESO=i, heldout_lung=j, genes_up=len(c.up), genes_down=len(c.dn), n_MESO=len(a), n_lung=len(b), AUC=auc1(a, b), MESO_median=np.median(a), lung_median=np.median(b), lung_max=b.max(), patient_salmon=p['salmon'], patient_vendor=p['vendor'], n_lung_at_or_above_patient=int((b >= min(p.values())).sum()), n_MESO_at_or_above_patient=int((a >= p['salmon']).sum())))
    save(pd.DataFrame(ho), 'nsclc_multilab_heldout'); print(pd.DataFrame(ho).to_string(), flush=True); full = Contrast(rA, rB, N_SIDE, pr); S4['multilab_genes'] = dict(primary_set=int(lm.sum()), used=[len(full.up), len(full.dn)], passing=full.n_pass)
    S4['contrast_genes'] = {n: dict(passing=c.n_pass, up=genes[c.up].tolist(), down=genes[c.dn].tolist()) for n, c in CT.items()}

    sh_ = {k: k for k in rB} | {'TCGA lung': 'TCGA', 'GSE248378': 'GSE253564'}; il = np.flatnonzero(lm); FM = {k: Fz({a: v for a, v in mlA.items() if a != k[0]}, {b: v for b, v in mlB.items() if b != k[1]}, given=(il[c.up], il[c.dn])) for k, c in fo.items()}
    def multilab(co, v, m):      # mean over the held-out models that never saw this laboratory
        a, b = 'TCGA' if co == 'TCGA MESO' else co if co in mlA else None, sh_.get(co); use = [c for (i, j), c in FM.items() if (a is None or i == a) and (b is None or j == b)]; f = lambda x: np.mean([c(x, m & lm) for c in use], axis=0); return f(v), {t: float(f(w)[0]) for t, w in PT.items()}

    # ---- place every sample on the 33-type map and on the map without mesothelioma; score it; same gene mask for the patient
    def tpo(v, m): w = m & UN; return v / v[:, w].sum(1, keepdims=True) * 1e6
    kc = tpo(T, UN); KI = gi[KERATINS].to_numpy(); kq = float(np.quantile(np.log2(kc[np.isin(labels, CARC)][:, KI] + 1).mean(1), .25)); SPC = {}
    def spaces(m):
        k = m.tobytes()
        if k not in SPC: SPC[k] = (OD.Space(T, m, labels), OD.Space(T[labels != 'MESO'], m, labels[labels != 'MESO']))
        return SPC[k]
    def place(v, m, self_=None):
        out = {}; r = OD.ranks(v[:, m])
        for tag, sp in zip(['', '_noMESO'], spaces(m)):
            q = sp.project_ranks(r)
            for k in SP:
                D = sp.dist(q[k], k)
                if self_ is not None: s = self_ if not tag else (np.cumsum(labels != 'MESO') - 1)[self_]; D[np.arange(len(v)), s] = np.inf
                l = sp.labels[np.argsort(D, axis=1, kind='stable')]; n15 = l[:, :K]
                if not tag: out[f'n_MESO_{k}'] = (n15 == 'MESO').sum(1); out[f'top_{k}'] = vote(n15); out[f'first_MESO_{k}'] = (l == 'MESO').argmax(1) + 1; out[f'first_LUAD_{k}'] = (l == 'LUAD').argmax(1) + 1; out[f'first_LUSC_{k}'] = (l == 'LUSC').argmax(1) + 1
                else: out[f'n_lung_noMESO_{k}'] = np.isin(n15, ['LUAD', 'LUSC']).sum(1); out[f'top_noMESO_{k}'] = vote(n15); out[f'neighbours_noMESO_{k}'] = [OD.counts(x) for x in n15]
        return pd.DataFrame(out)
    rows = []; PB = {}; meas_m = lambda v: ~np.isnan(v).any(0)
    def add(co, ids_, grp, v, m, scores=None, self_=None):
        f = place(v, m, self_); f.insert(0, 'cohort', co); f.insert(1, 'sample', ids_); f.insert(2, 'group', grp); f['genes'] = int(m.sum())
        for n, c in CT.items(): f[n] = scores[n] if scores else c(v, m)
        f['multi-lab'], pm_ = multilab(co, v, m)
        for t in PT: f[f'patient_{t}_multi-lab'] = pm_[t]
        ks, cl = np.log2(tpo(v, meas_m(v))[:, KI] + 1).mean(1), tpo(v, meas_m(v))[:, gi['CLDN4']]; f['keratin_score'], f['CLDN4_TPM'], f['pattern'] = ks, cl, (ks >= kq) & (cl < 1)
        for t, w in PT.items():
            if (m.tobytes(), t) not in PB: PB[m.tobytes(), t] = {n: float(c(w, m)[0]) for n, c in CT.items()}
            for n in CT: f[f'patient_{t}_{n}'] = PB[m.tobytes(), t][n]
        rows.append(f)
    s_ = np.flatnonzero(lu); add('TCGA lung', don[inmap], typ[inmap], TL[inmap], U, {n: s[inmap] for n, s in TS.items()}, s_); add('TCGA lung', don[~inmap], typ[~inmap], TL[~inmap], U, {n: s[~inmap] for n, s in TS.items()}); add('TCGA MESO', meta.index[M], ['mesothelioma, ' + h_.lower() for h_ in hist['TCGA MESO']], ML, U, MS, M)
    for k, (v, g, i_) in ex.items(): add(k, i_, g, v, U & cov(v)); print('placed', k, flush=True)
    for t, v in PT.items(): add('patient', [t], ['patient'], v, U)
    SM = pd.concat(rows, ignore_index=True); n_tl = len(li)
    save(SM, 'nsclc_samples'); SPC.clear(); gc.collect()

    # ---- 4.1 the patient among LUAD, LUSC and MESO
    nb, cd = [], []
    for sname, m in [('robust, off-panel (primary)', U), ('robust, panel genes kept', d['U5']), ('all measured genes', onfull)]:
        for ref in ['33 types', 'MESO, LUAD and LUSC only', '33 types without MESO']:
            w = np.ones(len(labels), bool) if ref == '33 types' else np.isin(labels, ['MESO', 'LUAD', 'LUSC']) if ref.startswith('MESO') else labels != 'MESO'; sp = OD.Space(T[w], m, labels[w])
            for t, v in PT.items():
                q = sp.project_ranks(OD.ranks(v[:, m]))
                for k in SP:
                    dd = np.sqrt(sp.dist(q[k], k)[0]); o = np.argsort(dd, kind='stable'); l = sp.labels[o]; r = dict(gene_set=sname, genes=int(m.sum()), reference=ref, reference_n=len(l), table=t, space=k, neighbours_15=OD.counts(l[:K]), neighbours_50=OD.counts(l[:50]), n_lung_15=int(np.isin(l[:K], ['LUAD', 'LUSC']).sum()), n_lung_50=int(np.isin(l[:50], ['LUAD', 'LUSC']).sum()))
                    for c in ['MESO', 'LUAD', 'LUSC']:
                        if (l == c).any(): r[f'first_{c}_rank'] = int((l == c).argmax() + 1); r[f'mean_distance_5_nearest_{c}'] = dd[o][l == c][:5].mean(); r[f'mean_distance_15_nearest_{c}'] = dd[o][l == c][:15].mean()
                    x = sp.ref[k].astype(float); dc = sorted(((c, float(np.sqrt(((q[k][0] - x[sp.labels == c].mean(0)) ** 2).sum()))) for c in sorted(set(sp.labels))), key=lambda a: a[1]); on = [c for c, _ in dc]
                    for c in ['MESO', 'LUAD', 'LUSC']:
                        if c in on: r[f'average_{c}_distance'], r[f'average_{c}_order'] = dict(dc)[c], on.index(c) + 1
                    nb.append(r)
    NB = pd.DataFrame(nb); save(NB, 'nsclc_patient_neighbours'); print(NB.to_string(), flush=True)

    NM = list(CT) + ['multi-lab']
    # ---- group summary (all groups, all contrasts, neighbours, lung call with MESO removed)
    GR = {}
    for k, w in SUB.items(): GR['TCGA lung', k] = np.r_[w, np.zeros(len(SM) - n_tl, bool)]
    for (c, g), q in SM[SM.cohort != 'TCGA lung'].groupby(['cohort', 'group'], sort=True): GR[c, g] = np.isin(np.arange(len(SM)), q.index)
    isM = SM.group.str.startswith('mesothelioma').to_numpy(); eM = isM & SM.cohort.isin(['MESOMICS', 'GSE327166']).to_numpy()
    psc = ['pleomorphic carcinoma', 'spindle cell carcinoma', 'giant cell carcinoma', 'carcinosarcoma']; GR['pooled', 'external mesothelioma, all'] = eM; GR['pooled', 'external mesothelioma, biphasic + sarcomatoid'] = eM & SM.group.str.contains('biphasic|sarcomatoid').to_numpy(); GR['pooled', 'external mesothelioma, sarcomatoid'] = eM & SM.group.str.contains('sarcomatoid').to_numpy()
    GR['pooled', 'lung brain metastases (GSE271259, GSE245467, MET500)'] = (SM.cohort.isin(['GSE271259', 'GSE245467']) | ((SM.cohort == 'MET500') & SM.group.str.contains('brain'))).to_numpy(); GR['pooled', 'FFPE/capture lung adeno + squamous (GSE253564, GSE248378, GDC ER)'] = (SM.cohort.isin(['GSE253564', 'GSE248378', 'GDC ER']) & ~SM.group.isin(['sarcomatoid', 'NOS'])).to_numpy(); GR['pooled', 'annotated sarcomatoid lung (GSE110205 without blastoma/normal, GSE253564, GSE248378)'] = ((SM.cohort == 'GSE110205') & SM.group.isin(psc) | (SM.group == 'sarcomatoid')).to_numpy()
    cl_ = SM[(SM.cohort == 'CUP') & SM.top_noMESO_all.isin(['LUAD', 'LUSC'])].index; GR['CUP', 'CUP, lung-type call'] = np.isin(np.arange(len(SM)), cl_); gs = []
    for (c, g), w in GR.items():
        q = SM[w]
        if not len(q) or c == 'patient': continue
        r = dict(cohort=c, group=g, n=len(q))
        for k in SP: r.update({f'top_label_MESO_{k}': int((q[f'top_{k}'] == 'MESO').sum()), f'top_label_lung_{k}': int(q[f'top_{k}'].isin(['LUAD', 'LUSC']).sum()), f'lung_top_without_MESO_{k}': int(q[f'top_noMESO_{k}'].isin(['LUAD', 'LUSC']).sum()), f'median_lung_of_15_without_MESO_{k}': float(q[f'n_lung_noMESO_{k}'].median()), f'MESO_ge_13_of_15_{k}': int((q[f'n_MESO_{k}'] >= 13).sum())})
        for n in NM: a = q[n]; pmin = q[[f'patient_{t}_{n}' for t in PT]].min(axis=1); r.update({f'{n} median': a.median(), f'{n} q10': a.quantile(.1), f'{n} q90': a.quantile(.9), f'{n} min': a.min(), f'{n} max': a.max(), f'{n} n_ge_patient': int((a >= pmin).sum()), f'{n} patient_salmon': q[f'patient_salmon_{n}'].iloc[0], f'{n} patient_vendor': q[f'patient_vendor_{n}'].iloc[0]})
        r.update(n_keratin_high=int((q.keratin_score >= kq).sum()), n_CLDN4_below_1=int((q.CLDN4_TPM < 1).sum()), n_pattern=int(q.pattern.sum()), n_pattern_and_ge_patient=int((q.pattern & (q['MESO vs NSCLC'] >= q[[f'patient_{t}_MESO vs NSCLC' for t in PT]].min(axis=1))).sum())); gs.append(r)
    GS = pd.DataFrame(gs); save(GS, 'nsclc_groups'); print(GS[[c for c in GS if not c.endswith(('q10', 'q90', 'min', 'var2000', 'patient_vendor'))]].to_string(), flush=True)
    # ---- AUCs in both directions: the same external mesotheliomas against each kind of lung tumour (the common gene mask of the pair is the smaller one)
    au = []; sets = {**{('TCGA lung', k): w for k, w in SUB.items()}, **{k: w for k, w in GR.items() if k[0] not in ('TCGA lung', 'patient', 'TCGA MESO', 'MESOMICS', 'GSE327166') and 'mesothelioma' not in k[1]}}
    for (c, g), w in sets.items():
        q = np.r_[w, np.zeros(len(SM) - n_tl, bool)] if len(w) == n_tl else w
        if q.sum() < 2: continue
        for n in NM:
            b = SM[n][q]; r = dict(contrast=n, lung_cohort=c, lung_group=g, n_lung=int(q.sum()))
            for mn_, mw in [('external MESO', eM), ('external biphasic + sarcomatoid', GR['pooled', 'external mesothelioma, biphasic + sarcomatoid']), ('external sarcomatoid', GR['pooled', 'external mesothelioma, sarcomatoid'])]: r[f'AUC vs {mn_}'] = auc1(SM[n][mw], b); r[f'n {mn_}'] = int(mw.sum())
            au.append(r)
    AUC_ = pd.DataFrame(au); save(AUC_, 'nsclc_contrast_auc'); print(AUC_[AUC_.contrast.isin(['MESO vs NSCLC', 'MESO vs hard NSCLC'])].to_string(), flush=True)

    # ---- 4.2b two nulls for the patient's position
    # (i) random gene sets of the same size, matched on TCGA median rank; (ii) the same recipe aimed at every other TCGA type
    TR = np.concatenate([rk(ML, U), rk(TL[inmap], U)]); med = np.median(TR, 0); bins = np.digitize(med, np.quantile(med, np.arange(.05, 1, .05))); rn = np.random.default_rng(SEED); pos = np.cumsum(U) - 1; byb = {b: np.flatnonzero(bins == b) for b in range(20)}
    ref = {'TCGA lung, unseen': rk(TL[~inmap], U), 'TCGA mesothelioma': rk(ML, U), 'external mesothelioma': np.concatenate([rk(X[k], U) for k in ['MESOMICS', 'GSE327166']])}; prb = {**{f'patient, {t}': rk(v, U)[0] for t, v in PT.items()}, 'Caris rectal': rk(ex['Caris rectal'][0], U)[0] if cov(ex['Caris rectal'][0])[U].all() else None, 'Caris pancreatic': rk(ex['Caris pancreatic'][0], U)[0] if cov(ex['Caris pancreatic'][0])[U].all() else None}; prb = {k: v for k, v in prb.items() if v is not None}
    nu = []
    for n, c in list(CT.items())[:4]:
        bu, bd = bins[pos[c.up]], bins[pos[c.dn]]; pick = lambda bb: np.concatenate([rn.choice(byb[b], (bb == b).sum(), replace=False) for b in np.unique(bb)]); I = [(pos[c.up], pos[c.dn])] + [(pick(bu), pick(bd)) for _ in range(NNULL)]; f = lambda x: np.array([x[..., a].mean(-1) - x[..., b].mean(-1) for a, b in I]); R_ = {k: f(v) for k, v in ref.items()}; em = np.median(R_['external mesothelioma'], 1)
        for p, v in {**prb, 'median external mesothelioma': None}.items():
            y = em if v is None else f(v); r = dict(contrast=n, sample=p, random_sets=NNULL)
            for k in ['TCGA lung, unseen', 'TCGA mesothelioma']:
                x = R_[k]; md = np.median(x, 1); zz = (y - md) / (1.4826 * np.median(np.abs(x - md[:, None]), 1)); pc = (x < y[:, None]).mean(1); r.update({f'z vs {k}': zz[0], f'random z vs {k}, 2.5%': np.quantile(zz[1:], .025), f'random z vs {k}, median': np.median(zz[1:]), f'random z vs {k}, 97.5%': np.quantile(zz[1:], .975), f'share of random sets with z at least as high vs {k}': float((zz[1:] >= zz[0]).mean()), f'share of random sets with |z| at least as large vs {k}': float((np.abs(zz[1:]) >= abs(zz[0])).mean()), f'percentile in {k}': 100 * pc[0], f'share of random sets beyond 5th/95th percentile of {k}': float(((pc[1:] <= .05) | (pc[1:] >= .95)).mean())})
            nu.append(r)
    NU = pd.DataFrame(nu); save(NU, 'nsclc_random_set_null'); print(NU.T.to_string(), flush=True)
    ty = []; rT = rk(T, U); rl = {c: rT[labels == c] for c in ['LUAD', 'LUSC']}; hl = ref['TCGA lung, unseen']
    for c in sorted(set(labels) - {'LUAD', 'LUSC'}):
        q = Contrast({'x': rT[labels == c]}, rl); r = dict(aimed_at=c, genes_up=len(q.up), genes_down=len(q.dn), n_type=int((labels == c).sum()))
        if min(len(q.up), len(q.dn)) < 10: r['note'] = 'fewer than 10 genes per side; not scored'; ty.append(r); continue
        b = q(hl); r.update(unseen_lung_median=np.median(b), unseen_lung_q95=np.quantile(b, .95), external_MESO_median=np.median(q(ref['external mesothelioma'])))
        for p, v in prb.items(): s1 = float(q(v[None])[0]); r[f'{p} score'] = s1; r[f'{p} percentile in unseen lung'] = 100 * np.mean(b < s1)
        ty.append(r)
    TY = pd.DataFrame(ty); save(TY, 'nsclc_direction_null'); print(TY.sort_values('patient, salmon score', ascending=False).to_string(), flush=True)

    # does brain tissue or a background floor push lung tumours up to the patient?
    N0, ts = d['N0'], d['ts']; cb = N0.loc[ts.index[ts.detailed_category.isin(OD.REGIONS['cerebellum'])]].to_numpy()[:, d['ok']].mean(0); rd = np.random.default_rng(SEED); dp = []
    for nm, v in {'TCGA lung, unseen, ordinary': TL[~inmap & ~hard], 'TCGA lung, unseen, hard': TL[~inmap & hd], 'lung brain metastases GSE271259': ex['GSE271259'][0], 'sarcomatoid lung GSE110205': ex['GSE110205'][0][np.isin(ex['GSE110205'][1], ['pleomorphic carcinoma', 'spindle cell carcinoma', 'giant cell carcinoma', 'carcinosarcoma'])], 'external sarcomatoid mesothelioma': np.concatenate([X[k][hist[k] == 'Sarcomatoid'] for k in ['MESOMICS', 'GSE327166']])}.items():
        m = U & cov(v); y = np.where(np.isnan(v), 0, v); norm = lambda q: q / q[:, meas_m(v)].sum(1, keepdims=True) * 1e6; y = norm(y); c1 = norm(np.where(meas_m(v), cb, 0)[None]); fl = np.exp2(rd.normal(0, 1.5, y.shape))
        for pn, q in {'none': y, '10% cerebellum': .9 * y + .1 * c1, '30% cerebellum': .7 * y + .3 * c1, '50% cerebellum': .5 * y + .5 * c1, 'floor, median 1 TPM': y + fl, 'floor, median 3 TPM': y + 3 * fl, '30% cerebellum + floor 3 TPM': .7 * y + .3 * c1 + 3 * fl}.items():
            for n in ['MESO vs NSCLC', 'MESO vs hard NSCLC'] + HALF: z = CT[n](q, m); pm = min(float(CT[n](w, m)[0]) for w in PT.values()); dp.append(dict(group=nm, n=len(v), perturbation=pn, contrast=n, median=np.median(z), max=z.max(), patient_lower_of_two_tables=pm, n_at_or_above_patient=int((z >= pm).sum())))
    save(pd.DataFrame(dp), 'nsclc_displacement'); print(pd.DataFrame(dp).to_string(), flush=True)

    # ---- 4.3 sarcomatoid versus epithelial parts of the same tumour (GeoMx), and microarray cohorts for large-cell and sarcomatoid cases
    q = pd.read_csv(L_ / 'GSE289483_processed_q3norm_gene_expr.csv.gz', index_col=0); an = pd.DataFrame([dict(roi=f1('Library name: (.*)', s), patient=f1('patientid: (.*)', s), component=f1('component: (.*)', s), segment=f1('segmentation: (.*)', s)) for s in soft('GSE289483')]).set_index('roi').reindex(q.columns); assert an.patient.notna().all()
    v = align(q, bysym); m = U & cov(v); an['genes'] = int(m.sum())
    for n, c in CT.items(): an[n] = c(v, m); an[f'patient_salmon_{n}'] = float(c(PT['salmon'], m)[0]); an[f'patient_vendor_{n}'] = float(c(PT['vendor'], m)[0])
    q3 = q.T.astype(float); an['CLDN4_q3'], an['CLDN4_over_region_minimum'] = q3['CLDN4'], q3['CLDN4'] / q3.min(axis=1); an['keratin_mean_log2_q3'] = np.log2(q3[[g for g in KERATINS if g in q3]] + 1).mean(axis=1); an['keratins_measured'] = '; '.join(g for g in KERATINS if g in q3)
    GX = an[an.segment != 'CD45+'].groupby(['patient', 'component']).agg(regions=('segment', 'size'), CLDN4_q3=('CLDN4_q3', 'median'), CLDN4_over_region_minimum=('CLDN4_over_region_minimum', 'median'), keratin_mean_log2_q3=('keratin_mean_log2_q3', 'median'), genes=('genes', 'first'), **{n: (n, 'mean') for n in CT}, **{f'patient_salmon_{n}': (f'patient_salmon_{n}', 'first') for n in CT}, **{f'patient_vendor_{n}': (f'patient_vendor_{n}', 'first') for n in CT}).reset_index(); save(GX, 'nsclc_geomx_components'); an['patient_id'] = an.patient; save(an.drop(columns='patient').reset_index(names='roi'), 'nsclc_geomx_regions'); print(GX.to_string(), flush=True)
    a, b = [rk(ex[k][0], U & cov(ex['GSE248378'][0]) & cov(ex['GSE253564'][0])) for k in ['GSE253564', 'GSE248378']]; c = np.corrcoef(a, b)[:len(a), len(a):]; ia, ib = [int(np.flatnonzero(ex[k][1] == 'sarcomatoid')[0]) for k in ['GSE253564', 'GSE248378']]
    S4['sarcomatoid_pair_durva026_POD26R'] = dict(rank_correlation=float(c[ia, ib]), durva026_best_match=str(ex['GSE248378'][2][c[ia].argmax()]), POD26R_best_match=str(ex['GSE253564'][2][c[:, ib].argmax()]), median_other_pairs=float(np.median(c)), pairs_over_0_95=int((c > .95).sum())); print(S4['sarcomatoid_pair_durva026_POD26R'], flush=True)
    def series(g):
        with gzip.open(L_ / f'{g}_series_matrix.txt.gz', 'rt') as h:
            hd_ = []
            for i, l in enumerate(h):
                if l.startswith('!Sample_'): hd_.append([x.strip('"') for x in l.rstrip('\n').split('\t')])
                if l.startswith('!series_matrix_table_begin'): break
        return pd.read_csv(L_ / f'{g}_series_matrix.txt.gz', sep='\t', skiprows=i + 1, index_col=0, comment='!'), hd_
    def annot(p):
        with gzip.open(L_ / f'{p}.annot.gz', 'rt') as h: i = next(i for i, l in enumerate(h) if l.startswith('!platform_table_begin'))
        a = pd.read_csv(L_ / f'{p}.annot.gz', sep='\t', skiprows=i + 1, usecols=['ID', 'Gene symbol'], low_memory=False).dropna(); return a[~a['Gene symbol'].str.contains('///')].set_index('ID')['Gene symbol']
    def togene(x, a):        # one probe per gene: the one with the highest mean over the platform's cohorts
        x = x[x.index.isin(a.index)]; s = pd.Series([bysym(a[i]) for i in x.index], index=x.index); x = x[s.notna()]; s = s.dropna(); o = x.mean(1).sort_values(ascending=False, kind='stable').index; keep = s[o][~s[o].duplicated()]; return x.loc[keep.index].set_axis(keep.values).reindex(genes).T.to_numpy(float)
    ch = lambda hd_, key: next([y.split(': ', 1)[1] for y in r[1:]] for r in hd_ if r[0].startswith('!Sample_char') and any(y.startswith(key) for y in r[1:])); ar = []
    (a1, h1), (a2, h2), (a3, h3) = series('GSE37745'), series('GSE51024'), series('GSE41271'); v12 = togene(pd.concat([a1, a2], axis=1), annot('GPL570')); g12 = np.r_[[{'adeno': 'lung adenocarcinoma', 'squamous': 'lung squamous', 'large': 'lung large-cell carcinoma'}[x] for x in ch(h1, 'histology')], ['mesothelioma' if x.startswith('Mal') else 'normal lung' for x in ch(h2, 'sample type')]].astype(object); c12 = np.r_[np.repeat('GSE37745', a1.shape[1]), np.repeat('GSE51024', a2.shape[1])]; v3, g3 = togene(a3, annot('GPL6884')), np.array(ch(h3, 'histology'), object)
    for v, g, c in [(v12, g12, c12), (v3, g3, np.repeat('GSE41271', len(g3)))]:
        m = U & cov(v)
        for n, ct_ in CT.items():
            s = ct_(v, m)
            for co, gg in sorted(set(zip(c, g))):
                w = (c == co) & (g == gg); r = dict(contrast=n, cohort=co, group=gg, n=int(w.sum()), genes=int(m.sum()), genes_up=int(m[ct_.up].sum()), genes_down=int(m[ct_.dn].sum()), min=s[w].min(), median=np.median(s[w]), max=s[w].max())
                if c[0] != 'GSE41271': me = s[g == 'mesothelioma']; r.update(AUC_mesothelioma_vs_group=auc1(me, s[w]) if gg != 'mesothelioma' else np.nan, n_at_or_above_mesothelioma_5th_percentile=int((s[w] >= np.quantile(me, .05)).sum()), n_at_or_above_mesothelioma_median=int((s[w] >= np.median(me)).sum()))
                else: o = s[np.isin(g, ['Adenocarcinoma', 'Squamous'])]; r.update(percentiles_within_adeno_and_squamous='; '.join(f'{100 * np.mean(o < x):.0f}' for x in np.sort(s[w])) if w.sum() <= 5 else '')
                ar.append(r)
    AR = pd.DataFrame(ar); save(AR, 'nsclc_arrays'); print(AR.to_string(), flush=True)

    # ---- 4.4 markers, descriptive
    mk = []; mg = {'TCGA LUAD': TL[typ == 'LUAD'], 'TCGA LUSC': TL[typ == 'LUSC'], 'TCGA lung, hard (marker-null or mesenchymal-like)': TL[hd], **{f'mesothelioma {h_.lower()} (3 cohorts)': np.concatenate([(ML if k == 'TCGA MESO' else X[k])[hist[k] == h_] for k in hist]) for h_ in ['Epithelioid', 'Biphasic', 'Sarcomatoid']}, 'lung brain mets GSE271259': ex['GSE271259'][0], 'lung brain mets GSE245467': ex['GSE245467'][0], 'FFPE capture lung GSE253564': ex['GSE253564'][0][nsc], 'sarcomatoid lung GSE110205': ex['GSE110205'][0][np.isin(ex['GSE110205'][1], psc)], 'Caris lung case': ex['Caris lung'][0], 'Caris rectal case': ex['Caris rectal'][0], 'Caris pancreatic case': ex['Caris pancreatic'][0]}
    for g in LUNG_MARKERS:
        if g not in gi.index: mk.append(dict(gene=g, note='not among shared genes')); continue
        r = dict(gene=g, on_caris_panel=bool(onp[gi[g]]), assay_robust=bool(lev5[gi[g]]), **{f'patient_{t}_TPM': float(tpo(v, UN)[0, gi[g]]) for t, v in PT.items()})
        for n, v in mg.items(): x = tpo(v, meas_m(v))[:, gi[g]]; r[f'{n} | n'] = len(x); r[f'{n} | median'] = np.median(x); r[f'{n} | q10'] = np.quantile(x, .1); r[f'{n} | q90'] = np.quantile(x, .9); r[f'{n} | n_at_or_below_patient_salmon'] = int((x <= r['patient_salmon_TPM']).sum())
        mk.append(r)
    MK = pd.DataFrame(mk); save(MK, 'nsclc_markers'); print(MK[[c for c in MK if 'q10' not in c and 'q90' not in c and '| n' not in c]].to_string(), flush=True)
    S4['patient_scores'] = {t: {n: float(c(v)[0]) for n, c in CT.items()} for t, v in PT.items()}; S4['patient_multilab'] = {t: [float(np.mean([c(v)[0] for c in fo.values()])), float(np.min([c(v)[0] for c in fo.values()])), float(np.max([c(v)[0] for c in fo.values()]))] for t, v in PR.items()}; print(S4['patient_scores'], S4['patient_multilab'], flush=True)
    return dict(HD=hd, SM=SM, GR=GR, GS=GS, NB=NB, TY=TY, AR=AR, GX=GX, SUB=SUB, CT=list(CT), kq=kq)


def main():
    t0 = time.time(); fetch(); fetch_lung(); O.mkdir(exist_ok=True, parents=True); S = {}; save = lambda df, n: df.to_csv(O / f'{n}.tsv', sep='\t', index=False, float_format='%.6g')
    for p in sorted(CM.rglob('*')):
        if p.is_file(): OD.track(p)
    for p in [Path(__file__), ROOT / 'analysis/outlier_decomposition.py']: OD.track(p)
    meta, labels, genes0, T0, Pv0, ts, N0, ext0, absent, pm, al, raw = OD.load(); labels = labels.astype(object)
    sal = pd.read_csv(OD.track(ROOT / 'results/requant/salmon_gencode_v23_gene_tpm.tsv'), sep='\t').set_index('sym').salmon_v23_TPM; sal = sal.groupby([al(g) for g in sal.index]).sum()
    flt = pd.read_csv(OD.track(ROOT / 'results/capture-robust-map/gene_filters.tsv.gz'), sep='\t').set_index('gene')
    ok = np.isin(genes0, flt.index); assert ok.sum() == len(flt) == 17724; genes = genes0[ok]; flt = flt.loc[genes]; T = T0[:, ok]; G = len(genes); gs = set(genes); refmed = np.median(T, axis=0); del T0
    PT = {'salmon': sal.reindex(genes).to_numpy()[None], 'vendor': Pv0[:, ok]}
    panel = {al(g) for g in OD.track(R / 'caris-panel/caris_720_genes.txt').read_text().split()}; onp = np.isin(genes, list(panel))

    # ---- new and earlier cohorts on the same genes; NaN = gene not measured
    h = pd.read_csv(R / 'hgnc_complete_set.txt', sep='\t', low_memory=False); e2s = {e: al(s) for e, s in zip(h.ensembl_gene_id, h.symbol) if isinstance(e, str)}; prev = {}
    for c in ['alias_symbol', 'prev_symbol']:
        for s, q in zip(h.symbol, h[c].fillna('')): prev.update({x: al(s) for x in q.split('|') if x})
    bysym = lambda s: al(s) if al(s) in gs else (prev[s] if prev.get(s) in gs else None); byens = lambda e: e2s.get(e.split('.')[0])
    L = OD.covariates(genes, pm, al).exon_union.to_numpy(); L = np.where(np.isnan(L), np.nanmedian(L), L)
    def align(df, mapper, counts=False):
        g = pd.Series([mapper(str(i)) for i in df.index], index=df.index); v = df[g.notna().values].groupby(g.dropna().values).sum().reindex(genes).T.to_numpy(float); v = v / L if counts else v
        return v / np.nansum(v, 1, keepdims=True) * 1e6
    C, lab_ = {}, {}
    for k, v in ext0.items():
        a = v.to_numpy()[:, ok]; all_nan = np.isnan(a).all(0); a = np.where(np.isnan(a) & ~all_nan, 0, a); n = {'MESOMICS (MESO)': 'MESOMICS', 'GSE327166 (MESO)': 'GSE327166', 'GSE183653 (meningioma)': 'MEN GSE183653', 'GSE252291 (meningioma)': 'MEN GSE252291'}[k]; C[n] = a; lab_[n] = np.array(v.index, dtype=object)
    bc = pd.read_csv(CM / 'GSE287322_RAW_COUNTS_allsamples.txt.gz', sep='\t', index_col=0)
    soft = gzip.open(CM / 'GSE287322_family.soft.gz', 'rt').read().split('^SAMPLE = ')[1:]; geno = {re.search(r'!Sample_title = (.*)', s)[1].strip(): re.search(r'genotype: (.*)', s)[1].strip() for s in soft}
    gmap = {'NF2': 'MEN-NF2', 'BAP1': 'MEN-BAP1', 'H3K27me3 loss': 'MEN-H3K27me3loss'}; assert set(geno) == set(bc.columns)
    C['GSE287322'] = align(bc, bysym, True); lab_['GSE287322'] = np.array(bc.columns, dtype=object); g287 = np.array([gmap[geno[c]] for c in bc.columns], dtype=object)
    cup = cup_annotation(); cd = {s: pd.read_csv(CM / f'cupp_expression/{s}.star_gene_counts.tsv', sep='\t', skiprows=1).iloc[4:].set_index('gene_id') for s in cup.case}
    ct = pd.DataFrame({s: d.tpm_unstranded for s, d in cd.items()}); cn = pd.DataFrame({s: d.unstranded for s, d in cd.items()}).astype(float)
    par = ct.index.str.contains('_PAR_Y'); C['CUP'] = align(ct[~par], byens); lab_['CUP'] = cup.case.to_numpy(object); cc = align(cn[~par], byens, True); del cd
    # known-label controls that are neither mesothelioma nor meningioma
    bm = pd.read_excel(OD.track(CC / 'GSE245467_Brainmets_raw_counts.xlsx')).set_index('#NAME'); C['BM GSE245467'] = align(bm, bysym, True); bmt = np.array([{'BRE': 'breast', 'LUN': 'lung', 'MEL': 'melanoma', 'RCC': 'kidney'}[c[:3]] for c in bm.columns])
    b3 = pd.read_csv(OD.track(CC / 'GSE345865_BCBM_RNAseq_TPM.txt.gz'), sep='\t', low_memory=False).set_index('Gene_Symbol').iloc[:, 8:]; C['BRCA GSE345865'] = align(b3, bysym)
    save(pd.DataFrame([dict(cohort=k, n=len(v), genes_measured_of_17724=int((~np.isnan(v).all(0)).sum())) for k, v in C.items()]), 'cohort_gene_coverage')

    core = ['MESOMICS', 'GSE327166', 'MEN GSE183653', 'MEN GSE252291', 'GSE287322', 'CUP']; meas = np.all([~np.isnan(C[k]).any(0) for k in core], axis=0)
    lev5 = flt.retained_level5.to_numpy(bool); U = meas & lev5 & ~onp; U5 = meas & lev5; UN = meas & ~onp; g_ = genes[U]
    S['gene_sets'] = dict(shared=G, measured_in_every_cohort=int(meas.sum()), assay_robust_level5=int(lev5.sum()), primary_measured_robust_offpanel=int(U.sum()), robust_including_panel=int(U5.sum()), offpanel_all_levels=int(UN.sum()), caris_panel_genes_among_shared=int(onp.sum()))
    measd = {k: ~np.isnan(C[k]).any(0) for k in C}
    for k in C: C[k] = np.where(np.isnan(C[k]), refmed, C[k])            # touches only genes outside the core universe, and the two control cohorts
    print(S['gene_sets'], flush=True)

    tl = pd.read_csv(OD.track(R / 'TCGA_MESO_clinical.tsv'), sep='\t'); tl = dict(zip(tl.sampleID, tl.histological_type)); M = np.flatnonzero(labels == 'MESO')
    hT = np.array([str(tl.get(i, '')).replace(' mesothelioma', '') for i in meta.index[M]]); hT = np.where(np.isin(hT, ['Epithelioid', 'Biphasic', 'Sarcomatoid']), hT, 'Not specified')
    cl = pd.read_excel(R / 'MESOMICS_TableS2-3_SamplesOverview.xlsx', header=2).set_index('Sample').Type.map({'MME': 'Epithelioid', 'MMB': 'Biphasic', 'MMS': 'Sarcomatoid'}); gm = pd.read_csv(R / 'meso-extra/GSE327166_bulkRNA_sample_metadata.tsv.gz', sep='\t').set_index('dbgap_id')
    hist = {'TCGA MESO': hT, 'MESOMICS': cl.reindex(lab_['MESOMICS']).fillna('Not specified').to_numpy(), 'GSE327166': gm.prox_slide_histology.reindex(lab_['GSE327166']).to_numpy()}
    gt = gzip.open(OD.track(R / 'lineage/GSE183653_family.soft.gz'), 'rt').read().split('^SAMPLE = ')[1:]; gr = {re.search(r'!Sample_description = (M\d+)\s', s)[1]: 'grade ' + re.search(r'grade: (\S+)', s)[1] for s in gt}
    grade = np.array([gr.get(i, 'unknown') for i in lab_['MEN GSE183653']]); S['histology_counts'] = {k: pd.Series(v).value_counts().to_dict() for k, v in hist.items()}; S['GSE183653_grades'] = pd.Series(grade).value_counts().to_dict(); print(S['histology_counts'], S['GSE183653_grades'], flush=True)
    assert (grade != 'unknown').all()
    # depth / silent-gene descriptors, conversion check, duplicate check
    sil = flt.silent_in_TCGA.to_numpy(bool) & meas; rr = lambda v, m=U: OD.ranks(v[:, m]).astype(np.float64)
    qc = lambda v: dict(median_zero_genes=float(np.median((v[:, meas] == 0).mean(1))), median_silent_genes_over_1TPM=float(np.median((v[:, sil] / v[:, meas].sum(1, keepdims=True) * 1e6 > 1).mean(1))), median_panel_TPM_share=float(np.median(v[:, onp & meas].sum(1) / v[:, meas].sum(1))))
    save(pd.DataFrame([dict(cohort=k, n=len(v), **qc(v)) for k, v in {'patient, Salmon': PT['salmon'], 'patient, vendor': PT['vendor'], 'TCGA': T, **C}.items()]), 'cohort_assay_descriptors')
    a, b = rr(C['CUP']), rr(cc); S['counts_to_TPM_check_CUP'] = dict(n=len(a), median_rank_correlation=float(np.median([np.corrcoef(x, y)[0, 1] for x, y in zip(a, b)])), median_rank_distance=float(np.median(np.sqrt(((a - b) ** 2).sum(1)))))
    Z = {k: rr(C[k]) for k in core}; z1 = {k: (v - v.mean(1, keepdims=True)) / v.std(1, keepdims=True) / np.sqrt(v.shape[1]) for k, v in Z.items()}; dup = []
    for x, y in [('MEN GSE183653', 'MEN GSE252291'), ('MEN GSE183653', 'GSE287322'), ('MEN GSE252291', 'GSE287322')]: c = z1[x] @ z1[y].T; dup.append(dict(cohort_a=x, cohort_b=y, max_correlation=c.max(), median_correlation=np.median(c), pairs_over_0_97=int((c > .97).sum())))
    for x in ['MEN GSE183653', 'MEN GSE252291', 'GSE287322']: c = z1[x] @ z1[x].T; np.fill_diagonal(c, np.nan); dup.append(dict(cohort_a=x, cohort_b=x, max_correlation=np.nanmax(c), median_correlation=np.nanmedian(c), pairs_over_0_97=int((c > .97).sum() // 2)))
    save(pd.DataFrame(dup), 'meningioma_cohort_overlap_check')

    # ================================================================ 1. neighbours with the new classes available
    ids = {'TCGA': np.array(meta.index, dtype=object), **lab_}; cls = {'TCGA': labels, 'MESOMICS': np.repeat('MESO', len(C['MESOMICS'])).astype(object), 'GSE327166': np.repeat('MESO', len(C['GSE327166'])).astype(object), 'MEN GSE183653': np.repeat(MEN[0], 185).astype(object), 'MEN GSE252291': np.repeat(MEN[1], 279).astype(object), 'GSE287322': g287, 'CUP': np.repeat('CUP', len(cup)).astype(object)}
    X = {'TCGA': T, **C}; noneR = {k: (hist[k] == 'Biphasic') | (hist[k] == 'Sarcomatoid') for k in hist}; LC = nsclc(dict(locals()), S, save); print('nsclc', round(time.time() - t0), flush=True)
    if 'nsclc' in sys.argv[1:]: figure_nsclc(LC, S); return      # development shortcut: section 4 only, no manifest
    def space(parts, mask=U, keep=None):
        v = np.concatenate([X[p] for p in parts]); l = np.concatenate([cls[p] for p in parts]); i = np.concatenate([np.char.add(p + ':', ids[p].astype(str)) for p in parts]).astype(object); m = np.ones(len(l), bool) if keep is None else keep(l, i)
        sp = OD.Space(v[m], mask, l[m]); sp.ids = i[m]; return sp
    MC = ['MEN GSE183653', 'MEN GSE252291', 'GSE287322']; FULL = ['TCGA'] + MC + ['CUP']; rows, nb, cdist = [], [], []
    def patient(sp, name, tables=('salmon', 'vendor')):
        for t in tables:
            q = sp.project_ranks(OD.ranks(PT[t][:, sp.mask]))
            for k in SP:
                d = np.sqrt(sp.dist(q[k], k)[0]); o = np.argsort(d, kind='stable'); l = sp.labels[o]; cl_ = coarse(l); first = lambda w: int(np.argmax(w) + 1) if w.any() else np.nan; near5 = lambda w: float(d[o][w][:5].mean()) if w.sum() >= 5 else np.nan
                men = cl_ == 'MENINGIOMA'
                rows.append(dict(reference=name, reference_n=len(l), genes=int(sp.mask.sum()), table=t, space=k, neighbours=OD.counts(l[:K]), n_MESO=int((l[:K] == 'MESO').sum()), n_meningioma=int(men[:K].sum()), n_BAP1_meningioma=int((l[:K] == 'MEN-BAP1').sum()), n_CUP=int((l[:K] == 'CUP').sum()), d15=d[o][K - 1], reference_max_d15=sp.loo[k].max(), percentile=100 * np.mean(sp.loo[k] <= d[o][K - 1]),
                    first_nonMESO_rank=first(l != 'MESO'), first_nonMESO=l[l != 'MESO'][0], first_meningioma_rank=first(men), first_BAP1_meningioma_rank=first(l == 'MEN-BAP1'), first_CUP_rank=first(l == 'CUP'), mean_distance_5_nearest_MESO=near5(l == 'MESO'), mean_distance_5_nearest_meningioma=near5(men), mean_distance_5_nearest_BAP1_meningioma=near5(l == 'MEN-BAP1'), mean_distance_5_nearest_CUP=near5(l == 'CUP')))
                if name == 'TCGA + meningioma + CUP': nb.extend(dict(table=t, space=k, rank=r + 1, sample=sp.ids[o[r]], label=l[r], distance=d[o[r]]) for r in range(30))
            if name in ('TCGA + meningioma + CUP', 'TCGA + meningioma + CUP + external MESO'):
                x = sp.ref['all'].astype(float); u = sorted(set(sp.labels)); dc = {c: float(np.sqrt(((q['all'][0] - x[sp.labels == c].mean(0)) ** 2).sum())) for c in u}
                cdist.extend(dict(reference=name, table=t, label=c, n=int((sp.labels == c).sum()), distance_to_class_average=v, order=i + 1) for i, (c, v) in enumerate(sorted(dc.items(), key=lambda z: z[1])))
    sp0 = space(['TCGA']); patient(sp0, 'TCGA only'); del sp0
    sp = space(FULL); patient(sp, 'TCGA + meningioma + CUP'); s5 = space(FULL, U5); patient(s5, 'TCGA + meningioma + CUP, panel genes kept'); del s5
    s5 = space(FULL, meas); patient(s5, 'TCGA + meningioma + CUP, all measured genes (no filter)'); del s5
    s2 = space(FULL + ['MESOMICS', 'GSE327166']); patient(s2, 'TCGA + meningioma + CUP + external MESO'); del s2; gc.collect()
    s3 = space(FULL, keep=lambda l, i: l != 'MESO'); patient(s3, 'MESO removed (what comes second?)'); del s3; gc.collect()
    s4 = space(MC + ['CUP', 'TCGA'], keep=lambda l, i: (np.char.startswith(l.astype(str), 'MEN')) | (l == 'CUP') | (l == 'MESO')); patient(s4, 'only MESO, meningioma and CUP'); del s4
    rng = np.random.default_rng(SEED); dn = []
    for it in range(20):                     # equal class size: 87 meningiomas including all 13 BAP1-altered
        def keep(l, i):
            men = np.flatnonzero(np.char.startswith(l.astype(str), 'MEN') & (l != 'MEN-BAP1')); m = ~np.char.startswith(l.astype(str), 'MEN') | (l == 'MEN-BAP1'); m[rng.choice(men, 87 - 13, replace=False)] = True; return m
        n0 = len(rows); s = space(FULL, keep=keep); patient(s, 'meningioma thinned to 87', ('salmon',)); dn.extend(dict(draw=it, **{k: r[k] for k in ['space', 'n_MESO', 'n_meningioma', 'n_CUP', 'neighbours']}) for r in rows[n0:]); del rows[n0:], s
    save(pd.DataFrame(dn), 'patient_neighbours_thinned_meningioma'); PN = pd.DataFrame(rows); save(PN, 'patient_neighbours'); save(pd.DataFrame(nb), 'patient_nearest_30'); save(pd.DataFrame(cdist), 'patient_class_average_distances')
    print(PN.drop(columns=['reference_max_d15']).to_string(), flush=True); print(pd.DataFrame(dn).groupby('space')[['n_MESO', 'n_meningioma', 'n_CUP']].agg(['min', 'median', 'max']), round(time.time() - t0), flush=True)

    # leave-one-out recovery on the full reference
    rec, cupn = [], {}
    def recovery(l, truth, name, k):
        v, vc = vote(l), vote(coarse(l.ravel()).reshape(l.shape))
        for t in pd.unique(truth):
            w = truth == t; own = 'MENINGIOMA' if str(t).startswith('MEN') else t; wrong = pd.Series(vc[w][vc[w] != own]).value_counts()
            rec.append(dict(test=name, space=k, true_class=t, n=int(w.sum()), top_label_exact_class=int((v[w] == t).sum()), top_label_disease=int((vc[w] == own).sum()), top_label_MESO=int((vc[w] == 'MESO').sum()), MESO_majority_8of15=int(((l[w] == 'MESO').sum(1) >= 8).sum()), at_least_14_MESO=int(((l[w] == 'MESO').sum(1) >= 14).sum()), top_label_meningioma=int((vc[w] == 'MENINGIOMA').sum()), top_label_CUP=int((vc[w] == 'CUP').sum()), mean_own_class_neighbours=float((l[w] == t).sum(1).mean()), wrong_labels='; '.join(f'{a} {b}' for a, b in wrong.items())))
    for k in SP:
        o, _ = order(sp, k, True); l = sp.labels[o[:, :K]]; recovery(l, sp.labels, 'leave-one-out, full reference', k)
        cupn[k] = (l[sp.labels == 'CUP'], np.array([i.split(':')[1] for i in sp.ids[sp.labels == 'CUP']]))
        for e in ['MESOMICS', 'GSE327166', 'BM GSE245467', 'BRCA GSE345865']:
            oo, _ = order(sp, k, q=sp.project_ranks(OD.ranks(X[e][:, U]))[k]); tr = hist[e] if e in hist else np.repeat('all', len(X[e])); ll = sp.labels[oo[:, :K]]
            recovery(ll, np.array([f'{e} | {x}' for x in tr], dtype=object), 'external cohort placed on full reference', k)
    # cross-cohort: whole cohort removed before fitting
    for tr, te in [(['MEN GSE183653'], 'MEN GSE252291'), (['MEN GSE252291'], 'MEN GSE183653'), (['MEN GSE183653'], 'GSE287322'), (['MEN GSE252291'], 'GSE287322'), (['GSE287322'], 'MEN GSE183653'), (['GSE287322'], 'MEN GSE252291'), (['MEN GSE183653', 'MEN GSE252291'], 'GSE287322'), (MC, 'CUP'), ([], 'GSE287322')]:
        s = space(['TCGA'] + tr + (['CUP'] if te != 'CUP' else [])); q = s.project_ranks(OD.ranks(X[te][:, U]))
        for k in SP:
            oo, _ = order(s, k, q=q[k]); ll = s.labels[oo[:, :K]]; recovery(ll, cls[te], f"train {' + '.join(tr) or 'no meningioma'}; test {te}", k)
            if te == 'CUP': cupn['heldout ' + k] = (ll, lab_['CUP'])
        del s; gc.collect()
    RC = pd.DataFrame(rec); save(RC, 'class_recovery'); print(RC[(RC.space != 'var2000') & (RC.true_class.str.startswith('MEN') | RC.true_class.isin(['CUP', 'MESO']) | RC.true_class.str.contains(r'\|'))].drop(columns=['mean_own_class_neighbours']).to_string(), round(time.time() - t0), flush=True)

    # stress: would a meningioma, CUP or mesothelioma pushed as far out as the patient still be recognised? own cohort removed before fitting
    rs = np.random.default_rng(SEED); cbl = N0.loc[ts.index[ts.detailed_category.isin(OD.REGIONS['cerebellum'])]].to_numpy()[:, ok].mean(0); cbl = cbl / cbl.sum() * 1e6; st = []
    for te, ref_ in [('GSE287322', ['TCGA', 'MEN GSE183653', 'MEN GSE252291', 'CUP']), ('MEN GSE252291', ['TCGA', 'MEN GSE183653', 'GSE287322', 'CUP']), ('MEN GSE183653', ['TCGA', 'MEN GSE252291', 'GSE287322', 'CUP']), ('CUP', ['TCGA'] + MC), ('MESOMICS', FULL), ('GSE327166', FULL)]:
        s = space(ref_); v = X[te] / X[te].sum(1, keepdims=True) * 1e6; fl = np.exp2(rs.normal(0, 1.5, v.shape)); ep = rs.standard_normal(v.shape); nz = lambda w, sd: np.maximum(np.exp2(np.log2(w + 1) + sd * ep) - 1, 0); mx = OD.mix(v, cbl, .1)
        for pn, w in {'none': v, 'floor 1 TPM': v + fl, 'floor 3 TPM': v + 3 * fl, 'floor 1 TPM + noise SD 1': nz(v + fl, 1), 'floor 1 TPM + noise SD 1.5': nz(v + fl, 1.5), 'floor 1 TPM + noise SD 2': nz(v + fl, 2), '10% cerebellum + floor 1 TPM + noise SD 1.5': nz(mx + fl, 1.5)}.items():
            q = s.query(w)
            for k in SP:
                pt = PN[(PN.reference == 'TCGA + meningioma + CUP') & (PN.table == 'salmon') & (PN.space == k)].iloc[0]; vc = vote(coarse(q[k]['lab'].ravel()).reshape(q[k]['lab'].shape))
                for g in pd.unique(cls[te]): z = cls[te] == g; st.append(dict(test_cohort=te, group=g, n=int(z.sum()), distortion=pn, space=k, median_d15=float(np.median(q[k]['d15'][z])), patient_d15=pt.d15, n_top_meningioma=int((vc[z] == 'MENINGIOMA').sum()), n_top_MESO=int((vc[z] == 'MESO').sum()), n_MESO_at_or_above_patient=int((q[k]['n_meso'][z] >= pt.n_MESO).sum())))
        del s; gc.collect()
    ST = pd.DataFrame(st); save(ST, 'distortion_stress_test'); print(ST[ST.space != 'var2000'].to_string(), round(time.time() - t0), flush=True)

    # batch: can cohort alone be read off within one disease, and how do cohort gaps compare with disease gaps?
    bt = []; TM = rr(T[M])
    for nm, d in [('meningioma', {k: Z[k] for k in MC}), ('mesothelioma', {'TCGA MESO': TM, 'MESOMICS': Z['MESOMICS'], 'GSE327166': Z['GSE327166']})]:
        x = np.concatenate(list(d.values())); y = np.concatenate([np.repeat(k, len(v)) for k, v in d.items()]); q = OD.sqd(x, x); np.fill_diagonal(q, np.inf); v = vote(y[np.argsort(q, 1)[:, :K]])
        for c in d: bt.append(dict(test=f'cohort identity within {nm}', group=c, n=int((y == c).sum()), value=float((v[y == c] == c).mean()), meaning='share whose 15 neighbours point to their own cohort'))
        for a, b in itertools.combinations(d, 2): bt.append(dict(test=f'distance between {nm} cohort averages', group=f'{a} vs {b}', n=len(d[a]) + len(d[b]), value=float(np.sqrt(((d[a].mean(0) - d[b].mean(0)) ** 2).sum())), meaning='rank distance'))
    mo = {'TCGA MESO': TM, 'MESOMICS': Z['MESOMICS'], 'GSE327166': Z['GSE327166']}; mn = {k: Z[k] for k in MC}
    for a in mo:
        for b in mn: bt.append(dict(test='distance between mesothelioma and meningioma averages', group=f'{a} vs {b}', n=len(mo[a]) + len(mn[b]), value=float(np.sqrt(((mo[a].mean(0) - mn[b].mean(0)) ** 2).sum())), meaning='rank distance'))
    l, ci = cupn['all']; pres = cup.set_index('case').preservation.reindex(ci).to_numpy()
    for p in sorted(set(pres)): bt.append(dict(test='CUP neighbours of a CUP, by preservation', group=p, n=int((pres == p).sum()), value=float((l[pres == p] == 'CUP').sum(1).mean()), meaning='mean of 15 (leave-one-out, full reference)'))
    BT = pd.DataFrame(bt); save(BT, 'batch_checks'); print(BT.to_string(), flush=True)

    # ================================================================ 2. mesothelioma versus meningioma
    P = {t: rr(v) for t, v in PT.items()}; hc = {}; con, ginfo, ho = [], [], []
    noneR = {k: (hist[k] == 'Biphasic') | (hist[k] == 'Sarcomatoid') for k in mo}
    for sig, A in [('all mesotheliomas', mo), ('non-epithelioid mesotheliomas only', {k: v[noneR[k]] for k, v in mo.items()}), ('all mesotheliomas, genes stable between laboratories', mo)]:
        stable = 'stable' in sig; pair = {(i, j): aucs(A[i], mn[j]) for i in A for j in mn}
        for n in [N_SIDE] + N_SIDE_SENS:
            folds = {}
            for i in mo:
                for j in mn:
                    c = Contrast({k: v for k, v in A.items() if k != i}, {k: v for k, v in mn.items() if k != j}, n, pair, stable); folds[i, j] = c; a, b = c(mo[i]), c(mn[j]); ta = c(A[i]) if len(A[i]) else a
                    ho.append(dict(signature=sig, genes_per_side=n, heldout_MESO=i, heldout_meningioma=j, genes_up=len(c.up), genes_down=len(c.dn), n_MESO=len(ta), n_meningioma=len(b), AUC=auc1(ta, b), MESO_wrong_side=int((ta <= 0).sum()), meningioma_wrong_side=int((b >= 0).sum()), patient_salmon=float(c(P['salmon'])[0]), patient_vendor=float(c(P['vendor'])[0]), MESO_median=float(np.median(ta)), meningioma_median=float(np.median(b)), meningioma_max=float(b.max()), n_MESO_at_or_above_patient=int((ta >= c(P['salmon'])[0]).sum()), n_meningioma_at_or_above_patient=int((b >= min(c(P['salmon'])[0], c(P['vendor'])[0])).sum())))
            fin = Contrast(A, mn, n, pair, stable); hc[sig, n] = (fin, folds); ginfo.append(dict(signature=sig, genes_per_side=n, genes_passing_AUC_up=fin.n_pass[0], genes_passing_AUC_down=fin.n_pass[1], used_up=len(fin.up), used_down=len(fin.dn)))
            # every sample scored only by models that never saw its cohort
            out = {}
            for i in mo: out[i] = np.mean([folds[i, j](mo[i]) for j in mn], axis=0)
            for j in mn: out[j] = np.mean([folds[i, j](mn[j]) for i in mo], axis=0)
            hist2 = {**{(k, h_): out[k][hist[k] == h_] for k in mo for h_ in ['Epithelioid', 'Biphasic', 'Sarcomatoid', 'Not specified']}, **{('MEN GSE183653', g): out['MEN GSE183653'][grade == g] for g in sorted(set(grade))}, ('MEN GSE252291', 'all (no grade in GEO)'): out['MEN GSE252291'], **{('GSE287322', g): out['GSE287322'][g287 == g] for g in ['MEN-NF2', 'MEN-H3K27me3loss', 'MEN-BAP1']}}
            oth = {**{('TCGA (final model)', c): fin(rr(T[labels == c])) for c in sorted(set(labels)) if c != 'MESO'}, ('CUP (final model)', 'CUP'): fin(Z['CUP']), **{('BM GSE245467 (final model)', c): fin(rr(X['BM GSE245467'][bmt == c])) for c in sorted(set(bmt))}, ('BRCA GSE345865 (final model)', 'breast'): fin(rr(X['BRCA GSE345865']))}
            pf = {t: np.array([f(P[t])[0] for f in folds.values()]) for t in P}; ps = {t: float(pf[t].mean()) for t in P}
            for (c, g), v in {**hist2, **oth}.items():
                if len(v): con.append(dict(signature=sig, genes_per_side=n, cohort=c, group=g, n=len(v), min=v.min(), q10=np.quantile(v, .1), median=np.median(v), q90=np.quantile(v, .9), max=v.max(), n_on_mesothelioma_side=int((v > 0).sum()), n_at_or_above_patient_salmon=int((v >= ps['salmon']).sum()), n_at_or_below_patient_salmon=int((v <= ps['salmon']).sum()), n_at_or_above_patient_vendor=int((v >= ps['vendor']).sum())))
            for t in P: con.append(dict(signature=sig, genes_per_side=n, cohort='patient', group=t, n=1, final_model=float(fin(P[t])[0]), min=pf[t].min(), median=ps[t], max=pf[t].max(), n_on_mesothelioma_side=int(ps[t] > 0)))
            if n == N_SIDE: hc['scores', sig] = (hist2, oth, ps, pf)
    CN, HO = pd.DataFrame(con), pd.DataFrame(ho); save(CN, 'meso_vs_meningioma_scores'); save(HO, 'meso_vs_meningioma_heldout'); save(pd.DataFrame(ginfo), 'meso_vs_meningioma_gene_counts')
    gl = []
    for sig in ['all mesotheliomas', 'non-epithelioid mesotheliomas only']:
        f = hc[sig, N_SIDE][0]
        for side, idx, v in [('higher in mesothelioma', f.up, f.lo), ('higher in meningioma', f.dn, f.hi)]:
            for i in idx: gl.append(dict(signature=sig, side=side, gene=g_[i], worst_pair_AUC=v[i] if side.endswith('mesothelioma') else 1 - v[i], median_rank_MESO=np.mean([np.median(x[:, i]) for x in mo.values()]), median_rank_meningioma=np.mean([np.median(x[:, i]) for x in mn.values()]), median_rank_BAP1_meningioma=np.median(Z['GSE287322'][g287 == 'MEN-BAP1'][:, i]), patient_rank_salmon=P['salmon'][0, i], patient_rank_vendor=P['vendor'][0, i]))
    GL = pd.DataFrame(gl); mp = (GL.median_rank_MESO + GL.median_rank_meningioma) / 2; GL['patient_salmon_nearer_to'] = np.where(GL.patient_rank_salmon > mp, np.where(GL.side.eq('higher in mesothelioma'), 'mesothelioma', 'meningioma'), np.where(GL.side.eq('higher in mesothelioma'), 'meningioma', 'mesothelioma')); save(GL, 'meso_vs_meningioma_genes')
    print(CN[CN.genes_per_side == N_SIDE].drop(columns=['n_at_or_above_patient_vendor']).to_string()); print(HO[HO.genes_per_side == N_SIDE].to_string()); print(GL.groupby(['signature', 'side', 'patient_salmon_nearer_to']).size(), pd.DataFrame(ginfo).to_string(), round(time.time() - t0), flush=True)
    # displacement by brain admixture and by a uniform background floor, final models
    f = {s: hc[s, N_SIDE][0] for s in ['all mesotheliomas', 'non-epithelioid mesotheliomas only']}; cb = N0.loc[ts.index[ts.detailed_category.isin(OD.REGIONS['cerebellum'])]].to_numpy()[:, ok].mean(0); rn = np.random.default_rng(SEED); dsp = []
    norm = lambda v: v / v.sum(1, keepdims=True) * 1e6
    for nm, v in {'TCGA MESO': T[M], 'MESOMICS': X['MESOMICS'], 'MEN GSE183653': X['MEN GSE183653'], 'MEN-BAP1': X['GSE287322'][g287 == 'MEN-BAP1']}.items():
        v = norm(v); fl = np.exp2(rn.normal(0, 1.5, v.shape))
        for pn, w in {'none': v, '10% cerebellum': OD.mix(v, norm(cb[None])[0], .1), '30% cerebellum': OD.mix(v, norm(cb[None])[0], .3), 'background floor, median 1 TPM': v + fl, 'background floor, median 3 TPM': v + 3 * fl}.items():
            for s, c in f.items(): z = c(rr(w)); dsp.append(dict(signature=s, group=nm, n=len(v), perturbation=pn, median_score=np.median(z), min=z.min(), max=z.max(), wrong_side=int(((z <= 0) if 'MEN' not in nm else (z >= 0)).sum())))
    save(pd.DataFrame(dsp), 'meso_vs_meningioma_displacement'); print(pd.DataFrame(dsp).to_string(), flush=True)

    # ================================================================ 3. carcinoma and CUP
    xt = rr(T); AU = np.array([aucs(xt[M], xt[labels == c]) for c in CARC]); up, dn_ = (AU >= CARC_AUC).sum(0) >= CARC_TYPES, (AU <= 1 - CARC_AUC).sum(0) >= CARC_TYPES; mean = AU.mean(0)
    cc_ = Contrast.__new__(Contrast); iu, idn = np.flatnonzero(up), np.flatnonzero(dn_); cc_.up = iu[np.argsort(-mean[iu], kind='stable')[:N_SIDE]]; cc_.dn = idn[np.argsort(mean[idn], kind='stable')[:N_SIDE]]; cc_.fit({'M': xt[M]}, {c: xt[labels == c] for c in CARC})
    S['carcinoma_contrast'] = dict(genes_passing=[int(up.sum()), int(dn_.sum())], used=[len(cc_.up), len(cc_.dn)], up=g_[cc_.up].tolist(), down=g_[cc_.dn].tolist()); sc3 = {}
    for c in sorted(set(labels)):
        if c != 'MESO': sc3['TCGA (training)' if c in CARC else 'TCGA (not used)', c] = cc_(xt[labels == c])
    for k in mo:
        for h_ in ['Epithelioid', 'Biphasic', 'Sarcomatoid', 'Not specified']:
            if (hist[k] == h_).any(): sc3[k + (' (training)' if k == 'TCGA MESO' else ' (held out)'), h_] = cc_(mo[k][hist[k] == h_])
    for k in ['MEN GSE183653', 'MEN GSE252291']: sc3[k + ' (held out)', 'all'] = cc_(Z[k])
    for g in ['MEN-NF2', 'MEN-H3K27me3loss', 'MEN-BAP1']: sc3['GSE287322 (held out)', g] = cc_(Z['GSE287322'][g287 == g])
    for c in sorted(set(bmt)): sc3['BM GSE245467 (held out)', c] = cc_(rr(X['BM GSE245467'][bmt == c]))
    sc3['BRCA GSE345865 (held out)', 'breast'] = cc_(rr(X['BRCA GSE345865'])); sc3['CUP (held out)', 'CUP'] = cc_(Z['CUP']); p3 = {t: float(cc_(P[t])[0]) for t in P}
    C3 = pd.DataFrame([dict(cohort=c, group=g, n=len(v), min=v.min(), q10=np.quantile(v, .1), median=np.median(v), q90=np.quantile(v, .9), max=v.max(), n_on_mesothelioma_side=int((v > 0).sum()), n_at_or_above_patient_salmon=int((v >= p3['salmon']).sum())) for (c, g), v in sc3.items()] + [dict(cohort='patient', group=t, n=1, median=v, n_on_mesothelioma_side=int(v > 0)) for t, v in p3.items()]); save(C3, 'meso_vs_carcinoma_scores')
    me = np.concatenate([cc_(mo['MESOMICS']), cc_(mo['GSE327166'])]); S['carcinoma_contrast']['heldout_AUC_external_MESO_vs_CUP'] = auc1(me, sc3['CUP (held out)', 'CUP']); S['carcinoma_contrast']['heldout_AUC_external_MESO_vs_breast_GSE345865'] = auc1(me, sc3['BRCA GSE345865 (held out)', 'breast']); print(C3.to_string(), {k: v for k, v in S['carcinoma_contrast'].items()}, flush=True)

    # patient against CUPs: exact neighbours, CUP placement, annotation
    al_ = cup.copy(); ci = pd.Index(al_.case)
    for k in SP:
        q = sp.project_ranks(OD.ranks(PT['salmon'][:, U]))[k]; d = np.sqrt(sp.dist(q, k)[0]); rk = rankdata(d, method='min'); w = np.flatnonzero(sp.labels == 'CUP'); nm = [i.split(':')[1] for i in sp.ids[w]]; al_[f'distance_to_patient_{k}'] = pd.Series(d[w], nm).reindex(ci).to_numpy(); al_[f'rank_among_reference_{k}'] = pd.Series(rk[w], nm).reindex(ci).to_numpy()
        for tag, key in [('loo', k), ('CUP_heldout', 'heldout ' + k)]: l, nn = cupn[key]; al_[f'neighbours_{tag}_{k}'] = pd.Series([OD.counts(x) for x in l], nn).reindex(ci).to_numpy()
    al_['score_meso_vs_carcinoma'] = sc3['CUP (held out)', 'CUP']; al_['score_meso_vs_meningioma'] = hc['scores', 'all mesotheliomas'][1]['CUP (final model)', 'CUP']

    # keratin-high / CLDN4-absent: TPM re-expressed per million off-panel measured genes so the panel boost cannot shift it
    gi = pd.Series(range(G), index=genes); onlyoff = UN.copy()
    def tp(v): return v / v[:, onlyoff].sum(1, keepdims=True) * 1e6
    GRP = {('TCGA carcinoma', c): T[labels == c] for c in CARC}; GRP.update({('TCGA other', c): T[labels == c] for c in sorted(set(labels)) if c not in CARC + ['MESO']})
    for k, v in {'TCGA MESO': T[M], 'MESOMICS': X['MESOMICS'], 'GSE327166': X['GSE327166']}.items():
        for h_ in ['Epithelioid', 'Biphasic', 'Sarcomatoid', 'Not specified']:
            if (hist[k] == h_).any(): GRP['mesothelioma', f'{k} {h_}'] = v[hist[k] == h_]
    for g in sorted(set(grade)): GRP['meningioma', f'GSE183653 {g}'] = X['MEN GSE183653'][grade == g]
    GRP['meningioma', 'GSE252291'] = X['MEN GSE252291']
    for g in ['MEN-NF2', 'MEN-H3K27me3loss', 'MEN-BAP1']: GRP['meningioma', f'GSE287322 {g}'] = X['GSE287322'][g287 == g]
    GRP['CUP', 'CUP all'] = X['CUP']; GRP['CUP', 'CUP FFPE'] = X['CUP'][(cup.preservation == 'FFPE').to_numpy()]; GRP['CUP', 'CUP Frozen'] = X['CUP'][(cup.preservation == 'Frozen').to_numpy()]
    for c in sorted(set(bmt)): GRP['known metastasis', f'GSE245467 brain, {c}'] = X['BM GSE245467'][bmt == c]
    GRP['known carcinoma', 'GSE345865 breast FFPE capture'] = X['BRCA GSE345865']
    kers = lambda v: np.log2(tp(v)[:, gi[KERATINS].to_numpy()] + 1).mean(1); cld = lambda v: tp(v)[:, gi['CLDN4']]; kc = np.concatenate([kers(T[labels == c]) for c in CARC]); cut = {q: float(np.quantile(kc, q)) for q in KER_Q}; S['keratin_cutoffs_mean_log2'] = cut
    pat = {}
    for t, v in PT.items(): x = tp(v)[0]; pat[t] = dict(keratin_score=float(kers(v)[0]), CLDN4=float(x[gi['CLDN4']]), **{g: float(x[gi[g]]) for g in KERATINS + ['EPCAM', 'KRT5']})
    S['patient_keratin_CLDN4'] = pat; kr = []
    for (c, g), v in GRP.items():
        ks, cd4 = kers(v), cld(v); r = dict(group_class=c, group=g, n=len(v), median_keratin_score=np.median(ks), median_CLDN4_TPM=np.median(cd4), n_keratin_high=int((ks >= cut[.25]).sum()), n_CLDN4_below_1=int((cd4 < 1).sum()))
        for q in KER_Q:
            for z in CLDN4_NEAR0: r[f'n_keratin_ge_q{int(q * 100)}_and_CLDN4_lt_{z}'] = int(((ks >= cut[q]) & (cd4 < z)).sum())
        kr.append(r)
    KR = pd.DataFrame(kr); save(KR, 'keratin_high_CLDN4_absent'); ks, cd4 = kers(X['CUP']), cld(X['CUP']); al_['keratin_score'] = ks; al_['CLDN4_TPM'] = cd4; al_['pattern_primary'] = (ks >= cut[.25]) & (cd4 < 1)
    for g in ['EPCAM', 'MSLN', 'CALB2', 'UPK3B', 'LRRN4', 'KRT5']: al_[g + '_TPM'] = tp(X['CUP'])[:, gi[g]]
    AL = al_.sort_values('distance_to_patient_all'); save(AL, 'cup_cases'); print(KR.to_string()); print(cut, json.dumps(pat, indent=1)); print(AL.to_string(), flush=True)

    # marker context: descriptive only
    mk = []; cg = {'TCGA MESO': T[M], 'MESOMICS': X['MESOMICS'], 'GSE327166': X['GSE327166'], 'non-epithelioid MESO (3 cohorts)': np.concatenate([X[k][noneR[k]] if k != 'TCGA MESO' else T[M][noneR[k]] for k in mo]), 'MEN GSE183653': X['MEN GSE183653'], 'MEN GSE252291': X['MEN GSE252291'], 'MEN GSE287322 non-BAP1': X['GSE287322'][g287 != 'MEN-BAP1'], 'MEN-BAP1': X['GSE287322'][g287 == 'MEN-BAP1'], 'CUP': X['CUP'], 'TCGA carcinomas': T[np.isin(labels, CARC)]}
    for cat, gg in MARKERS.items():
        for g in gg:
            if g not in gi.index: mk.append(dict(category=cat, gene=g, note='not in shared genes')); continue
            r = dict(category=cat, gene=g, on_caris_panel=bool(onp[gi[g]]), assay_robust=bool(lev5[gi[g]]), measured_in_all=bool(meas[gi[g]]), **{f'patient_{t}_TPM': float(tp(v)[0, gi[g]]) for t, v in PT.items()})
            for n, v in cg.items(): x = tp(v)[:, gi[g]]; pz = tp(PT['salmon'])[0, gi[g]]; r[f'{n} median'] = np.median(x); r[f'{n} n_at_or_above_patient'] = f'{int((x >= pz).sum())}/{len(x)}'
            mk.append(r)
    MK = pd.DataFrame(mk); save(MK, 'marker_context'); print(MK[[c for c in MK if 'n_at' not in c]].to_string()); print(MK[['gene'] + [c for c in MK if 'n_at' in c]].to_string(), flush=True)

    # added after the first run: FOXC2 stood out against the mesothelioma reading, so its neighbours in the meningeal programme are shown against capture and brain too
    cbx = N0.loc[ts.index[ts.detailed_category.isin(OD.REGIONS['cerebellum'])]].to_numpy()[:, ok]; fx = []; eg = {k: v for k, v in cg.items() if not k.startswith('non-epi')}; eg.update({'breast, FFPE capture GSE345865': X['BRCA GSE345865'], 'brain metastases, FFPE GSE245467': X['BM GSE245467'], 'normal cerebellum GTEx': cbx})
    for g in ['FOXC1', 'FOXC2', 'FOXD1', 'FOXD2', 'ZIC1', 'ZIC5', 'SSTR2', 'SLC47A1']:
        for n, v in eg.items(): x = tp(v)[:, gi[g]]; a, b = (float(tp(PT[t])[0, gi[g]]) for t in ('salmon', 'vendor')); fx.append(dict(gene=g, patient_salmon=a, patient_vendor=b, group=n, n=len(x), median=np.median(x), q95=np.quantile(x, .95), max=x.max(), n_at_or_above_patient_salmon=int((x >= a).sum()), n_at_or_above_patient_vendor=int((x >= b).sum())))
    save(pd.DataFrame(fx), 'meningeal_gene_check')

    figure_nsclc(LC, S); S.update(patient_contrast=dict(meso_vs_meningioma={s: hc['scores', s][2] for s in f}, fold_range={s: {t: [float(v.min()), float(v.max())] for t, v in hc['scores', s][3].items()} for s in f}, meso_vs_carcinoma=p3))
    figures(PN, RC, hc, sc3, p3, KR, cut, pat, GRP, kers, cld)
    (O / 'summary.json').write_text(json.dumps(S, indent=2, default=float)); rel = lambda p: str(Path(p).resolve().relative_to(ROOT)); outs = sorted(p for p in O.iterdir() if p.name != 'manifest.json' and p.is_file())
    (O / 'manifest.json').write_text(json.dumps(dict(script=rel(__file__), command='.venv/bin/python analysis/cup_meningioma_controls.py', seed=SEED, neighbours=K, constants=dict(AUC_MIN=AUC_MIN, N_SIDE=N_SIDE, CARC_AUC=CARC_AUC, CARC_TYPES=CARC_TYPES, CLDN4_NEAR0=CLDN4_NEAR0, KER_Q=KER_Q, KERATINS=KERATINS, LOWQ=LOWQ, EMTQ=EMTQ, NNULL=NNULL, EMT_UP=EMT_UP, EMT_DN=EMT_DN), versions=dict(python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__, sklearn=sklearn.__version__),
        network='Stage 1 only; public files listed with URL, size, SHA-256 and date in references/cup-meningioma/manifest.json; no patient data sent', inputs={rel(p): OD.sha(p) for p in OD.INPUTS}, outputs={rel(p): OD.sha(p) for p in outs}), indent=2)); print('done', round(time.time() - t0), 's')


def figures(PN, RC, hc, sc3, p3, KR, cut, pat, GRP, kers, cld):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    INK, MUT, GR, BL, OR, GN, RD, PU = '#1f1f1f', '#666666', '#e8e8e8', '#2a78b5', '#d9822b', '#3a8f5c', '#b5322a', '#7a5aa6'
    plt.rcParams.update({'font.size': 9.5, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': INK, 'axes.titlesize': 10.5, 'axes.titlelocation': 'left', 'axes.titlecolor': INK, 'legend.frameon': False, 'text.color': INK})
    def end(f, n, cap): f.text(.01, .008, cap, fontsize=8, color=MUT, va='bottom'); f.savefig(O / n, dpi=170); plt.close(f)
    # 1 neighbours and recovery
    f, ax = plt.subplots(1, 2, figsize=(15, 6), gridspec_kw={'width_ratios': [1, 1.15]}); a = ax[0]; y = 0; tk = []
    for r in ['TCGA only', 'TCGA + meningioma + CUP', 'TCGA + meningioma + CUP + external MESO']:
        for k, kn in zip(SP, ['all genes', '2,000 genes', '50 PCs']):
            q = PN[(PN.reference == r) & (PN.table == 'salmon') & (PN.space == k)].iloc[0]; x = 0
            for v, c in [(q.n_MESO, RD), (q.n_meningioma, BL), (q.n_CUP, OR), (15 - q.n_MESO - q.n_meningioma - q.n_CUP, '#b9b9b9')]:
                if v: a.barh(y, v, left=x, color=c, height=.72); a.text(x + v / 2, y, int(v), ha='center', va='center', color='white', fontweight='bold'); x += v
            tk.append((y, kn)); y -= 1
        a.text(0, y + 3.52, r, fontsize=9, fontweight='bold', va='bottom'); y -= .9
    a.set_yticks([t for t, _ in tk], [t for _, t in tk]); a.set_xlim(0, 15); a.set_xlabel('patient: 15 nearest reference tumours (Salmon table)'); a.set_title('A. Patient neighbours when new classes are available', pad=14)
    for c, n in [(RD, 'mesothelioma'), (BL, 'meningioma'), (OR, 'CUP'), ('#b9b9b9', 'other TCGA type')]: a.barh(0, 0, color=c, label=n)
    a.legend(ncol=4, fontsize=8.5, loc='upper center', bbox_to_anchor=(.5, -.09)); a = ax[1]; L1 = 'leave-one-out, full reference'
    items = [('TCGA mesothelioma, leave-one-out', L1, 'MESO'), ('Meningioma GSE183653, leave-one-out', L1, MEN[0]), ('Meningioma GSE252291, leave-one-out', L1, MEN[1]), ('BAP1 meningioma, leave-one-out', L1, 'MEN-BAP1'), ('CUP, leave-one-out', L1, 'CUP'), (None,) * 3,
             ('GSE252291, only GSE183653 as meningioma', 'train MEN GSE183653; test MEN GSE252291', MEN[1]), ('GSE183653, only GSE252291 as meningioma', 'train MEN GSE252291; test MEN GSE183653', MEN[0]), ('BAP1 meningioma, own cohort removed', 'train MEN GSE183653 + MEN GSE252291; test GSE287322', 'MEN-BAP1'), ('BAP1 meningioma, no meningioma available', 'train no meningioma; test GSE287322', 'MEN-BAP1')]
    for i, (nm, t, c) in enumerate(items):
        if nm is None: continue
        q = RC[(RC.test == t) & (RC.true_class == c) & (RC.space == 'all')].iloc[0]; x = 0; own = q.top_label_disease; ms = 0 if c == 'MESO' else q.top_label_MESO
        for v, col in [(own, GN), (ms, RD), (q.n - own - ms, '#b9b9b9')]:
            if v: a.barh(-i, v / q.n * 100, left=x, color=col, height=.72); a.text(x + v / q.n * 50, -i, int(v), ha='center', va='center', color='white', fontsize=8.5, fontweight='bold') if v / q.n > .035 else None; x += v / q.n * 100
    a.set_yticks([-i for i, z in enumerate(items) if z[0]], [f"{z[0]} (n={RC[(RC.test == z[1]) & (RC.true_class == z[2])].n.iloc[0]})" for z in items if z[0]], fontsize=8.5); a.set_xlabel('% of samples, by most common label among 15 neighbours (counts in bars)'); a.set_title('B. How often does the method recover a known answer?', pad=14)
    for c, n in [(GN, 'own disease'), (RD, 'mesothelioma (false)'), ('#b9b9b9', 'other')]: a.barh(0, 0, color=c, label=n)
    a.legend(ncol=3, fontsize=8.5, loc='upper center', bbox_to_anchor=(.4, -.09)); f.tight_layout(rect=(0, .04, 1, 1)); end(f, 'neighbours_and_recovery.png', 'Assay-robust genes outside the vendor panel. Patient held out of every fit. Resemblance, not diagnosis.')
    # 2 contrast strips
    f, ax = plt.subplots(1, 2, figsize=(16, 7.4), sharey=True); rj = np.random.default_rng(1)
    for a, sig, tt in [(ax[0], 'all mesotheliomas', 'A. Genes chosen with all mesotheliomas'), (ax[1], 'non-epithelioid mesotheliomas only', 'B. Genes chosen with biphasic and sarcomatoid only')]:
        h2, ot, ps, pf = hc['scores', sig]; pool = lambda s: np.concatenate([v for (c, g), v in h2.items() if g == s and c in ('TCGA MESO', 'MESOMICS', 'GSE327166')])
        g = [('Mesothelioma, epithelioid', pool('Epithelioid'), RD), ('Mesothelioma, biphasic', pool('Biphasic'), RD), ('Mesothelioma, sarcomatoid', pool('Sarcomatoid'), RD), ('Meningioma, BAP1-altered', h2['GSE287322', 'MEN-BAP1'], BL), ('Meningioma, H3K27me3 loss', h2['GSE287322', 'MEN-H3K27me3loss'], BL), ('Meningioma, NF2', h2['GSE287322', 'MEN-NF2'], BL), ('Meningioma GSE183653, grade 3', h2['MEN GSE183653', 'grade 3'], BL), ('Meningioma GSE183653, grade 1-2', np.concatenate([h2['MEN GSE183653', 'grade 1'], h2['MEN GSE183653', 'grade 2']]), BL), ('Meningioma GSE252291', h2['MEN GSE252291', 'all (no grade in GEO)'], BL), ('CUP', ot['CUP (final model)', 'CUP'], OR), ('TCGA carcinomas', np.concatenate([ot['TCGA (final model)', c] for c in CARC]), '#8a8a8a'), ('TCGA sarcomas', ot['TCGA (final model)', 'SARC'], '#8a8a8a')]
        for i, (n, v, c) in enumerate(g): a.scatter(v, -i + rj.uniform(-.25, .25, len(v)), s=9 if len(v) > 60 else 20, color=c, alpha=.35 if len(v) > 60 else .7, linewidth=0); a.plot([np.median(v)] * 2, [-i - .36, -i + .36], color=INK, lw=2)
        a.axvline(0, color=MUT, lw=1, ls=':'); a.plot([ps['salmon']] * 2, [.55, -len(g) + .4], color=INK, lw=2, ls='--'); a.text(ps['salmon'], .62, f"patient {ps['salmon']:+.2f}", ha='center', fontweight='bold', va='bottom'); a.set_title(tt, pad=22); a.set_xlabel('score (-1 and +1 = meningioma and mesothelioma medians of the training cohorts)'); a.set_yticks([-i for i in range(len(g))], [f'{n} (n={len(v)})' for n, v, _ in g], fontsize=8.8); a.grid(axis='x', color=GR); a.set_axisbelow(True)
    f.tight_layout(rect=(0, .04, 1, 1)); end(f, 'meso_vs_meningioma.png', 'Mesothelioma and meningioma samples are scored only by models that never saw their cohort. CUP, carcinoma and sarcoma were never used in training. Black ticks: medians. Separate clumps within a row are cohorts: laboratory shifts the scale.')
    # 3 both contrasts
    f, a = plt.subplots(figsize=(11.5, 7.6)); h2, ot, ps, _ = hc['scores', 'all mesotheliomas']; key = {'TCGA MESO': 'TCGA MESO (training)', 'MESOMICS': 'MESOMICS (held out)', 'GSE327166': 'GSE327166 (held out)'}
    xx, yy = np.concatenate([ot['TCGA (final model)', c] for c in CARC]), np.concatenate([sc3['TCGA (training)', c] for c in CARC]); a.scatter(xx, yy, s=7, color='#b9b9b9', alpha=.5, linewidth=0, label=f'TCGA carcinomas (n={len(xx):,})')
    for s, c, m in [('Epithelioid', '#e59a94', 'o'), ('Biphasic', RD, 'o'), ('Sarcomatoid', '#5e0f0a', '^')]:
        x_, y_ = [np.concatenate([d[(key[k] if t else k), s] for k in key]) for t, d in [(0, h2), (1, sc3)]]; a.scatter(x_, y_, s=20, color=c, marker=m, alpha=.8, linewidth=0, label=f'mesothelioma, {s.lower()} (n={len(x_)})')
    x_, y_ = np.concatenate([np.concatenate([h2['MEN GSE252291', 'all (no grade in GEO)']]), h2['GSE287322', 'MEN-NF2'], h2['GSE287322', 'MEN-H3K27me3loss']]), np.concatenate([sc3['MEN GSE252291 (held out)', 'all'], sc3['GSE287322 (held out)', 'MEN-NF2'], sc3['GSE287322 (held out)', 'MEN-H3K27me3loss']]); a.scatter(x_, y_, s=12, color='#9cc3e2', alpha=.7, linewidth=0, label=f'meningioma, GSE252291 and GSE287322 non-BAP1 (n={len(x_)})')
    a.scatter(h2['GSE287322', 'MEN-BAP1'], sc3['GSE287322 (held out)', 'MEN-BAP1'], s=42, color='#0f4c81', marker='D', label='meningioma, BAP1-altered (n=13)'); a.scatter(ot['CUP (final model)', 'CUP'], sc3['CUP (held out)', 'CUP'], s=42, color=OR, marker='s', edgecolor='white', linewidth=.6, label=f"CUP (n={len(sc3['CUP (held out)', 'CUP'])})")
    a.scatter(ps['salmon'], p3['salmon'], s=420, marker='*', color=INK, edgecolor='white', zorder=5); a.annotate('patient', (ps['salmon'], p3['salmon']), xytext=(12, 8), textcoords='offset points', fontweight='bold'); a.axhline(0, color=MUT, lw=.8, ls=':'); a.axvline(0, color=MUT, lw=.8, ls=':')
    a.set_xlabel('mesothelioma vs meningioma score (right = away from meningioma)'); a.set_ylabel('mesothelioma vs carcinoma score (up = away from carcinoma)'); a.set_title('Two contrasts at once: upper right is mesothelioma-like on both'); a.legend(fontsize=8.3, loc='upper left', bbox_to_anchor=(1.0, 1)); f.tight_layout(rect=(0, .04, 1, 1)); end(f, 'two_contrasts.png', 'Carcinoma contrast trained on TCGA only; every other cohort is held out of it.')
    # 4 keratin / CLDN4
    f, ax = plt.subplots(1, 2, figsize=(15.5, 7.2), gridspec_kw={'width_ratios': [1.15, 1]}); a = ax[0]
    pl = [('TCGA carcinomas', [v for (c, _), v in GRP.items() if c == 'TCGA carcinoma'], '#c4c4c4', 6, 'o'), ('meningiomas (all cohorts)', [v for (c, g), v in GRP.items() if c == 'meningioma' and 'BAP1' not in g], '#9cc3e2', 8, 'o'), ('mesotheliomas (3 cohorts)', [v for (c, _), v in GRP.items() if c == 'mesothelioma'], RD, 14, 'o'), ('BAP1-altered meningioma', [GRP['meningioma', 'GSE287322 MEN-BAP1']], '#0f4c81', 36, 'D'), ('CUP', [GRP['CUP', 'CUP all']], OR, 36, 's')]
    for n, vs, c, s, m in pl: x_, y_ = np.concatenate([kers(v) for v in vs]), np.concatenate([np.log2(cld(v) + 1) for v in vs]); a.scatter(x_, y_, s=s, color=c, marker=m, alpha=.7, linewidth=0, label=f'{n} (n={len(x_):,})')
    a.scatter(pat['salmon']['keratin_score'], np.log2(pat['salmon']['CLDN4'] + 1), s=420, marker='*', color=INK, edgecolor='white', zorder=5); a.annotate('patient', (pat['salmon']['keratin_score'], np.log2(pat['salmon']['CLDN4'] + 1)), xytext=(-4, -26), textcoords='offset points', fontweight='bold'); a.axhline(1, color=MUT, lw=.8, ls=':'); a.axvline(cut[.25], color=MUT, lw=.8, ls=':')
    a.set_xlabel('keratin score: mean log2(TPM+1) of KRT7, KRT8, KRT18, KRT19'); a.set_ylabel('CLDN4, log2(TPM+1)'); a.legend(fontsize=8.3, loc='upper left'); a.set_title('A. Lower right box: keratin-high with CLDN4 below 1 TPM'); a = ax[1]
    def pick(c, s=''): q = KR[(KR.group_class == c) & KR.group.str.contains(s)]; return int(q['n_keratin_ge_q25_and_CLDN4_lt_1'].sum()), int(q.n.sum())
    items = [('Mesothelioma, epithelioid', pick('mesothelioma', 'Epithelioid')), ('Mesothelioma, biphasic', pick('mesothelioma', 'Biphasic')), ('Mesothelioma, sarcomatoid', pick('mesothelioma', 'Sarcomatoid')), ('CUP', pick('CUP', 'CUP all')), ('Meningioma, BAP1-altered', pick('meningioma', 'MEN-BAP1')), ('Meningioma, all other', tuple(np.subtract(pick('meningioma'), pick('meningioma', 'MEN-BAP1')))), ('TCGA carcinomas, all 22 types', pick('TCGA carcinoma'))] + [(f'   {c}', pick('TCGA carcinoma', f'^{c}$')) for c in KR[KR.group_class == 'TCGA carcinoma'].assign(z=lambda d: d['n_keratin_ge_q25_and_CLDN4_lt_1'] / d.n).sort_values('z', ascending=False).query('z > 0').group]
    for i, (n, (v, m)) in enumerate(items): a.barh(-i, v / m * 100, color=RD if 'Meso' in n else BL if 'Menin' in n else OR if n == 'CUP' else '#9a9a9a', height=.7); a.text(v / m * 100 + 1, -i, f'{v}/{m:,}', va='center', fontsize=9)
    a.set_yticks([-i for i in range(len(items))], [n for n, _ in items]); a.set_xlim(0, 100); a.set_xlabel('% of tumours with the pattern'); a.set_title('B. How common is it?'); f.tight_layout(rect=(0, .04, 1, 1)); end(f, 'keratin_cldn4.png', 'TPM per million off-panel genes. Keratin-high: at or above the lower quartile of 22 TCGA carcinoma types. CLDN4 and the keratins are off-panel; EPCAM is on the vendor panel and is not used here.')


def figure_nsclc(LC, S):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    INK, MUT, GR, BL, OR, GN, RD, PU = '#1f1f1f', '#666666', '#e8e8e8', '#2a78b5', '#d9822b', '#3a8f5c', '#b5322a', '#7a5aa6'
    plt.rcParams.update({'font.size': 9.5, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': INK, 'axes.titlesize': 10.5, 'axes.titlelocation': 'left', 'axes.titlecolor': INK, 'legend.frameon': False, 'text.color': INK})
    SM, GRP, GX = LC['SM'], LC['GR'], LC['GX']; n = 'MESO vs NSCLC'; v = lambda c, g, col=n: SM[col][GRP[c, g]].to_numpy(); mh = lambda h, col=n: SM[col][SM.cohort.isin(['MESOMICS', 'GSE327166']) & (SM.group == f'mesothelioma, {h}')].to_numpy(); PS = SM[SM.cohort == 'patient'].set_index('sample')
    hdv = SM[n][np.r_[LC['HD'], np.zeros(len(SM) - len(LC['HD']), bool)]].to_numpy(); gx = lambda c: GX[n][GX.component == c].to_numpy(); car = lambda c: SM[n][SM.cohort == c].to_numpy(); SAR = 'annotated sarcomatoid lung (GSE110205 without blastoma/normal, GSE253564, GSE248378)'
    g = [('Mesothelioma, epithelioid (2 outside cohorts)', mh('epithelioid'), RD), ('Mesothelioma, biphasic', mh('biphasic'), RD), ('Mesothelioma, sarcomatoid', mh('sarcomatoid'), RD), None, ('LUAD, ordinary (TCGA)', v('TCGA lung', 'LUAD, ordinary (no hard flag)'), BL), ('LUSC, ordinary (TCGA)', v('TCGA lung', 'LUSC, ordinary (no hard flag)'), BL), ('Lung brain metastases (3 cohorts)', v('pooled', 'lung brain metastases (GSE271259, GSE245467, MET500)'), BL), ('Lung, FFPE/capture (3 cohorts)', v('pooled', 'FFPE/capture lung adeno + squamous (GSE253564, GSE248378, GDC ER)'), BL), None,
         ('Marker-null or mesenchymal-like (TCGA)', hdv, OR), ('Annotated sarcomatoid lung, bulk, 14 patients', v('pooled', SAR), OR), ('GeoMx: sarcomatoid part, per patient', gx('Sarcomatoid'), OR), ('GeoMx: adenocarcinoma part, per patient', gx('Adenocarcinomas'), BL), None, ('CUP with a lung-type call', v('CUP', 'CUP, lung-type call'), '#8a8a8a'), ('Same vendor: lung case', car('Caris lung'), INK), ('Same vendor: rectal and pancreatic', np.r_[car('Caris rectal'), car('Caris pancreatic')], INK)]
    f, ax = plt.subplots(1, 2, figsize=(16.5, 7.6), gridspec_kw={'width_ratios': [1.25, 1]}); a = ax[0]; rj = np.random.default_rng(1); tk = []
    for i, z in enumerate(g):
        if z is None: continue
        w, x, c = z; a.scatter(x, -i + rj.uniform(-.25, .25, len(x)) * (len(x) > 3), s=9 if len(x) > 60 else 24, color=c, alpha=.35 if len(x) > 60 else .75, linewidth=0); tk.append((-i, f'{w} (n={len(x)})'))
        if len(x) > 3: a.plot([np.median(x)] * 2, [-i - .36, -i + .36], color=INK, lw=2)
    p = PS.loc['salmon', n]; a.plot([p] * 2, [.55, -len(g) + .4], color=INK, lw=2, ls='--'); a.text(p, .62, f'patient {p:+.2f}', ha='center', va='bottom', fontweight='bold'); a.set_yticks([t for t, _ in tk], [t for _, t in tk], fontsize=8.8); a.set_xlabel('mesothelioma vs NSCLC score (-1 and +1 = TCGA lung and mesothelioma medians)'); a.set_title('A. Ordinary lung cancer is far away; sarcomatoid lung comes closest', pad=22); a.grid(axis='x', color=GR); a.set_axisbelow(True); a = ax[1]; U_, D_ = HALF
    for w, m, c, s, al, mk in [('ordinary lung (TCGA)', GRP['TCGA lung', 'LUAD, ordinary (no hard flag)'] | GRP['TCGA lung', 'LUSC, ordinary (no hard flag)'], '#9cc3e2', 7, .5, 'o'), ('marker-null or mesenchymal-like lung (TCGA)', np.r_[LC['HD'], np.zeros(len(SM) - len(LC['HD']), bool)], '#e8b17a', 14, .8, 'o'), ('lung brain metastases', GRP['pooled', 'lung brain metastases (GSE271259, GSE245467, MET500)'], BL, 20, .8, 'o'), ('external mesothelioma, epithelioid or biphasic', GRP['pooled', 'external mesothelioma, all'] & ~GRP['pooled', 'external mesothelioma, sarcomatoid'], '#e59a94', 14, .8, 'o'), ('external mesothelioma, sarcomatoid', GRP['pooled', 'external mesothelioma, sarcomatoid'], '#5e0f0a', 32, .85, '^'), ('annotated sarcomatoid lung, bulk', GRP['pooled', SAR], OR, 48, 1, 's')]:
        q = SM[m]; a.scatter(q[D_], q[U_], s=s, color=c, alpha=al, marker=mk, linewidth=.5 if s > 40 else 0, edgecolor='white', label=f'{w} (n={len(q)})')
    q = GX[GX.component == 'Sarcomatoid']; a.scatter(q[D_], q[U_], s=48, facecolor='none', edgecolor=OR, linewidth=1.6, marker='D', label=f'GeoMx sarcomatoid part (n={len(q)} patients)'); q = PS.loc['salmon']; a.scatter(q[D_], q[U_], s=420, marker='*', color=INK, edgecolor='white', zorder=5); a.annotate('patient', (q[D_], q[U_]), xytext=(13, -4), textcoords='offset points', fontweight='bold'); a.set_xlim(-1.75, 1.6)
    a.axhline(0, color=MUT, lw=.8, ls=':'); a.axvline(0, color=MUT, lw=.8, ls=':'); a.set_xlabel('lung genes absent (right = as low as in mesothelioma)'); a.set_ylabel('mesothelioma genes present (up = as high as in mesothelioma)'); a.set_title('B. The same score split into its two halves', pad=22); a.legend(fontsize=8.2, loc='upper center', bbox_to_anchor=(.5, -.09), ncol=2)
    f.tight_layout(rect=(0, .05, 1, 1)); f.text(.01, .008, f"Genes and scale from TCGA only; TCGA training tumours scored by 5-fold cross-fitting; patient never used. GeoMx covers {int(GX.genes.iloc[0]):,} of 10,701 genes and is a different platform; on those genes the patient scores {GX['patient_salmon_' + n].iloc[0]:+.2f}.\nResemblance, not diagnosis.", fontsize=8, color=MUT, va='bottom'); f.savefig(O / 'nsclc_candidate.png', dpi=170); plt.close(f)


if __name__ == '__main__': main()
