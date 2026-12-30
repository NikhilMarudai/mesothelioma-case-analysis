"""How much of the patient's distance from TCGA is capture chemistry? Four questions, one script.

A  outlier statistic and neighbours under cumulative, externally defined gene filters (vendor and Salmon tables)
B  is cancer-list elevation one multiplicative factor, and can that alone produce the distance? (a model, tested on TCGA)
C  calibration on open capture / FFPE / brain-metastasis cohorts of known identity
D  mesothelioma subtype placement with the Salmon table and the assay-robust genes

Stage 1 (network, cached) fetches public files only into references/capture-calibration/; no patient file is opened in it.
Stage 2 is offline. Gene lists, thresholds, PCA and matching use references and external lists only. The one number
measured on a sample itself is its cancer-list enrichment factor (B), by a rule fixed on references and applied
identically to every TCGA tumour. Resemblance, not diagnosis.
    .venv/bin/python analysis/capture_robust_map.py
Needs pdftotext (poppler) the first time, to read two public gene-list PDFs.
"""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import gc, hashlib, json, re, subprocess, time
sys.path.insert(0, str(Path(__file__).resolve().parent))
import outlier_decomposition as OD
import numpy as np, pandas as pd, scipy, sklearn
from scipy.stats import rankdata, ttest_ind, mannwhitneyu

ROOT, R = OD.ROOT, OD.R
CC = R / 'capture-calibration'; O = ROOT / 'results/capture-robust-map'; SEED, K = OD.SEED, OD.K
SP = ['all', 'var2000', 'pca50']
XT, XU = 'https://xena.treehouse.gi.ucsc.edu/download/', 'https://ucscpublic.xenahubs.net/download/MET500/geneExpression/'
GEO = 'https://ftp.ncbi.nlm.nih.gov/geo/series/'
HC = 'HybridCaptureCompendium_21.02_hugo_log2tpm_58581genes_2021-02-18.tsv'
SOURCES = {  # local name: url
    'MET500_log2fpkm.txt.gz': XU + 'M.mx.log2.txt.gz', 'MET500_meta.txt': XU + 'M.meta.plus.txt', 'MET500_dataset.json': XU + 'M.mx.log2.txt.json',
    HC: XT + HC, 'clinical_HybridCaptureCompendium_21.02_2021-02-18.tsv': XT + 'clinical_HybridCaptureCompendium_21.02_2021-02-18.tsv',
    'Vareslija2019_brainMetPairs.salmon.cts.txt': 'https://raw.githubusercontent.com/npriedig/jnci_2018/master/brainMetPairs.salmon.cts.txt',
    'GSE271259_processed_data.xlsx': GEO + 'GSE271nnn/GSE271259/suppl/GSE271259_processed_data.xlsx',
    'GSE345865_BCBM_RNAseq_TPM.txt.gz': GEO + 'GSE345nnn/GSE345865/suppl/GSE345865_BCBM_RNAseq_TPM.txt.gz',
    'GSE345865_BCBM_RNAseq_ReadCounts.txt.gz': GEO + 'GSE345nnn/GSE345865/suppl/GSE345865_BCBM_RNAseq_ReadCounts.txt.gz',
    'GSE245467_Brainmets_raw_counts.xlsx': GEO + 'GSE245nnn/GSE245467/suppl/GSE245467_Brainmets_raw_counts.xlsx',
    'TruSight_RNA_PanCancer_genes.pdf': 'https://inte.sickkids.ca/siteassets/care--services/for-health-care-providers/lab-information-sheets/gene-list-trusight-pan-cancer.pdf',
    'Caris_test_menu_2021.pdf': 'https://foundation.uc.edu/file/documents/bio-symposium/Caris.Test.Menu.2021.pdf',
    'Caris_MI_Cancer_Seek_validation_PMC12581394.xml': 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12581394'}
# expected TCGA project(s) for each known type; types without a TCGA class are not scored for label accuracy
CANDIDATES = [  # checked on 2026-12-28 by opening the record; (id, what it is, decision)
    ('MET500 (UCSC Xena, public hub)', 'metastases, exome-capture and polyA RNA of the same tumours; capture values were harmonised to polyA by the authors', 'used'),
    ('Treehouse Hybrid Capture Compendium 21.02', '45 grade 3-4 astrocytomas, hybrid capture, same Treehouse pipeline as the TCGA references', 'used'),
    ('github npriedig/jnci_2018 (Vareslija 2019)', '22 primary breast / brain-metastasis pairs, RNA exome capture, Salmon counts', 'used'),
    ('GSE345865', '42 FFPE breast cancers, Agilent SureSelect RNA capture, author TPM', 'used'),
    ('GSE271259', 'FFPE lung adenocarcinoma, Illumina RNA Exome; Table2 = 34 brain metastases', 'used (Table2 only; Table3 drops about 5,300 genes)'),
    ('GSE245467', '54 FFPE brain metastases (breast, lung, melanoma, kidney), ribosomal depletion', 'used'),
    ('GSE184869 / GSE173661', '45 breast primary / brain-metastasis pairs, RNA Access', 'not used: only batch-corrected, expression-filtered values are posted, and its 21 PITT-RCSI pairs carry the same patient IDs as the Vareslija set'),
    ('GSE193103 (AURORA)', 'metastatic breast, ribosomal depletion, mostly frozen', 'not used: not capture; brain metastases already covered'),
    ('GSE256463', '46 brain metastases, polyA', 'not used: polyA, and the GEO sample records do not state the primary site'),
    ('GSE164150', '47 frozen brain metastases, standard Illumina libraries', 'not used: not capture, and the GEO sample records do not state the primary site'),
    ('GSE322943', '100 breast brain metastases, TruSeq stranded', 'not used: not capture; type already covered'),
    ('GSE173506', '21 libraries, 3-prime QuantSeq', 'not used: 3-prime counting, not capture'),
    ('EGAS00001005255', '32 FFPE samples from 11 patients on three exome-capture kits with matched frozen RNA (from a search result, record not opened)', 'not used: controlled access'),
    ('Open tumour cohort on a cancer-gene-boosted RNA capture', 'the closest possible match to this assay', 'none found')]
EXPECT = {'BRCA': ['BRCA'], 'PRAD': ['PRAD'], 'SARC': ['SARC'], 'CHOL': ['CHOL'], 'HNSC': ['HNSC'], 'LUNG': ['LUAD', 'LUSC'], 'LUAD': ['LUAD'], 'BLCA': ['BLCA'],
          'SKCM': ['SKCM'], 'PAAD': ['PAAD'], 'OV': ['OV'], 'ESCA': ['ESCA', 'STAD'], 'STAD': ['STAD', 'ESCA'], 'COLO': ['COAD', 'READ'], 'ACC': ['ACC'], 'KDNY': ['KIRC', 'KIRP', 'KICH'],
          'HCC': ['LIHC'], 'GBM': ['GBM', 'LGG'], 'THYM': ['THYM'], 'THCA': ['THCA'], 'TGCT': ['TGCT'], 'MESO': ['MESO']}


def fetch():
    CC.mkdir(exist_ok=True, parents=True); mf = CC / 'manifest.json'
    man = json.loads(mf.read_text()) if mf.exists() else {}
    import requests
    for n, u in SOURCES.items():
        p = CC / n
        if p.exists() and n in man and man[n]['sha256'] == OD.sha(p): continue
        for a in range(4):
            try:
                r = requests.get(u, timeout=300, headers={'User-Agent': 'python-requests'}); r.raise_for_status(); assert len(r.content) > 300; break
            except Exception:
                if a == 3: raise
                time.sleep(5)
        p.write_bytes(r.content); man[n] = dict(url=u, bytes=len(r.content), sha256=hashlib.sha256(r.content).hexdigest(), retrieved_utc=pd.Timestamp.now('UTC').isoformat())
        mf.write_text(json.dumps(man, indent=2)); print('fetched', n, len(r.content), flush=True)
    if not (CC / 'panel_lists.tsv').exists():
        h = pd.read_csv(R / 'hgnc_complete_set.txt', sep='\t', low_memory=False); ap = set(h.symbol); prev = {}
        for c in ['alias_symbol', 'prev_symbol']:
            for s, q in zip(h.symbol, h[c].fillna('')): prev.update({x: s for x in q.split('|') if x})
        res = lambda t: t if t in ap else prev.get(t)
        def split(t):                       # columns that run together in the PDF, e.g. CACNA2D3CCND3
            if res(t): return [res(t)]
            return next(([res(t[:i]), res(t[i:])] for i in range(2, len(t) - 1) if res(t[:i]) and res(t[i:])), [])
        txt = lambda f: subprocess.run(['pdftotext', '-layout', str(CC / f), '-'], capture_output=True, text=True, check=True).stdout
        tok = lambda t: sorted({g for k in re.findall(r'[A-Z][A-Za-z0-9\-]+', t) for g in split(k)})
        ts = tok(txt('TruSight_RNA_PanCancer_genes.pdf'))
        cm = txt('Caris_test_menu_2021.pdf'); cm = cm[cm.index('Point Mutations and Indels (DNA)'):]
        cm = '\n'.join(l for l in cm.splitlines() if not re.search('Sequencing|Mutations|Fusions|Available|available|order|Caris|Intl|Matters|Skipping', l))
        assert len(ts) == 1385, len(ts)     # the panel's published size
        pd.concat([pd.DataFrame({'list': 'TruSight RNA Pan-Cancer', 'gene': ts}), pd.DataFrame({'list': 'Caris 2021 public menu', 'gene': tok(cm)})]).to_csv(CC / 'panel_lists.tsv', sep='\t', index=False)


def loo_labels(sp, k):
    d = sp.dist(sp.ref[k], k); np.fill_diagonal(d, np.inf); o = np.argpartition(d, K, axis=1)[:, :K]; o = np.take_along_axis(o, np.argsort(np.take_along_axis(d, o, 1), 1), 1)
    return sp.labels[o]


def top_label(lab): return np.array([pd.Series(l).value_counts().index[0] for l in lab])


# ---- random-gene-set test of the subtype score. Everything in this block was fixed before its first run.
# Conventions follow nulls() in analysis/drug_pathways.py, so joint p-values are comparable. Tested direction: low = away from epithelioid.
# Rule 1: the score is distinguishable from an arbitrary gene set only if joint p (patient's weakest cohort against each draw's weakest
#   cohort) is <= ALPHA under A, B1 and B2 on level-5 genes with the Salmon table.
# Rule 2: the patient has a genome-wide lean toward the sarcomatoid side only if, over random axes oriented on TCGA + MESOMICS, its share at
#   the sarcomatoid end minus its share at the epithelioid end is above the 95th percentile of epithelioid tumours treated the same way, in all three cohorts.
NDRAW, ALPHA, SCR = 5000, .05, Path('/private/tmp/claude-501/s/045179526231/scratchpad/yash')
L5N = 'level 5 minus capture-shifted'
NULLS = ['A size', 'B1 expression', 'B2 expression+shift', 'C poles shuffled']


def draw(rng, pool, k, n):
    """n draws of k distinct genes from pool, in exchangeable order."""
    out = np.empty((n, k), int)
    for a in range(0, n, 500):
        r = rng.random((min(500, n - a), len(pool))); q = np.argpartition(r, k - 1, 1)[:, :k]; q = np.take_along_axis(q, np.argsort(np.take_along_axis(r, q, 1), 1), 1); out[a:a + 500] = pool[q]
    return out


def subtype_null(univ, co, tabs, extra, save, S):
    """univ: name -> (genes, epithelioid idx, sarcomatoid idx, training statistic, mean expression, capture shift, on vendor panel).
    extra: capture / FFPE tumours of known non-mesothelioma type (values on the level-5 genes, cohort names); added after the first results, as displaced controls."""
    from scipy.sparse import csr_matrix
    save_, save = save, lambda df, n: (save_(df, n), df)[1]
    C = list(co); ext_v, ext_n = extra; lab = np.concatenate([v[1].to_numpy() for v in co.values()]); own = np.repeat(C, [len(v[0]) for v in co.values()]); tid = np.concatenate([v[0].index for v in co.values()]).astype(str); nt = len(tabs)
    epi = {k: nt + np.flatnonzero((own == k) & (lab == 'Epithelioid')) for k in C}; dec = lambda x: np.minimum((rankdata(x, method='ordinal') - 1) * 10 // len(x), 9).astype(int)
    pat, ctl, ori, aucs, mt, keep = [], [], [], [], [], {}; hist = np.r_[np.full(nt, ''), lab]; ho = 'GSE327166'
    def place(X):
        """percentile and z of every sample (rows) among each cohort's epithelioid tumours, leaving itself out"""
        P, Zs = {}, {}
        for k in C:
            E = X[epi[k]]; n = len(E); lo = np.zeros(X.shape)
            for e in E: lo += (e < X) + .5 * (e == X)
            m, sd = np.broadcast_to(E.mean(0), X.shape).copy(), np.broadcast_to(E.std(0, ddof=1), X.shape).copy(); nn = np.full((len(X), 1), float(n)); i = epi[k]; lo[i] -= .5; nn[i] -= 1
            s1, s2 = E.sum(0), (E ** 2).sum(0); m[i] = (s1 - E) / (n - 1); sd[i] = np.sqrt(np.maximum((s2 - E ** 2 - (n - 1) * m[i] ** 2) / (n - 2), 1e-18)); P[k] = 100 * lo / nn; Zs[k] = (X - m) / sd
        return P, Zs
    def auc(D, k, neg):
        a, b = D[epi[k]], D[nt + np.flatnonzero((own == k) & np.isin(lab, neg))]; return sum((x > b).sum(0) + .5 * (x == b).sum(0) for x in a) / (len(a) * len(b))
    def tstat(D, k): a, b = D[epi[k]], D[nt + np.flatnonzero((own == k) & np.isin(lab, ['Biphasic', 'Sarcomatoid']))]; return ttest_ind(a, b).statistic
    for iu, (un, (g, u, d, comb, ex, sh, pn)) in enumerate(univ.items()):
        G = len(g); Rk = rankdata(np.vstack([np.vstack([t[g].to_numpy() for t in tabs.values()]), *[v[g].to_numpy() for v, _ in co.values()], *([ext_v] if un == L5N else [])]), axis=1) / G; e, c = dec(ex), dec(sh); sg = np.r_[u, d]; k1 = len(u)
        mean = lambda idx: (csr_matrix((np.full(idx.size, 1 / idx.shape[1]), idx.ravel(), np.arange(0, idx.size + 1, idx.shape[1])), shape=(len(idx), G)) @ Rk.T).T
        def matched(rng, use_shift):
            free = np.ones(G, bool); free[sg] = False; key = {}; out = np.empty((NDRAW, len(sg)), int); wide = 0
            for j, a in enumerate(sg): key.setdefault((e[a], c[a] if use_shift else -1, pn[a]), []).append(j)
            for (ee, cc, pp), js in key.items():
                for we, wc in [(we, wc) for we in range(10) for wc in (range(10) if use_shift else [9])]:
                    pool = np.flatnonzero(free & (pn == pp) & (abs(e - ee) <= we) & ((abs(c - cc) <= wc) | (not use_shift)))
                    if len(pool) >= max(10, 3 * len(js)): break
                wide += len(js) * bool(we or (use_shift and wc)); out[:, js] = draw(rng, pool, len(js), NDRAW)
            return out, wide
        ob = [mean(a[None]) for a in (u, d)]; O_ = {'full score': ob[0] - ob[1], 'epithelioid genes only': ob[0], 'sarcomatoid genes only': -ob[1]}; OP = {s: place(x) for s, x in O_.items()}   # every score is signed so that low = less epithelioid
        real = dict(E_vs_S=float(auc(O_['full score'], ho, ['Sarcomatoid'])[0]), E_vs_BS=float(auc(O_['full score'], ho, ['Biphasic', 'Sarcomatoid'])[0])); aucs.append(dict(universe=un, axis_family='real score', draws=1, median_E_vs_S=real['E_vs_S'], median_E_vs_BS=real['E_vs_BS']))
        def axes(name, D):
            """orient on TCGA + MESOMICS, then ask where every sample lands; GSE327166 is never used to orient"""
            t = tstat(D, 'TCGA') + tstat(D, 'MESOMICS'); D = D * np.where(t < 0, -1, 1); a1, a2 = auc(D, ho, ['Sarcomatoid']), auc(D, ho, ['Biphasic', 'Sarcomatoid']); P, _ = place(D)
            fam = {name: np.ones(D.shape[1], bool)}
            if name.startswith(('A', 'second')): fam |= {f'{name}; held-out AUC (E vs S) {lo:.1f}-{hi:.1f}': (a1 >= lo) & (a1 < hi + (hi == 1)) for lo, hi in [(0, .5), (.5, .7), (.7, .8), (.8, .9), (.9, 1)]} | {f'{name}; held-out AUC (E vs S) at least that of the real score': a1 >= real['E_vs_S']}
            for f, m in fam.items():
                aucs.append(dict(universe=un, axis_family=f, draws=int(m.sum()), median_E_vs_S=np.median(a1[m]) if m.any() else np.nan, q95_E_vs_S=np.quantile(a1[m], .95) if m.any() else np.nan, max_E_vs_S=a1[m].max() if m.any() else np.nan, median_E_vs_BS=np.median(a2[m]) if m.any() else np.nan, share_at_or_above_real_E_vs_S=np.mean(a1[m] >= real['E_vs_S']) if m.any() else np.nan, share_at_or_above_real_E_vs_BS=np.mean(a2[m] >= real['E_vs_BS']) if m.any() else np.nan))
                if m.sum() < 20: continue
                for k in C:
                    x = P[k][:, m]; lo, hi, md = (x <= 5).mean(1), (x >= 95).mean(1), np.median(x, 1); asx = (x <= OP['full score'][0][k]).mean(1)
                    for j in range(len(x)):
                        c_ = j >= nt + len(lab); r_ = j < nt or c_
                        if r_ or own[j - nt] == k: ori.append(dict(universe=un, axis_family=f, draws=int(m.sum()), cohort=k, sample=list(tabs)[j] if j < nt else f'{ext_n[j - nt - len(lab)]} {j - nt - len(lab)}' if c_ else tid[j - nt], histology='' if j < nt else 'capture/FFPE control: ' + ext_n[j - nt - len(lab)] if c_ else lab[j - nt], share_sarcomatoid_end=lo[j], share_epithelioid_end=hi[j], lean=lo[j] - hi[j], share_either_end=lo[j] + hi[j], median_percentile=md[j], share_as_low_as_on_real_axis=asx[j]))
            if un == L5N: keep[name] = (P, a1)
        for i_n, nl in enumerate(NULLS):
            rng = np.random.default_rng([SEED, iu, i_n]); wide = 0
            if nl[0] == 'A': idx = draw(rng, np.setdiff1d(np.arange(G), sg), len(sg), NDRAW)
            elif nl[0] == 'C': idx = draw(rng, sg, len(sg), NDRAW)
            else: idx, wide = matched(rng, 'shift' in nl)
            mt.append(dict(universe=un, null=nl, genes=len(sg), genes_with_widened_stratum=wide)); nd = [mean(idx[:, :k1]), mean(idx[:, k1:])]
            for s, D in {'full score': nd[0] - nd[1], 'epithelioid genes only': nd[0], 'sarcomatoid genes only': -nd[1]}.items():
                if nl[0] == 'C' and s != 'full score': continue
                (oP, oZ), (dP, dZ) = OP[s], place(D); p_ = lambda d_, x: (1 + (d_ <= x).sum(-1)) / (1 + d_.shape[-1])
                views = {k: (oP[k][:, 0], dP[k], oZ[k][:, 0], dZ[k]) for k in C}; views['joint (weakest of three)'] = tuple(np.max([v[i] for v in views.values()], 0) for i in range(4)); tail = {k: ((dP[k] >= 95) | (dP[k] <= 5)).mean(1) for k in C}; tail['joint (weakest of three)'] = (np.all([dP[k] >= 95 for k in C], 0) | np.all([dP[k] <= 5 for k in C], 0)).mean(1)
                for k, (a, b, z, dz) in views.items():
                    for j, t in enumerate(tabs): pat.append(dict(universe=un, score=s, null=nl, sample=t, cohort=k, n_epithelioid=len(epi[k]) if k in epi else sum(map(len, epi.values())), draws=NDRAW, observed_percentile=a[j], null_median=np.median(b[j]), null_q05=np.quantile(b[j], .05), null_q95=np.quantile(b[j], .95), draws_as_low=int((b[j] <= a[j]).sum()), empirical_p=p_(b[j], a[j]), lowest_attainable_p=p_(b[j], 0), observed_z=z[j], empirical_p_z=p_(dz[j], z[j]), null_share_beyond_95_5=tail[k][j]))
                    if s == 'full score':
                        q = p_(b, a[:, None])
                        ctl.extend(dict(universe=un, null=nl, compared_with='own cohort' if k in C else k, cohort=own[j - nt], tumour=tid[j - nt], histology=lab[j - nt], observed_percentile=a[j], empirical_p=q[j], null_share_beyond_95_5=tail[k][j]) for j in range(nt, nt + len(lab)) if k not in C or own[j - nt] == k)
                        if k not in C: ctl.extend(dict(universe=un, null=nl, compared_with=k, cohort=ext_n[i], tumour=f'{ext_n[i]} {i}', histology='capture/FFPE control', observed_percentile=a[j], empirical_p=q[j], null_share_beyond_95_5=tail[k][j]) for i, j in enumerate(range(nt + len(lab), len(a))))
                if s == 'full score' and un == L5N: keep['null ' + nl] = {k: (oP[k][0, 0], dP[k][0]) for k in C}
            if nl[0] != 'C': axes(nl, nd[0] - nd[1])
        # equal-power axes: genes ranked 101-1,000 on each side of the training statistic, none shared with the real score
        o = np.argsort(comb); rng = np.random.default_rng([SEED, iu, 9]); a = draw(rng, o[-1000:-100], k1, NDRAW); b = draw(rng, o[100:1000], len(d), NDRAW); axes('second-tier discriminating genes', mean(a) - mean(b))
        S.setdefault('subtype_null', {})[un] = dict(heldout_AUC=real, correlation_training_statistic_vs_capture_shift=float(scipy.stats.spearmanr(comb, sh)[0]), panel_genes_in_universe=int(pn.sum()), panel_genes_in_score=int(pn[sg].sum()))
    pat, ctl, ori, aucs = save(pd.DataFrame(pat), 'subtype_null_patient'), pd.DataFrame(ctl), pd.DataFrame(ori), save(pd.DataFrame(aucs), 'subtype_axis_auc'); save(pd.DataFrame(mt), 'subtype_null_matching')
    ctl.to_csv(O / 'subtype_null_controls.tsv.gz', sep='\t', index=False, float_format='%.5g', compression=dict(method='gzip', mtime=0)); ori.to_csv(O / 'subtype_oriented_samples.tsv.gz', sep='\t', index=False, float_format='%.5g', compression=dict(method='gzip', mtime=0))
    j_ = pat[(pat['sample'] == 'patient, Salmon') & (pat.score == 'full score')].set_index(['universe', 'null', 'cohort']).observed_percentile; ctl['as_low'] = ctl.observed_percentile.to_numpy() <= np.array([j_[a, b, c if w == 'own cohort' else w] for a, b, w, c in zip(ctl.universe, ctl.null, ctl.compared_with, ctl.cohort)])
    cs = save(ctl.groupby(['universe', 'null', 'compared_with', 'cohort', 'histology'], sort=False).agg(n=('tumour', 'size'), n_p05=('empirical_p', lambda x: int((x <= ALPHA).sum())), share_p05=('empirical_p', lambda x: (x <= ALPHA).mean()), n_percentile_at_or_below_5=('observed_percentile', lambda x: int((x <= 5).sum())), n_as_low_as_patient=('as_low', 'sum'), median_null_tail_share=('null_share_beyond_95_5', 'median')).reset_index(), 'subtype_null_control_summary')
    rows = []
    for (un, f, k), q in ori.groupby(['universe', 'axis_family', 'cohort'], sort=False):
        E = q[q.histology == 'Epithelioid']
        for h_, z in q.assign(group=np.where(q.histology == '', q['sample'], q.histology)).groupby('group', sort=False): rows.append(dict(universe=un, axis_family=f, draws=z.draws.iloc[0], cohort=k, group=h_, n=len(z), sarcomatoid_end=z.share_sarcomatoid_end.median(), epithelioid_end=z.share_epithelioid_end.median(), either_end=z.share_either_end.median(), lean=z.lean.median(), median_percentile=z.median_percentile.median(), share_as_low_as_on_real_axis=z.share_as_low_as_on_real_axis.median(), epithelioid_q95_lean=E.lean.quantile(.95), epithelioid_max_lean=E.lean.max(), share_of_group_with_lean_at_or_above_patient=(z.lean >= q[q['sample'] == 'patient, Salmon'].lean.iloc[0]).mean(), epithelioid_q95_either_end=E.share_either_end.quantile(.95), share_of_group_above_epithelioid_q95_lean=(z.lean > E.lean.quantile(.95)).mean()))
    os_ = save(pd.DataFrame(rows), 'subtype_oriented_axes'); m = pat[(pat.universe == L5N) & (pat.score == 'full score') & pat.cohort.str.startswith('joint')].set_index(['sample', 'null']).empirical_p; r = os_[(os_.universe == L5N) & (os_.axis_family == 'A size')].set_index(['group', 'cohort'])
    for t in tabs: S['subtype_null'][t] = dict(joint_p={n: float(m[t, n]) for n in NULLS}, rule1_distinguishable=bool(all(m[t, n] <= ALPHA for n in NULLS[:3])), rule2_genome_wide_lean=bool(all(r.loc[(t, k), 'lean'] > r.loc[(t, k), 'epithelioid_q95_lean'] for k in C)))
    q = ori[(ori.universe == L5N) & ori.histology.str.startswith('capture')]; lim = r.epithelioid_q95_lean.groupby('cohort').first(); q = q[q.axis_family == 'A size']; ok = (q.lean.to_numpy() > lim[q.cohort].to_numpy()); w = pd.Series(ok).groupby([q['sample'].to_numpy()]).all(); S['subtype_null']['capture_controls_meeting_rule2'] = dict(n=len(w), meeting=int(w.sum()))
    j = ctl[(ctl.universe == L5N) & ctl.compared_with.str.startswith('joint')]; S['subtype_null']['joint_p05_by_group'] = {f'{n}: {h_}': f'{int((v.empirical_p <= ALPHA).sum())} of {len(v)}' for (n, h_), v in j.groupby(['null', 'histology'])}; S['subtype_null']['as_low_as_patient_in_all_three_cohorts'] = {h_: f'{int(v.as_low.sum())} of {len(v)}' for h_, v in j[j.null == 'A size'].groupby('histology')}
    return pat, cs, os_, aucs, keep


def main():
    t0 = time.time(); fetch(); O.mkdir(exist_ok=True, parents=True); S = {}
    save = lambda df, n: df.to_csv(O / f'{n}.tsv', sep='\t', index=False, float_format='%.6g')
    for n in list(SOURCES) + ['panel_lists.tsv', 'manifest.json']: OD.track(CC / n)
    OD.track(Path(__file__)); OD.track(ROOT / 'analysis/outlier_decomposition.py')
    meta, labels, genes0, T0, Pv0, ts_, N_, ext0, absent, pm, al, raw = OD.load(); del N_
    sal = pd.read_csv(OD.track(ROOT / 'results/requant/salmon_gencode_v23_gene_tpm.tsv'), sep='\t').set_index('sym').salmon_v23_TPM
    sal = sal.groupby([al(g) for g in sal.index]).sum()
    ok = np.isin(genes0, sal.index); genes = genes0[ok]; T = T0[:, ok]; G = len(genes); gi = pd.Series(range(G), index=genes)
    PT = {'vendor': Pv0[:, ok], 'salmon': sal.reindex(genes).to_numpy()[None]}
    S['genes'] = dict(shared_with_vendor=len(genes0), shared_with_both=G, dropped=sorted(genes0[~ok])); del T0
    projects = sorted(set(labels)); M = np.flatnonzero(labels == 'MESO'); refmed = np.median(T, axis=0)
    S['vendor_salmon_spearman_shared_genes'] = float(scipy.stats.spearmanr(PT['vendor'][0], PT['salmon'][0])[0])

    save(pd.DataFrame(CANDIDATES, columns=['dataset', 'description', 'decision']), 'calibration_candidates')
    # ---------------------------------------------------------------- calibration cohorts on the same genes
    h = pd.read_csv(R / 'hgnc_complete_set.txt', sep='\t', low_memory=False)
    e2s = {e: al(s) for e, s in zip(h.ensembl_gene_id, h.symbol) if isinstance(e, str)}; gs = set(genes); prev = {}
    for c in ['alias_symbol', 'prev_symbol']:
        for s, q in zip(h.symbol, h[c].fillna('')): prev.update({x: al(s) for x in q.split('|') if x})
    bysym = lambda s: al(s) if al(s) in gs else (prev[s] if prev.get(s) in gs else None)
    byens = lambda e: e2s.get(e.split('.')[0])
    cov = OD.covariates(genes, pm, al); L = cov.exon_union.to_numpy()
    coverage = []
    def align(df, mapper, name, unit):
        """df genes x samples, linear scale. unit 'tpm' (or FPKM) or 'counts' (divided by exon-union length)."""
        g = pd.Series([mapper(str(i)) for i in df.index], index=df.index); x = df[g.notna().values].groupby(g.dropna().values).sum().reindex(genes)
        coverage.append(dict(cohort=name, samples=x.shape[1], genes_present=int(x.iloc[:, 0].notna().sum()), genes_absent_set_to_TCGA_median=int(x.iloc[:, 0].isna().sum()), unit=unit))
        v = x.T.to_numpy(float)
        if unit == 'counts': v = v / np.where(np.isnan(L), np.nanmedian(L), L)
        have = ~np.isnan(v[0]); v = v / np.nansum(v, 1, keepdims=True) * refmed[have].sum()
        return np.where(np.isnan(v), refmed, v)
    C = {}                                     # name -> (matrix, metadata frame with columns sample,type,site,library)
    mm = pd.read_csv(CC / 'MET500_meta.txt', sep='\t').set_index('Sample_id'); mx = pd.read_csv(CC / 'MET500_log2fpkm.txt.gz', sep='\t', index_col=0)
    mm['library'] = np.where(mm.index.str.contains('-capt-'), 'capture', 'polyA')
    mm = mm[mm['sample_type'].eq('tumor')].sort_index(); mm = mm[~mm.duplicated(['sample_source', 'library'])]
    for lib in ['capture', 'polyA']:
        q = mm[mm.library == lib]; C[f'MET500 {lib}'] = (align(np.maximum(np.exp2(mx[q.index]) - .001, 0), byens, f'MET500 {lib}', 'tpm'),
            pd.DataFrame({'sample': q.index, 'donor': q.sample_source.values, 'type': q.cohort.values, 'site': q.biopsy_tissue.values, 'tumour_content': q.tc.values}))
    hc = np.exp2(pd.read_csv(CC / HC, sep='\t', index_col=0)) - 1
    C['Treehouse hybrid capture'] = (align(hc, lambda g: al(g) if al(g) in gs else None, 'Treehouse hybrid capture', 'tpm'), pd.DataFrame({'sample': hc.columns, 'donor': hc.columns, 'type': 'GBM', 'site': 'brain (primary glioma)', 'tumour_content': np.nan}))
    va = pd.read_csv(CC / 'Vareslija2019_brainMetPairs.salmon.cts.txt', sep='\t', index_col=0)
    C['Vareslija breast pairs'] = (align(va, byens, 'Vareslija breast pairs', 'counts'), pd.DataFrame({'sample': va.columns, 'donor': [re.sub('[PM]_', '_', c) for c in va.columns], 'type': 'BRCA', 'site': np.where(va.columns.str.contains('M_'), 'brain', 'primary'), 'tumour_content': np.nan}))
    g3 = pd.read_csv(CC / 'GSE345865_BCBM_RNAseq_TPM.txt.gz', sep='\t', low_memory=False).set_index('Gene_Symbol').iloc[:, 8:]
    C['GSE345865 breast'] = (align(g3, bysym, 'GSE345865 breast', 'tpm'), pd.DataFrame({'sample': g3.columns, 'donor': g3.columns, 'type': 'BRCA', 'site': 'breast', 'tumour_content': np.nan}))
    lu = pd.read_excel(CC / 'GSE271259_processed_data.xlsx', sheet_name='Table2').set_index('Gene')
    C['GSE271259 lung brain mets'] = (align(np.exp2(lu), lambda g: byens(g.split('!')[1]), 'GSE271259 lung brain mets', 'counts'), pd.DataFrame({'sample': lu.columns, 'donor': lu.columns, 'type': 'LUAD', 'site': 'brain', 'tumour_content': np.nan}))
    bm = pd.read_excel(CC / 'GSE245467_Brainmets_raw_counts.xlsx').set_index('#NAME')
    C['GSE245467 brain mets'] = (align(bm, bysym, 'GSE245467 brain mets', 'counts'), pd.DataFrame({'sample': bm.columns, 'donor': bm.columns, 'type': [{'BRE': 'BRCA', 'LUN': 'LUNG', 'MEL': 'SKCM', 'RCC': 'KDNY'}[c[:3]] for c in bm.columns], 'site': 'brain', 'tumour_content': np.nan}))
    for k, v in ext0.items():
        a = np.where(np.isnan(v.to_numpy()), np.median(np.nan_to_num(v.to_numpy()), 0), v.to_numpy())[:, ok]; miss = v.isna().all(0).to_numpy()[ok]; a[:, miss] = refmed[miss]
        C[k] = (a, pd.DataFrame({'sample': v.index, 'donor': v.index, 'type': 'MESO' if 'MESO' in k else 'meningioma', 'site': 'primary', 'tumour_content': np.nan}))
    save(pd.DataFrame(coverage), 'calibration_gene_coverage'); del mx, hc, ext0; gc.collect()
    # count/exon-union conversion check where both counts and the authors' TPM exist
    g3c = pd.read_csv(CC / 'GSE345865_BCBM_RNAseq_ReadCounts.txt.gz', sep='\t', low_memory=False).set_index('Gene_Symbol').iloc[:, 8:][g3.columns]
    conv = align(g3c, bysym, 'GSE345865 breast (counts check)', 'counts'); rc, rt = OD.ranks(conv), OD.ranks(C['GSE345865 breast'][0])
    S['count_to_TPM_conversion_check'] = dict(n=len(rc), median_spearman=float(np.median([np.corrcoef(a, b)[0, 1] for a, b in zip(rc, rt)])), median_mean_sq_rank_distance=float(np.median(((rc - rt) ** 2).sum(1))))

    # ---------------------------------------------------------------- gene filters: external lists and references only
    pl = pd.read_csv(CC / 'panel_lists.tsv', sep='\t'); lst = {k: np.isin(genes, [al(g) for g in q.gene]) for k, q in pl.groupby('list')}
    okb = cov.cancer_gene.to_numpy(); ts, vend = lst['TruSight RNA Pan-Cancer'], lst['Caris 2021 public menu']; anylist = okb | ts | vend
    hist = np.isin(genes, [al(s) for s, g in zip(h.symbol, h.gene_group.fillna('')) if re.search(r'\bH(1|2A|2B|3|4) histones', g)])
    mt = np.char.startswith(genes.astype(str), 'MT-'); short = np.isnan(L) | (L <= np.nanquantile(L, .05))
    silent = np.max([np.quantile(T[labels == c], .95, axis=0) for c in projects], axis=0) < 1
    xr = OD.ranks(T).astype(float); cen = {c: xr[labels == c].mean(0) for c in projects}
    def shift(name):
        v, m = C[name]; r = OD.ranks(v).astype(float)
        if name == 'Treehouse hybrid capture': return r.mean(0) - (cen['GBM'] + cen['LGG']) / 2
        if name == 'Vareslija breast pairs': return r[(m.site == 'primary').to_numpy()].mean(0) - cen['BRCA']
        return r.mean(0) - cen['BRCA']
    SHC = ['Treehouse hybrid capture', 'Vareslija breast pairs', 'GSE345865 breast']; shifts = {k: shift(k) for k in SHC}
    def unstable(leave=None):
        s = np.abs(np.median([v for k, v in shifts.items() if k != leave], axis=0)); return s >= np.quantile(s, .75)
    save(pd.DataFrame(np.corrcoef(list(shifts.values())), columns=SHC).assign(cohort=SHC), 'capture_shift_correlation')
    S['capture_shift_correlation'] = np.corrcoef(list(shifts.values())).round(3).tolist()
    m = np.ones(G, bool); LEV = {'0 all shared genes': m.copy()}
    for n, drop in [('1 minus OncoKB cancer list', okb), ('2 minus other panel lists', ts | vend), ('3 minus histone, MT, short', hist | mt | short), ('4 minus silent in TCGA', silent), ('5 minus capture-shifted', unstable())]:
        m = m & ~drop; LEV[n] = m.copy()
    L4, L5 = '4 minus silent in TCGA', '5 minus capture-shifted'
    tab = pd.DataFrame({'gene': genes, 'oncokb': okb, 'trusight_rna': ts, 'caris_menu_2021': vend, 'histone': hist, 'mitochondrial': mt, 'short_exon_union': short, 'silent_in_TCGA': silent, 'capture_shifted': unstable(), 'retained_level4': LEV[L4], 'retained_level5': LEV[L5]})
    tab.to_csv(O / 'gene_filters.tsv.gz', sep='\t', index=False, compression=dict(method='gzip', mtime=0))
    save(pd.DataFrame([dict(filter=k, genes_flagged=int(v.sum())) for k, v in [('OncoKB', okb), ('TruSight RNA Pan-Cancer', ts), ('Caris 2021 menu', vend), ('Caris menu not in OncoKB', vend & ~okb), ('any list', anylist), ('histone', hist), ('MT', mt), ('short or missing length', short), ('silent', silent), ('capture-shifted', unstable())]]
                      + [dict(filter='retained: ' + k, genes_flagged=int(v.sum())) for k, v in LEV.items()]), 'filter_sizes')

    # ================================================================ A
    rng = np.random.default_rng(SEED); sets = dict(LEV)
    for i in range(3): sets[f'random genes, size of level 5 #{i + 1}'] = np.isin(np.arange(G), rng.choice(G, int(LEV[L5].sum()), replace=False))
    for n, drop in [('panel lists', anylist), ('histone, MT, short', hist | mt | short), ('silent in TCGA', silent), ('capture-shifted', unstable())]: sets[f'single filter: {n}'] = ~drop
    rows, ctl, spaces = [], [], {}
    for lev, mk in sets.items():
        sp = OD.Space(T, mk, labels); q = {k: sp.query(v) for k, v in PT.items()}; xs = sp.ref['all'].astype(float)
        d = OD.sqd(xs[M], xs[M]); np.fill_diagonal(d, np.inf); typ = np.sort(d, 1)[:, :K].mean()
        cs = np.array([xs[labels == c].mean(0) for c in projects])
        for tn, v in PT.items():
            pr = OD.ranks(v[:, mk]).astype(float); dm = np.sort(OD.sqd(pr, xs[M])[0])[:K].mean(); dc = np.sqrt(((pr[0] - cs) ** 2).sum(1)); im = projects.index('MESO'); o = np.argsort(dc)
            for k in SP:
                z = q[tn][k]; ml = np.median(sp.loo[k][M]); d15 = float(z['d15'][0])
                rows.append(dict(level=lev, genes=int(mk.sum()), table=tn, space=k, d15=d15, percentile=float(z['pct'][0]), n_TCGA_farther=int((sp.loo[k] > d15).sum()), ratio_to_TCGA_median=d15 / np.median(sp.loo[k]), ratio_to_MESO_median=d15 / ml, ratio_to_TCGA_max=d15 / sp.loo[k].max(),
                    neighbours=OD.counts(z['lab'][0]), n_MESO=int(z['n_meso'][0]), mean_sq_distance_15_nearest_MESO=dm if k == 'all' else np.nan, typical_MESO=typ if k == 'all' else np.nan, distance_multiple_of_typical=dm / typ if k == 'all' else np.nan,
                    nearest_centroid=projects[o[0]], second_centroid=projects[o[1]], MESO_margin=(np.delete(dc, im).min() - dc[im]) / dc[im]))
        for k in SP:
            lab = loo_labels(sp, k); top = top_label(lab); own = (lab == labels[:, None]).mean(1)
            ctl.append(dict(level=lev, genes=int(mk.sum()), space=k, n=len(labels), mean_same_project_neighbours=own.mean(), top_label_correct=(top == labels).mean(), MESO_n=len(M), MESO_same_project_neighbours=own[M].mean(), MESO_top_label_correct=(top[M] == 'MESO').mean(), nonMESO_with_MESO_majority=int(((lab == 'MESO').sum(1) >= 8)[labels != 'MESO'].sum())))
        if lev in (list(LEV)[0], L4, L5): spaces[lev] = sp
        else: del sp
        gc.collect(); print(lev, int(mk.sum()), {(t, k): (round(q[t][k]['pct'][0], 1), OD.counts(q[t][k]['lab'][0])) for t in PT for k in SP}, round(time.time() - t0), flush=True)
    A = pd.DataFrame(rows); b0 = A[(A.level == '0 all shared genes') & (A.space == 'all')].set_index('table').distance_multiple_of_typical
    A['share_of_excess_removed'] = [1 - (r.distance_multiple_of_typical - 1) / (b0[r.table] - 1) if r.space == 'all' else np.nan for r in A.itertuples()]
    save(A, 'patient_by_filter_level'); ctlf = pd.DataFrame(ctl); save(ctlf, 'tcga_label_control'); base = spaces['0 all shared genes']
    print(A.drop(columns=['neighbours']).to_string()); print(ctlf.to_string(), flush=True)
    old = json.loads((ROOT / 'results/outlier-decomposition/summary.json').read_text())['patient_base']
    S['reproduces_published_d15'] = {k: [float(A[(A.level == '0 all shared genes') & (A.table == 'vendor') & (A.space == k)].d15.iloc[0]), old[k]['d15']] for k in SP}
    for k, (a, b) in S['reproduces_published_d15'].items(): assert abs(a - b) < .05, (k, a, b)

    a, b = base.query(C['GSE345865 breast'][0])['all'], base.query(conv)['all']
    S['count_to_TPM_conversion_check'].update(median_d15_author_TPM=float(np.median(a['d15'])), median_d15_from_counts=float(np.median(b['d15'])), same_top_label=float(np.mean(a['top'] == b['top'])))

    # ================================================================ B
    lg = lambda v: np.log2(v / v.sum(1, keepdims=True) * 1e6 + 1).astype(np.float32); lT = lg(T)
    mu = np.mean([lT[labels == c].mean(0) for c in projects], axis=0)           # lineage-neutral expected level
    expd = mu >= 1; pool = np.flatnonzero(expd & ~anylist)                       # about 1 TPM or more
    ter = lambda v: np.searchsorted(np.nanquantile(v, [1 / 3, 2 / 3]), np.nan_to_num(v, nan=np.nanmedian(v))); cell = ter(cov.gc.to_numpy()) * 3 + ter(L)
    def match(idx, n=20):                       # nearest unlisted genes in expected level, same GC and length third
        out = []
        for g in idx: p = pool[(cell[pool] == cell[g]) & (pool != g)]; out.append(p[np.argsort(np.abs(mu[p] - mu[g]), kind='stable')[:n]])
        return np.array(out)
    li = np.flatnonzero(expd & anylist); mt_li = match(li); bg = np.random.default_rng(SEED).choice(pool, len(li), replace=False); mt_bg = match(bg)
    def elev(v, idx, mtc):
        d = lg(v) - mu.astype(np.float32); return np.concatenate([d[i:i + 200][:, idx] - np.median(d[i:i + 200][:, mtc], axis=2) for i in range(0, len(d), 200)])
    okl = okb[li]; pan = (cov.targeted_panel_gene.to_numpy() | False)[li]; vl = vend[li]
    strata = {'Caris 2021 public menu': vl, 'other targeted-panel genes (MSK-IMPACT / Foundation)': pan & ~vl, 'other OncoKB': okl & ~pan & ~vl, 'TruSight RNA only': ~okl & ~vl}
    subsets = {'all OncoKB': okl, **strata}
    EL = {'patient, vendor table': elev(PT['vendor'], li, mt_li), 'patient, Salmon table': elev(PT['salmon'], li, mt_li), 'TCGA': elev(T, li, mt_li)}
    for k, (v, _) in C.items(): EL[k] = elev(v, li, mt_li)
    share = lambda v, w: v[:, w].sum(1) / v.sum(1); src = {'patient, vendor table': PT['vendor'], 'patient, Salmon table': PT['salmon'], 'TCGA': T, **{k: v for k, (v, _) in C.items()}}
    rows = []
    for n, e in EL.items():
        for s, w in subsets.items():
            x = np.median(e[:, w], 1); rows.append(dict(sample_set=n, n=len(e), gene_subset=s, genes=int(w.sum()), median_log2_elevation=np.median(x), min=x.min(), max=x.max(), fold=2 ** np.median(x), TPM_share_all_OncoKB_median=np.median(share(src[n], okb)), TPM_share_all_OncoKB_max=share(src[n], okb).max()))
    el = pd.DataFrame(rows); save(el, 'cancer_list_elevation'); print(el.to_string(), flush=True)
    # is it ONE factor? a constant shift moves every quantile equally and is flat across expression
    qs = [.1, .25, .5, .75, .9]; rows = []; EB = {'patient, vendor table': elev(PT['vendor'], bg, mt_bg)[0], 'patient, Salmon table': elev(PT['salmon'], bg, mt_bg)[0]}
    for n, b in EB.items():
        for s, w in subsets.items():
            a = EL[n][0][w]; x, y = np.quantile(a, qs), np.quantile(b, qs)
            rows.append(dict(table=n, gene_subset=s, genes=int(w.sum()), **{f'shift_q{int(q * 100)}': i - j for q, i, j in zip(qs, x, y)}, list_IQR=x[3] - x[1], unlisted_IQR=y[3] - y[1], share_of_list_genes_above_unlisted_median=float((a > y[2]).mean()), share_above_unlisted_q90=float((a > y[4]).mean())))
    const = pd.DataFrame(rows); save(const, 'elevation_constancy'); print(const.to_string(), flush=True)
    rows = []; bins = pd.qcut(mu[li], 5, labels=False)
    for n in EB:
        for b in range(5): w = (bins == b) & okl; rows.append(dict(table=n, expected_level_fifth=b + 1, genes=int(w.sum()), mean_expected_log2=mu[li][w].mean(), median_log2_elevation=np.median(EL[n][0][w])))
    save(pd.DataFrame(rows), 'elevation_by_expression'); print(pd.DataFrame(rows).to_string(), flush=True)
    r2 = lambda a: 1 - ((a - a.mean()) ** 2).sum() / (a ** 2).sum()
    S['share_of_OncoKB_elevation_sum_of_squares_explained_by_one_constant'] = {n: float(r2(EL[n][0][okl])) for n in EB}
    strat_idx = {s: li[w] for s, w in strata.items()}                            # genes the factors are estimated on
    full = {'Caris 2021 public menu': vend, 'other targeted-panel genes (MSK-IMPACT / Foundation)': cov.targeted_panel_gene.to_numpy() & ~vend, 'other OncoKB': okb & ~cov.targeted_panel_gene.to_numpy() & ~vend, 'TruSight RNA only': ts & ~okb & ~vend}
    def est(v):
        e = elev(v, li, mt_li); return np.median(e[:, okl], 1), {s: np.median(e[:, w], 1) for s, w in strata.items()}
    def correct(v, how):
        one, many = est(v); f = np.zeros(v.shape, np.float32)
        if how == 'one': f[:, okb] = one[:, None]
        else:
            for s, w in full.items(): f[:, w] = many[s][:, None]
        return v / np.exp2(f)
    E1, ES = est(PT['salmon']); E1 = float(E1[0]); ES = {k: float(v[0]) for k, v in ES.items()}; S['patient_factor_log2'] = dict(salmon_one=E1, salmon_strata=ES, vendor_one=float(est(PT['vendor'])[0][0]))
    rows = []
    def prow(name, tn, v, sp, lev):
        q = sp.query(v); rows.append([dict(model=name, table=tn, level=lev, space=k, d15=float(q[k]['d15'][0]), percentile=float(q[k]['pct'][0]), n_TCGA_farther=int((sp.loo[k] > q[k]['d15'][0]).sum()), neighbours=OD.counts(q[k]['lab'][0]), n_MESO=int(q[k]['n_meso'][0]), TPM_share_OncoKB=float(share(v, okb)[0])) for k in SP])
    for tn, v in PT.items():
        prow('uncorrected', tn, v, base, 'all'); prow('one factor on OncoKB', tn, correct(v, 'one'), base, 'all'); prow('one factor per external-list stratum', tn, correct(v, 'strata'), base, 'all')
        for f in [1, 2, 3, 4, 5, 6]: w = v.copy(); w[:, okb] /= 2 ** f; prow(f'fixed sweep: divide OncoKB by {2 ** f}', tn, w, base, 'all')
    pc = pd.DataFrame(sum(rows, [])); save(pc, 'patient_enrichment_corrected'); print(pc.to_string(), flush=True)
    # same tumours as the earlier mixture control
    rs = np.random.default_rng(SEED); sim = np.concatenate([rs.choice(np.flatnonzero(labels == c), 40 if c == 'MESO' else 15, replace=False) for c in projects]); sl = labels[sim]; X = T[sim].astype(np.float64)
    pd2 = {k: float(A[(A.level == '0 all shared genes') & (A.table == 'salmon') & (A.space == k)].d15.iloc[0]) for k in SP}; rows, rec = [], []
    noise = {sd: np.random.default_rng(SEED + 1).normal(0, sd, G) for sd in (1, 2)}     # fixed per-gene probe effect, shared by all samples
    def boost(kind, f):
        v = X.copy()
        if kind == 'strata':
            for s, w in full.items(): v[:, w] *= 2 ** ES[s]
        else:
            v[:, okb] *= 2 ** f
            if kind.startswith('uneven'): v[:, okb] *= 2 ** noise[int(kind[-1])][okb]
        return v
    d0 = base.query(X, exclude=sim)
    def srow(name, q, f=np.nan, corrected=False):
        for k in SP:
            for g, w in [('MESO', sl == 'MESO'), ('other', sl != 'MESO')]:
                a, b = q[k]['d15'][w], d0[k]['d15'][w]
                rows.append(dict(simulation=name, log2_factor=f, corrected=corrected, space=k, group=g, n=int(w.sum()), median_d15=np.median(a), q95_d15=np.quantile(a, .95), max_d15=a.max(), median_percentile=np.median(q[k]['pct'][w]), share_beyond_every_TCGA=np.mean(a > base.loo[k].max()),
                                 patient_d15=pd2[k], share_at_or_beyond_patient=np.mean(a >= pd2[k]), top_label_correct=np.mean(q[k]['top'][w] == sl[w]), MESO_majority=np.mean(q[k]['n_meso'][w] >= 8),
                                 share_of_patient_excess_sq_distance=(np.median(a ** 2) - np.median(b ** 2)) / (pd2[k] ** 2 - np.median(b ** 2))))
    srow('none', d0, 0)
    def both(name, v, f=np.nan, how='one'):
        srow(name, base.query(v, exclude=sim), f); c = correct(v, how); srow(name, base.query(c, exclude=sim), f, True)
        e0, e1 = est(X)[0], est(v)[0]; rec.append(dict(simulation=name, true_log2_factor=f, median_estimated=np.median(e1), median_estimate_before_boost=np.median(e0), q05=np.quantile(e1, .05), q95=np.quantile(e1, .95), median_simulated_OncoKB_TPM_share=np.median(share(v, okb))))
    both("one factor, patient's estimate", boost('one', E1), E1); both("one factor per stratum, patient's estimates", boost('strata', 0), np.nan, 'strata')
    for f in [1, 2, 3, 4, 5, 6]: both(f'one factor, {2 ** f}x', boost('one', f), f)
    for sd in (1, 2): both(f'uneven factor, probe SD {sd} log2', boost(f'uneven{sd}', E1), E1)
    # real assay shifts from other capture cohorts, added in rank space, with and without the boost
    for k, s in shifts.items(): srow(f'measured shift of {k}', base.query(OD.ranks(X) + s, exclude=sim)); srow(f'measured shift of {k} + one factor', base.query(OD.ranks(boost('one', E1)) + s, exclude=sim), E1)
    sims = pd.DataFrame(rows); save(sims, 'enrichment_simulation'); save(pd.DataFrame(rec), 'enrichment_recovery'); print(sims[sims.space == 'all'].to_string()); print(pd.DataFrame(rec).to_string(), flush=True)
    del X; gc.collect()

    # ================================================================ C
    rows, per = [], []
    def score(sp, lev, name, pq):
        v, md = C[name]; q = sp.query(v)
        f = md.copy(); f.insert(0, 'cohort', name); f['level'] = lev
        for k in SP: f[f'd15_{k}'] = q[k]['d15']; f[f'pct_{k}'] = q[k]['pct']; f[f'top_{k}'] = q[k]['top']; f[f'nMESO_{k}'] = q[k]['n_meso']; f[f'beyond_all_{k}'] = q[k]['d15'] > sp.loo[k].max(); f[f'beyond_patient_{k}'] = q[k]['d15'] >= pq[k]['d15'][0]; f[f'as_meso_as_patient_{k}'] = q[k]['n_meso'] >= pq[k]['n_meso'][0]; f[f'patient_d15_{k}'] = pq[k]['d15'][0]; f[f'patient_pct_{k}'] = pq[k]['pct'][0]
        per.append(f)
    for lev in ['0 all shared genes', L4]:
        pq = spaces[lev].query(PT['salmon'])
        for n in C: score(spaces[lev], lev, n, pq)
    pq = spaces[L5].query(PT['salmon'])
    for n in C:
        if n not in SHC: score(spaces[L5], L5, n, pq)
    for n in SHC:                              # leave the scored cohort out of its own gene filter
        sp = OD.Space(T, LEV[L4] & ~unstable(n), labels); score(sp, L5, n, sp.query(PT['salmon'])); del sp; gc.collect()
    P_ = pd.concat(per, ignore_index=True); P_.to_csv(O / 'calibration_samples.tsv.gz', sep='\t', index=False, float_format='%.6g', compression=dict(method='gzip', mtime=0))
    P_['brain_met'] = P_.site.eq('brain') & P_.type.ne('GBM')         # a glioma biopsied in brain is not a metastasis
    def summ(q, **kw):
        e = q.type.map(EXPECT); has = e.notna()
        for k in SP: rows.append(dict(**kw, space=k, n=len(q), median_d15=q[f'd15_{k}'].median(), median_percentile=q[f'pct_{k}'].median(), share_at_or_above_99th=(q[f'pct_{k}'] >= 99).mean(), share_beyond_every_TCGA=q[f'beyond_all_{k}'].mean(), patient_d15=q[f'patient_d15_{k}'].median(), n_at_or_beyond_patient=int(q[f'beyond_patient_{k}'].sum()),
            n_scored_for_label=int(has.sum()), label_correct=np.mean([a in b for a, b in zip(q.loc[has, f'top_{k}'], e[has])]) if has.any() else np.nan, n_MESO_majority=int((q[f'nMESO_{k}'] >= 8).sum()), n_as_many_MESO_as_patient=int(q[f'as_meso_as_patient_{k}'].sum()), commonest_labels='; '.join(f'{a}:{b}' for a, b in q[f'top_{k}'].value_counts().head(4).items())))
    for (n, lev), q in P_.groupby(['cohort', 'level'], sort=False):
        summ(q, cohort=n, level=lev, subset='all')
        if q.brain_met.any(): summ(q[q.brain_met], cohort=n, level=lev, subset='brain metastases')
    MES = P_.type.isin(['MESO', 'meningioma'])
    for lev, q in P_[~MES & P_.brain_met].groupby('level', sort=False): summ(q, cohort='ALL brain metastases', level=lev, subset='brain metastases')
    for lev, q in P_[~MES].groupby('level', sort=False):
        summ(q, cohort='ALL non-MESO calibration tumours', level=lev, subset='all')
        for k in ['all']: f = q[q[f'beyond_all_{k}']]; summ(f, cohort='ALL non-MESO calibration tumours', level=lev, subset='only those beyond every TCGA tumour (all-gene space)') if len(f) else None
    cs_ = pd.DataFrame(rows); save(cs_, 'calibration_summary'); print(cs_[cs_.space != 'var2000'].to_string(), flush=True)
    rows = []
    for (n, lev, ty, st), q in P_.assign(st=np.where(P_.brain_met, 'brain metastasis', 'other site')).groupby(['cohort', 'level', 'type', 'st']): summ(q, cohort=n, level=lev, type=ty, site=st)
    save(pd.DataFrame(rows), 'calibration_by_type')
    # crude correction for turning counts into TPM ourselves: remove the squared distance that step added in GSE345865
    cc_ = S['count_to_TPM_conversion_check']; add = cc_['median_d15_from_counts'] ** 2 - cc_['median_d15_author_TPM'] ** 2; mx0 = float(A[(A.level == '0 all shared genes') & (A.table == 'salmon') & (A.space == 'all')].eval('d15 / ratio_to_TCGA_max').iloc[0]); rows = []
    for n in ['Treehouse hybrid capture', 'GSE345865 breast', 'Vareslija breast pairs', 'GSE271259 lung brain mets', 'GSE245467 brain mets']:
        d = P_[(P_.level == '0 all shared genes') & (P_.cohort == n)].d15_all; own = n in ('Treehouse hybrid capture', 'GSE345865 breast'); dj = np.sqrt(np.maximum(d ** 2 - (0 if own else add), 0))
        rows.append(dict(cohort=n, values='author / Treehouse TPM' if own else 'counts converted here', n=len(d), median_d15=d.median(), n_beyond_every_TCGA=int((d > mx0).sum()), n_at_or_beyond_patient=int((d >= pd2['all']).sum()), adjusted_median_d15=dj.median(), adjusted_n_beyond_every_TCGA=int((dj > mx0).sum()), adjusted_n_at_or_beyond_patient=int((dj >= pd2['all']).sum()), patient_d15=pd2['all'], TCGA_max=mx0))
    save(pd.DataFrame(rows), 'calibration_conversion_adjusted'); print(pd.DataFrame(rows).to_string(), flush=True)
    a = P_[(P_.level == '0 all shared genes')]; pa = a[a.cohort == 'MET500 capture'].merge(a[a.cohort == 'MET500 polyA'], on='donor', suffixes=('_cap', '_poly'))
    S['MET500_pairs'] = dict(n=len(pa), median_d15_capture=float(pa.d15_all_cap.median()), median_d15_polyA=float(pa.d15_all_poly.median()), same_top_label=float((pa.top_all_cap == pa.top_all_poly).mean()))
    t = a[a.cohort.str.startswith('MET500') & a.type.isin(EXPECT)].copy(); t['ok'] = [x in EXPECT[y] for x, y in zip(t.top_all, t.type)]; t['tc_bin'] = pd.cut(t.tumour_content.astype(float), [0, .4, .6, .8, 1.01], labels=['<=0.4', '0.4-0.6', '0.6-0.8', '>0.8'])
    save(t.groupby(['cohort', 'tc_bin'], observed=True).agg(n=('ok', 'size'), label_correct=('ok', 'mean'), median_d15=('d15_all', 'median')).reset_index(), 'met500_by_tumour_content')
    qc = []
    for n, v in src.items(): qc.append(dict(sample_set=n, n=len(v), OncoKB_TPM_share_median=np.median(share(v, okb)), OncoKB_TPM_share_max=share(v, okb).max(), silent_genes=int(silent.sum()), share_silent_over_1TPM_median=np.median((v[:, silent] > 1).mean(1)), share_silent_over_1TPM_max=(v[:, silent] > 1).mean(1).max(), zero_genes_median=np.median((v == 0).sum(1)), zero_genes_min=int((v == 0).sum(1).min())))
    save(pd.DataFrame(qc), 'assay_signatures'); print(pd.DataFrame(qc).to_string(), flush=True)
    spaces.clear(); gc.collect()

    # ================================================================ D (conventions of analysis/meso_atlas.py)
    raw_e2s = dict(zip(h.dropna(subset=['ensembl_gene_id']).ensembl_gene_id, h.dropna(subset=['ensembl_gene_id']).symbol))
    def tosym(df): s = pd.Series([raw_e2s.get(g.split('.')[0]) for g in df.index], index=df.index); return df[s.notna().values].groupby(s.dropna().values).sum().T
    TT = pd.read_csv(R / 'tcga-umap/reference_log2tpm1.tsv.gz', sep='\t', index_col=0).loc[meta.index[meta.project.eq('TCGA-MESO')]]
    tl = pd.read_csv(OD.track(R / 'TCGA_MESO_clinical.tsv'), sep='\t').set_index('sampleID').histological_type.reindex(TT.index).map({f'{x} mesothelioma': x for x in ['Epithelioid', 'Biphasic', 'Sarcomatoid']}).fillna('Not specified')
    mt_ = pd.concat([pd.read_csv(R / f'MESOMICS_gene_FPKM_matrix_{q}.csv', index_col=0) for q in ['1_50', '51_100', '101_129']], axis=1); mt_.columns = mt_.columns.str.replace('FPKM.', '', regex=False)
    cl = pd.read_excel(R / 'MESOMICS_TableS2-3_SamplesOverview.xlsx', header=2).set_index('Sample'); ids = [v for v in cl.index if v in mt_ and v != 'MESO_054_T']
    MM, ml = tosym(mt_[ids] / mt_[ids].sum() * 1e6), cl.loc[ids, 'Type'].map({'MME': 'Epithelioid', 'MMB': 'Biphasic', 'MMS': 'Sarcomatoid'})
    GG = tosym(pd.read_csv(R / 'meso-extra/GSE327166_bulkRNA_TPM_matrix.tsv.gz', sep='\t', index_col=0)); gm = pd.read_csv(R / 'meso-extra/GSE327166_bulkRNA_sample_metadata.tsv.gz', sep='\t').set_index('dbgap_id').reindex(GG.index)
    keep = gm.index[gm.case_diagnosis.str.startswith('Mesothelioma', na=False) & gm.prox_slide_histology.isin(['Epithelioid', 'Biphasic', 'Sarcomatoid'])]; GG, gl = GG.loc[keep], gm.loc[keep].prox_slide_histology
    rawv = pd.read_csv(ROOT / 'inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM.groupby(level=0).sum(); raws = pd.read_csv(ROOT / 'results/requant/salmon_gencode_v23_gene_tpm.tsv', sep='\t').set_index('sym').salmon_v23_TPM
    g0 = sorted(set(MM) & set(TT) & set(GG) & set(rawv.index)); co = {'TCGA': (TT, tl), 'MESOMICS': (MM, ml), 'GSE327166': (GG, gl)}
    # corrected Salmon table (one factor), back on original symbols where they are in the map universe
    cs1 = pd.Series(correct(PT['salmon'], 'one')[0], genes); rk = lambda a: rankdata(a, axis=1) / a.shape[1]
    raws_c = raws.copy(); hit = [g for g in raws.index if al(g) in gs and okb[gi[al(g)]]]; raws_c[hit] = raws[hit] / 2 ** E1
    inlev = lambda g, m: al(g) in gs and m[gi[al(g)]]
    uni = {'original universe': g0, **{f'level {n}': [g for g in g0 if inlev(g, LEV[n])] for n in ['1 minus OncoKB cancer list', L4, L5]}}; rows, info, ref_sets, keepS = [], [], {}, {}
    for un, g in uni.items():
        g = [x for x in g if x in raws.index]; Z = {k: (rk(v[g].to_numpy()), lab.to_numpy()) for k, (v, lab) in co.items()}
        if un == 'original universe': g_all, Z_all = g, Z
        t = [ttest_ind(x[lab == 'Epithelioid'], x[np.isin(lab, ['Biphasic', 'Sarcomatoid'])]).statistic for x, lab in (Z['TCGA'], Z['MESOMICS'])]
        comb = np.where(np.sign(t[0]) == np.sign(t[1]), np.sign(t[0]) * np.minimum(abs(t[0]), abs(t[1])), 0); o = np.argsort(comb)
        variants = {'genes reselected in this universe': (o[-100:], o[:100])}
        if un == 'original universe': orig = ([g[i] for i in o[-100:]], [g[i] for i in o[:100]])
        else: pos = {x: i for i, x in enumerate(g)}; variants['original score genes that survive the filter'] = tuple(np.array([pos[x] for x in s if x in pos]) for s in orig)
        for vn, (u, d) in variants.items():
            sc = lambda x: x[:, u].mean(1) - x[:, d].mean(1); Q = {k: sc(x) for k, (x, _) in Z.items()}; e, lb = Q['GSE327166'], Z['GSE327166'][1]
            info.append(dict(universe=un, score_genes=vn, genes=len(g), n_epithelioid_genes=len(u), n_sarcomatoid_genes=len(d), heldout_AUC_E_vs_BS=mannwhitneyu(e[lb == 'Epithelioid'], e[lb != 'Epithelioid']).statistic / ((lb == 'Epithelioid').sum() * (lb != 'Epithelioid').sum())))
            for tn, rw in [('vendor', rawv), ('salmon', raws), ('salmon, enrichment divided out', raws_c)]:
                pr = rk(rw[g].to_numpy()[None])[0]; ps = pr[u].mean() - pr[d].mean(); br = np.random.default_rng(SEED); bs = np.array([pr[br.choice(u, len(u))].mean() - pr[br.choice(d, len(d))].mean() for _ in range(2000)])
                for k in Q:
                    for s in ['Epithelioid', 'Biphasic', 'Sarcomatoid']:
                        v = Q[k][Z[k][1] == s]; rows.append(dict(universe=un, score_genes=vn, table=tn, cohort=k, subtype=s, n=len(v), median_score=np.median(v), patient_score=ps, patient_percentile=100 * np.mean(v < ps), n_below_patient=int((v < ps).sum()), score_boot_lo=np.quantile(bs, .025), score_boot_hi=np.quantile(bs, .975), percentile_at_boot_lo=100 * np.mean(v < np.quantile(bs, .025)), percentile_at_boot_hi=100 * np.mean(v < np.quantile(bs, .975))))
            if vn.startswith('genes'): keepS[un] = (Q, {k: Z[k][1] for k in Z}, ps)
            ref_sets[(un, vn)] = ([g[i] for i in u], [g[i] for i in d])
    sub = pd.DataFrame(rows); save(sub, 'subtype_percentiles'); save(pd.DataFrame(info), 'subtype_score_info')
    was = pd.read_csv(ROOT / 'results/meso-subtype/subtype_score_by_cohort.tsv', sep='\t'); now = sub[(sub.universe == 'original universe') & (sub.table == 'vendor')]
    S['subtype_reproduction_max_abs_percentile_difference'] = float(np.abs(was.patient_percentile.to_numpy() - now.patient_percentile.to_numpy()).max()); S['subtype_universe_genes'] = [len(g0), len(g_all)]
    print(sub[sub.subtype != 'Biphasic'].drop(columns=['score_boot_lo', 'score_boot_hi']).to_string()); print(pd.DataFrame(info).to_string(), flush=True)
    # how far could assay alone move the score? (rank-space, original score genes present in the map universe)
    rows = []
    for (un, vn), (u, d) in ref_sets.items():
        a, b = [np.array([gi[al(x)] for x in s if al(x) in gs]) for s in (u, d)]; p = OD.ranks(PT['salmon']).astype(float)[0]; me = xr[M]; lab = tl.to_numpy(); assert list(TT.index) == list(meta.index[M])
        s_ = lambda x: x[..., a].mean(-1) - x[..., b].mean(-1); em = np.median(s_(me)[lab == 'Epithelioid']); r = dict(universe=un, score_genes=vn, patient_minus_TCGA_epithelioid_median=s_(p) - em)
        for k, v in shifts.items(): r[f'score_shift_{k}'] = s_(v)
        w = T[M][lab == 'Epithelioid'].copy(); w[:, okb] *= 2 ** E1; r['score_shift_simulated_enrichment_epithelioid'] = float(np.median(s_(OD.ranks(w).astype(float)) - s_(me)[lab == 'Epithelioid'])); r['n_epithelioid'] = int((lab == 'Epithelioid').sum()); rows.append(r)
    disp = pd.DataFrame(rows); save(disp, 'subtype_assay_displacement'); print(disp.T.to_string(), flush=True)

    # is that placement more than any random gene set would give? (added after the first report; rules above subtype_null)
    f_ = SCR / 'quant.sf'; alt = ROOT / 'results/drug-pathways/same_assay_reference_gene_tpm.tsv.gz'
    if f_.exists():
        q = pd.read_csv(f_, sep='\t').set_index('Name').TPM; tx = pd.read_csv(SCR / 'tx2gene_v23.tsv', sep='\t', header=None).set_index(0)[2]; refp = q.groupby(tx.reindex(q.index).to_numpy()).sum(); S['reference_patient_source'] = dict(file='quant.sf', sha256=OD.sha(f_), transcripts_without_gene=int(tx.reindex(q.index).isna().sum()))
    else: q = pd.read_csv(alt, sep='\t'); refp = q.set_index(q.columns[0])[q.columns[-1]]; S['reference_patient_source'] = dict(file=str(alt.relative_to(ROOT)))
    pan = set(OD.track(R / 'caris-panel/caris_720_genes.txt').read_text().split()); cons = np.median(np.array(list(shifts.values())), 0); univ = {}
    for un in [L5N, 'original universe']:
        g = [x for x in uni[un] if x in raws.index]; Z = {k: rk(co[k][0][g].to_numpy()) for k in ('TCGA', 'MESOMICS')}; t = [ttest_ind(Z[k][co[k][1] == 'Epithelioid'], Z[k][co[k][1].isin(['Biphasic', 'Sarcomatoid'])]).statistic for k in Z]
        comb = np.where(np.sign(t[0]) == np.sign(t[1]), np.sign(t[0]) * np.minimum(abs(t[0]), abs(t[1])), 0); o = np.argsort(comb); assert ([g[i] for i in o[-100:]], [g[i] for i in o[:100]]) == ref_sets[(un, 'genes reselected in this universe')]
        ex = np.mean([TT[g].mean(), np.log2(MM[g] + 1).mean(), np.log2(GG[g] + 1).mean()], 0); univ[un] = (g, o[-100:], o[:100], comb, ex, np.array([cons[gi[al(x)]] if al(x) in gs else np.median(cons) for x in g]), np.array([x in pan or al(x) in pan for x in g]))
    g = univ[L5N][0]; S['reference_patient_source']['score_universe_genes_missing'] = sum(x not in refp.index for x in g); tabs = {'patient, Salmon': raws, 'patient, vendor': rawv, 'other Caris patient (pancreatic), Salmon': refp.reindex(sorted(set(raws.index) | set(refp.index))).fillna(0)}
    ec = ['Treehouse hybrid capture', 'GSE345865 breast', 'Vareslija breast pairs', 'GSE271259 lung brain mets', 'GSE245467 brain mets']; ix = np.array([gi[al(x)] for x in g])
    PN, CN, ON, AN, kN = subtype_null(univ, co, tabs, (np.vstack([src[n][:, ix] for n in ec]), np.repeat(ec, [len(src[n]) for n in ec])), save, S)
    # tumours of known, non-mesothelioma identity on the real axis: TCGA polyA and the capture / FFPE cohorts
    u, d = univ[L5N][1:3]; ax_ = lambda x: (lambda r: r[:, u].mean(1) - r[:, d].mean(1))(rk(x[:, ix])); Eq = {k: ax_v[ax_l == 'Epithelioid'] for k, (ax_v, ax_l) in {k: (keepS[L5N][0][k], keepS[L5N][1][k]) for k in co}.items()}; pr = rk(raws[g].to_numpy()[None])[0]; ps = pr[u].mean() - pr[d].mean(); rows = []
    def onaxis(src_, ty, v): w = np.max([(e[:, None] < v).mean(0) * 100 for e in Eq.values()], 0); rows.append(dict(source=src_, type=ty, n=len(v), median_score=np.median(v), share_at_or_below_patient=np.mean(v <= ps), share_at_or_below_5th_percentile_in_all_cohorts=np.mean(w <= 5), patient_score=ps))
    v = ax_(T); S['subtype_null']['TCGA_MESO_score_max_abs_difference_between_the_two_loads'] = float(np.abs(v[M] - keepS[L5N][0]['TCGA']).max()); lt = np.asarray(labels)
    for ty in sorted(set(lt)): onaxis('TCGA', ty, v[lt == ty])
    onaxis('TCGA', 'all non-MESO', v[lt != 'MESO'])
    cv = ax_(np.vstack([src[n] for n in ec])); onaxis('calibration', 'five non-MET500 capture / FFPE cohorts, pooled', cv)
    for n, w in src.items():
        if n not in ('TCGA',) and not n.startswith('patient'): onaxis('calibration', n, ax_(w))
    NM = pd.DataFrame(rows); save(NM, 'subtype_axis_other_tumours')
    for q in (PN[PN.universe == L5N].drop(columns=['universe', 'draws']), CN[CN.universe == L5N], ON[(ON.universe == L5N)].drop(columns='universe'), AN, NM): print(q.to_string(), flush=True)

    figures(A, ctlf, sims, EL, EB, subsets, P_, sub, keepS, pd2, E1)
    null_figure(PN, kN, np.concatenate([co[k][1].to_numpy() for k in co]), np.repeat(list(co), [len(co[k][0]) for k in co]), keepS, v, lt, cv, ps)
    S['n_reference'] = len(labels); S['seconds'] = round(time.time() - t0); S.pop('seconds')
    (O / 'summary.json').write_text(json.dumps(S, indent=2, default=float))
    outs = sorted(p for p in O.iterdir() if p.name != 'manifest.json')
    rel = lambda p: str(Path(p).relative_to(ROOT))
    (O / 'manifest.json').write_text(json.dumps(dict(script=rel(__file__), command='.venv/bin/python analysis/capture_robust_map.py', seed=SEED, neighbours=K, versions=dict(python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__, sklearn=sklearn.__version__),
        network='Stage 1 only; public files listed in references/capture-calibration/manifest.json; no patient data sent', inputs={rel(p): OD.sha(p) for p in OD.INPUTS}, outputs={rel(p): OD.sha(p) for p in outs}), indent=2))
    print('done', round(time.time() - t0), 's')


def figures(A, ctl, sims, EL, EB, subsets, P_, sub, keepS, pd2, E1):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    INK, MUT, GR, BL, OR, GN, RD = '#1f1f1f', '#666666', '#e8e8e8', '#2a78b5', '#d9822b', '#3a8f5c', '#b5322a'
    plt.rcParams.update({'font.size': 9.5, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': MUT, 'axes.titlesize': 10.5, 'axes.titlelocation': 'left', 'axes.titlecolor': INK, 'legend.frameon': False, 'text.color': INK})
    def end(f, n, cap): f.text(.01, .008, cap, fontsize=8, color=MUT, va='bottom'); f.savefig(O / n, dpi=170); plt.close(f)
    lev = [l for l in A.level.unique() if l[0].isdigit()]; x = np.arange(len(lev)); nm = [l.replace(' minus ', ' minus\n').replace(' cancer list', '').replace('other panel', 'other\npanel').replace('histone, MT, short', 'histone,\nMT, short').replace('silent in TCGA', 'silent\nin TCGA').replace('capture-shifted', 'capture-\nshifted') + f'\n({int(A[A.level == l].genes.iloc[0]):,})' for l in lev]
    f, ax = plt.subplots(1, 3, figsize=(17, 5.4))
    for t, c in [('vendor', OR), ('salmon', BL)]:
        for k, ls in [('all', '-'), ('pca50', ':')]:
            q = A[(A.table == t) & (A.space == k)].set_index('level').loc[lev]; ax[0].plot(x, q.ratio_to_TCGA_max, ls, color=c, marker='o', lw=2, label=f"{t} table, {'all genes' if k == 'all' else '50 PCs'}"); ax[1].plot(x, q.n_MESO, ls, color=c, marker='o', lw=2)
    ax[0].axhline(1, color=INK, lw=1); ax[0].text(0, .985, 'farthest TCGA tumour', ha='left', va='top', fontsize=8.5); ax[0].set_ylim(0, None); ax[0].legend(fontsize=8.5, loc='lower left'); ax[0].set_ylabel("patient's 15th-neighbour distance / TCGA maximum"); ax[0].set_title('A. Is the patient still outside the TCGA range?')
    ax[1].set_ylim(0, 15.5); ax[1].set_ylabel('MESO among 15 nearest'); ax[1].set_title('B. Does the MESO neighbourhood hold?')
    q = ctl[ctl.space == 'all'].set_index('level').loc[lev]; ax[2].plot(x, q.top_label_correct * 100, color=GN, marker='o', lw=2, label='all 3,041 TCGA tumours'); ax[2].plot(x, q.MESO_top_label_correct * 100, color=RD, marker='o', lw=2, label='TCGA MESO (n=87)'); ax[2].set_ylim(0, 103); ax[2].legend(loc='lower left'); ax[2].set_ylabel('nearest-neighbour label correct (%)'); ax[2].set_title('C. Control: do the filters break TCGA labels?')
    for a in ax: a.set_xticks(x, nm, fontsize=7.5); a.grid(axis='y', color=GR); a.set_axisbelow(True)
    f.tight_layout(rect=(0, .04, 1, 1)); end(f, 'filters.png', 'Filters are cumulative, left to right; gene counts in brackets. All filters come from external lists or reference cohorts, never from the patient.')
    f, ax = plt.subplots(1, 3, figsize=(17, 5.6), gridspec_kw={'width_ratios': [1, 1, .9]}); a = ax[0]; e = EL['patient, Salmon table'][0]; bx = [EB['patient, Salmon table']] + [e[subsets[k]] for k in reversed(list(subsets))]; nmx = ['unlisted genes'] + list(reversed(list(subsets)))
    tm = [None] + [np.median(EL['TCGA'][:, subsets[k]], 1).max() for k in reversed(list(subsets))]
    for i, (v, t) in enumerate(zip(bx, tm)):
        c = '#9a9a9a' if i == 0 else BL; a.plot(np.quantile(v, [.1, .9]), [i, i], color=c, lw=1.4); a.plot(np.quantile(v, [.25, .75]), [i, i], color=c, lw=9, solid_capstyle='butt', alpha=.45); a.scatter(np.median(v), i, color=c, s=60, zorder=3); a.text(np.median(v), i + .22, f'{2 ** np.median(v):.1f}x', ha='center', fontsize=9)
        if t is not None: a.plot([t, t], [i - .3, i + .12], color=RD, lw=2)
    a.set_ylim(-.5, len(bx) - .3); a.plot([], [], color=RD, lw=2, label='highest of 3,041\nTCGA tumours'); a.legend(fontsize=8.5, loc='lower right'); a.set_yticks(range(len(bx)), [f"{n.replace(' (', chr(10) + '(')}\n(n={len(v):,})" for n, v in zip(nmx, bx)], fontsize=8.5); a.set_xlabel('patient elevation over expression-matched unlisted genes (log2)'); a.set_title("A. Vendor's published genes are raised about 17x")
    a = ax[1]; q = sims[(sims.space == 'all') & ~sims.corrected & (sims.simulation.str.startswith('one factor, ') & ~sims.simulation.str.contains('patient') | sims.simulation.eq('none'))]
    for g, c in [('MESO', RD), ('other', BL)]:
        z = q[q.group == g].sort_values('log2_factor'); a.plot(z.log2_factor, z.median_d15, color=c, marker='o', lw=2, label=f'{g} TCGA tumours, median (n={z.n.iloc[0]})'); a.plot(z.log2_factor, z.max_d15, color=c, lw=1.2, ls=':', label=f'{g}, maximum')
    a.axhline(pd2['all'], color=INK, ls='--', lw=1.5); a.text(6, pd2['all'], 'patient', ha='right', va='bottom', fontweight='bold'); a.axvline(E1, color=MUT, lw=1); a.text(E1 - .06, 6.5, "patient's\nestimated\nfactor", fontsize=8.5, color=MUT, va='bottom', ha='right'); a.set_ylim(0, 29); a.legend(fontsize=8.5, loc='lower right'); a.set_xlabel('simulated enrichment of cancer-list genes (log2 factor)'); a.set_ylabel('distance to 15th neighbour, all genes'); a.set_title('B. Enrichment alone, added to real TCGA tumours')
    a = ax[2]; q = sims[(sims.space == 'all') & (sims.group == 'MESO') & ~sims.corrected]; pick = [n for n in q.simulation.unique() if not re.match(r'one factor, \d', n) and n != 'none']; z = q.set_index('simulation').loc[pick]; y = np.arange(len(z))[::-1]
    a.barh(y, z.share_of_patient_excess_sq_distance * 100, .6, color=[BL if 'measured' not in n else OR for n in pick]); [a.text(max(v, 0) * 100 + 1, i, f'{v:.0%}', va='center', fontsize=9) for i, v in zip(y, z.share_of_patient_excess_sq_distance)]; a.axvline(100, color=INK, lw=1); a.set_xlim(0, max(110, z.share_of_patient_excess_sq_distance.max() * 115)); a.set_yticks(y, [n.replace(' of ', ' of\n').replace(', ', ',\n') for n in pick], fontsize=8); a.set_xlabel("% of patient's excess squared distance reproduced"); a.set_title('C. TCGA MESO tumours, n=40')
    for a in ax: a.grid(axis='x' if a is ax[2] else 'both', color=GR); a.set_axisbelow(True)
    f.tight_layout(rect=(0, .04, 1, 1)); end(f, 'enrichment.png', 'A: dot median, thick bar middle half, line 10th-90th percentile of genes. B, C: a model, cancer-list genes multiplied by a factor in linear TPM. "Measured shift" adds the average rank shift of a real capture cohort against the same tumour type in TCGA.')
    q = P_[P_.level == '0 all shared genes']; names = list(dict.fromkeys(q.cohort)); groups = [(n, s) for n in names for s in (['brain', 'other'] if q[q.cohort == n].brain_met.any() and not q[q.cohort == n].brain_met.all() else ['any'])]
    f, ax = plt.subplots(1, 3, figsize=(17, 7), sharey=True, gridspec_kw={'width_ratios': [1.6, 1, 1]}); rg = np.random.default_rng(1); ylab = []
    for i, (n, s) in enumerate(groups[::-1]):
        z = q[q.cohort == n]; z = z if s == 'any' else z[z.brain_met == (s == 'brain')]; br = z.brain_met.all(); c = RD if br else BL if z.type.iloc[0] not in ('MESO', 'meningioma') else '#8a8a8a'
        ax[0].scatter(z.d15_all, i + rg.uniform(-.28, .28, len(z)), s=9, color=c, alpha=.55, lw=0); ax[0].plot([z.d15_all.median()] * 2, [i - .36, i + .36], color=INK, lw=2); ylab.append(f"{n}{'' if s == 'any' else ', brain mets' if s == 'brain' else ', other'} (n={len(z)})")
        e = z.type.map(EXPECT); has = e.notna()
        if has.any(): v = np.mean([t in u for t, u in zip(z.loc[has, 'top_all'], e[has])]) * 100; ax[1].barh(i, v, .6, color=c); ax[1].text(v + 1, i, f'{v:.0f}%', va='center', fontsize=9)
        else: ax[1].text(1, i, 'no TCGA class', va='center', fontsize=8.5, color=MUT)
        v = (z.nMESO_all >= 8).mean() * 100; ax[2].barh(i, v, .6, color=c); ax[2].text(v + 1, i, f'{v:.0f}%', va='center', fontsize=9)
    ax[0].axvline(pd2['all'], color=INK, ls='--', lw=1.5); ax[0].text(pd2['all'] + .2, len(groups) - .35, 'patient', ha='left', fontweight='bold'); mxr = float(A[(A.level == '0 all shared genes') & (A.table == 'salmon') & (A.space == 'all')].eval('d15/ratio_to_TCGA_max').iloc[0]); ax[0].axvline(mxr, color=MUT, lw=1); ax[0].text(mxr - .2, len(groups) - .35, 'TCGA max', ha='right', fontsize=8.5, color=MUT)
    ax[0].set_yticks(range(len(groups)), ylab); ax[0].set_xlabel('distance to 15th TCGA neighbour, all genes'); ax[1].set_xlim(0, 112); ax[2].set_xlim(0, 112); ax[1].set_xlabel('% correct'); ax[2].set_xlabel('% of samples')
    for a, t in zip(ax, ['A. How far from TCGA?', 'B. Nearest label matches the known type', 'C. MESO majority among 15 neighbours']): a.set_title(t, pad=16); a.grid(axis='x', color=GR); a.set_axisbelow(True)
    f.tight_layout(rect=(0, .04, 1, 1)); end(f, 'calibration.png', 'Red: brain metastases. Blue: other tumours. Grey: mesothelioma and meningioma cohorts from the earlier analysis. No cohort here uses a cancer-gene-boosted capture design.')
    f, ax = plt.subplots(1, 2, figsize=(16, 5.8)); un = [u for u in sub.universe.unique()]; col = {'TCGA': BL, 'MESOMICS': GN, 'GSE327166': OR}; a = ax[0]; lab = []; i = 0
    for u in un[::-1]:
        for t in ['salmon, enrichment divided out', 'salmon', 'vendor']:
            for k, c in col.items(): z = sub[(sub.universe == u) & (sub.table == t) & (sub.cohort == k) & sub.score_genes.str.startswith('genes')].set_index('subtype'); a.scatter(z.patient_percentile['Epithelioid'], i, s=60, color=c, marker='o', zorder=3, alpha=.85); a.scatter(z.patient_percentile['Sarcomatoid'], i, s=52, facecolor='none', edgecolor=c, marker='s', zorder=3)
            lab.append(f'{u.replace("level ", "")}: {t}'); i += 1
        i += .6; lab.append(None)
    ys = []; j = 0
    for l in lab:
        if l is None: j += .6
        else: ys.append(j); j += 1
    a.set_yticks(ys, [l for l in lab if l], fontsize=8.5); a.set_xlim(-3, 103); a.set_xlabel('patient percentile within group'); a.grid(axis='x', color=GR); a.set_axisbelow(True); a.set_title('A. Patient percentile (filled: among epithelioid; open: among sarcomatoid)')
    for k, c in col.items(): a.scatter([], [], color=c, label=k)
    a.legend(fontsize=8.5, loc='center'); a = ax[1]; Q, LB, _ = keepS[un[-1]]; ps = sub[(sub.universe == un[-1]) & sub.score_genes.str.startswith('genes')].groupby('table').patient_score.first(); i = 0; tk = []; sc = {'Epithelioid': BL, 'Biphasic': '#e0a526', 'Sarcomatoid': RD}
    for k in Q:
        for s in sc: v = Q[k][LB[k] == s]; a.scatter(i + rg.uniform(-.25, .25, len(v)), v, s=15, color=sc[s], alpha=.75, lw=0); a.plot([i - .33, i + .33], [np.median(v)] * 2, color=INK, lw=1.7); tk.append((i, f'{s[:4]}.\nn={len(v)}')); i += 1
        a.text(i - 2, .475, k, ha='center', va='bottom'); i += .5
    a.set_ylim(-.42, .47)
    for t, c, dy in [('vendor', OR, 0), ('salmon', INK, 0)]: a.axhline(ps[t], color=c, ls='--', lw=1.4, label=f'patient, {t} table')
    a.legend(fontsize=8.5, loc='lower left', ncol=2); a.set_xticks([p for p, _ in tk], [t for _, t in tk], fontsize=8); a.set_ylabel('subtype score (high = epithelioid)'); a.set_title('B. Scores on the assay-robust genes (level 5)', pad=20)
    f.tight_layout(rect=(0, .04, 1, 1)); end(f, 'subtype.png', 'Score genes are chosen in TCGA and MESOMICS only; GSE327166 is held out. Resemblance in one specimen, not a pathology subtype.')


def null_figure(PN, kN, lab, own, keepS, tv, tl_, cv, ps):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    INK, MUT, GR, BL, OR, RD = '#1f1f1f', '#666666', '#e8e8e8', '#2a78b5', '#d9822b', '#b5322a'; ho = 'GSE327166'
    f, ax = plt.subplots(2, 2, figsize=(14, 10.4)); b = np.linspace(0, 100, 21); x = (b[1:] + b[:-1]) / 2
    for a, fam, tt in [(ax[0, 0], 'A size', 'A. Random axes, oriented on the training cohorts'), (ax[0, 1], 'second-tier discriminating genes', 'B. Axes from other subtype genes, as accurate as the real score')]:
        P = kN[fam][0][ho]; h = lambda v: np.histogram(v, b)[0] / v.size * 100
        for v, c, n, z in [(P[0], RD, 'patient', 4), (P[2], OR, 'other Caris patient (pancreatic)', 3), (P[3:3 + len(lab)][(own == ho) & (lab == 'Sarcomatoid')], '#7a5195', 'sarcomatoid (n=16)', 2), (P[3:3 + len(lab)][(own == ho) & (lab == 'Epithelioid')], '#8a8a8a', 'epithelioid (n=40), left out in turn', 1)]: a.plot(x, h(v), color=c, marker='o', ms=4, lw=2, label=n, zorder=z)
        a.set_xlabel('percentile among held-out epithelioid mesotheliomas (0 = sarcomatoid side)'); a.set_ylabel('% of 5,000 axes'); a.set_title(tt); a.set_ylim(0, None); a.legend(fontsize=9, loc='upper right' if fam != 'A size' else 'upper center')
    a = ax[1, 0]; q = PN[(PN.universe == L5N) & (PN.score == 'full score') & PN.cohort.str.startswith('joint')]
    for i, (t, c, n) in enumerate([('patient, Salmon', RD, 'patient, Salmon table'), ('patient, vendor', '#d98a84', 'patient, vendor table'), ('other Caris patient (pancreatic), Salmon', OR, 'other Caris patient')]):
        z = q[q['sample'] == t].set_index('null').loc[NULLS]; y = np.arange(4)[::-1] + .25 - .25 * i; a.barh(y, z.empirical_p, .22, color=c, label=n); a.plot(z.lowest_attainable_p, y, '|', color=INK, ms=13, mew=2, label='lowest p possible' if i == 0 else None); [a.text(p_ + .008, yy, f'{p_:.2f}', va='center', fontsize=9) for p_, yy in zip(z.empirical_p, y)]
    a.axvline(ALPHA, color=INK, ls='--', lw=1.2); a.text(ALPHA + .003, 3.55, '0.05', fontsize=9); a.set_ylim(-.5, 3.75); a.set_yticks(range(4)[::-1], ['A. size', 'B1. + expression', 'B2. + capture shift', 'C. poles shuffled']); a.set_xlabel('joint p, weakest of three cohorts'); a.set_title('C. The real score against random gene sets'); a.legend(fontsize=9, loc='upper right')
    a = ax[1, 1]; Q, LB, _ = keepS[L5N]; g = lambda s: np.concatenate([Q[k][LB[k] == s] for k in Q]); w = [(s, g(s), '#8a8a8a') for s in ['Epithelioid', 'Biphasic', 'Sarcomatoid']] + [(f'TCGA {t}', tv[tl_ == t], BL) for t in ['PAAD', 'LUAD', 'BRCA', 'HNSC', 'SARC']] + [('All TCGA non-MESO', tv[tl_ != 'MESO'], BL), ('Capture / FFPE,\nnon-MESO', cv, BL)]; rg = np.random.default_rng(1)
    for i, (n, v, c) in enumerate(w[::-1]): vv = v if len(v) < 400 else rg.choice(v, 400, replace=False); a.scatter(vv, i + rg.uniform(-.25, .25, len(vv)), s=8, color=c, alpha=.5, lw=0); a.plot([np.median(v)] * 2, [i - .33, i + .33], color=INK, lw=2); a.text(.47, i, f'{100 * np.mean(v <= ps):.0f}%', va='center', fontsize=9.5)
    a.text(.47, len(w) - .35, 'at or below\npatient', fontsize=8.5, color=MUT, va='bottom'); a.axvline(ps, color=RD, lw=2); a.set_xlim(-.45, .6); a.set_ylim(-.6, len(w) + .3); a.set_yticks(range(len(w)), [f'{n} ({len(v):,})' for n, v, _ in w[::-1]]); a.set_xlabel('subtype score (red line: patient)'); a.set_title('D. Other cancers also score this low')
    for a in ax.flat: a.grid(axis='both' if a in (ax[0, 0], ax[0, 1]) else 'x', color=GR); a.set_axisbelow(True)
    f.tight_layout(rect=(0, .035, 1, 1)); f.text(.01, .008, 'Capture-robust genes, Salmon table unless stated. A, B: held-out cohort GSE327166, not used to orient the axes. The 5,000 axes share genes and are not independent.  D: at most 400 points drawn per row; black line = median of all.', fontsize=8, color=MUT); f.savefig(O / 'subtype_null.png', dpi=170); plt.close(f)


if __name__ == '__main__': main()
