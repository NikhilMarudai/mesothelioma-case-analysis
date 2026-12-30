"""For each drug class under discussion: is the target pathway present, altered, or transcriptionally active in this tumour?

1  TEAD inhibitors            Hippo/TEAD scores, positive and negative halves kept apart
2  MTA-cooperative PRMT5      MTAP RNA, the 9p neighbourhood, PRMT5 complex, CDK4/6 axis
3  current regimen            pemetrexed, platinum/DNA-repair and immune-context genes
4  Hallmark scan              rank score on assay-robust genes with assay and admixture checks
5  evidence table
6  random-gene-set nulls       is any signature percentile distinguishable from an arbitrary gene set in this sample?

The patient library is a hybrid capture with about 720 boosted genes, so panel genes are never read as raw levels.
Rules fixed on references only; the patient's values choose no gene, filter or threshold. RNA pathway activity is not
protein activity and not drug sensitivity. Research support only.
    .venv/bin/python analysis/drug_pathways.py
Network: one public UCSC gene track (chromosome 9p, hg19), cached under results/drug-pathways/. No patient data is sent.
"""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import io, json, re, tarfile, time
sys.path.insert(0, str(Path(__file__).resolve().parent))
import outlier_decomposition as OD
import capture_robust_map as CR
import numpy as np, pandas as pd, scipy
from scipy.stats import rankdata, spearmanr, mannwhitneyu

ROOT, R, CC, SEED = OD.ROOT, OD.R, CR.CC, OD.SEED
O = ROOT / 'results/drug-pathways'
SCR = Path('/private/tmp/claude-501/s/045179526231/scratchpad/yash')      # same-assay reference; gene table is cached in O on first run
COH = ['TCGA', 'MESOMICS', 'GSE327166']; HIST = ['Epithelioid', 'Biphasic', 'Sarcomatoid']
HI, LO, HI2, LO2 = 95, 5, 90, 10                                      # extreme / still-extreme cut-offs, fixed in advance
DEL9P = (21.1e6, 29.5e6)                                             # OncoScan 9p loss segment holding the 8.3 Mb deep deletion, hg19, rounded

# 18 genes, Table 1 of Danaher 2018 (PMC6013904); the published weights are not reproduced, so the score here is unweighted
TIS = 'PSMB10 HLA-DQA1 HLA-DRB1 CMKLR1 HLA-E NKG7 CD8A CCL5 CXCL9 CD27 CXCR6 IDO1 STAT1 TIGIT LAG3 CD274 PDCD1LG2 CD276'.split()
GENES = {
    'Hippo upstream / core': 'NF2 LATS1 LATS2 STK3 STK4 SAV1 MOB1A MOB1B TAOK1 WWC1 FAT1 FAT4 PTPN14 AMOT AMOTL1',
    'YAP/TAZ-TEAD': 'YAP1 WWTR1 TEAD1 TEAD2 TEAD3 TEAD4 VGLL4',
    'TEAD targets': 'CYR61 CTGF ANKRD1 AMOTL2 AXL MYOF',
    'MTAP / 9p21': 'MTAP CDKN2A CDKN2B',
    'PRMT5 axis': 'PRMT5 WDR77 MAT2A RIOK1 CLNS1A',
    'CDK4/6 axis': 'CDK4 CDK6 CCND1 CCND2 CCND3 CCNE1 RB1 E2F1',
    'Pemetrexed-related': 'TYMS DHFR GART FOLR1 SLC19A1 SLC46A1 FPGS GGH',
    'Platinum / DNA repair': 'ERCC1 SLFN11 BRCA1 BRCA2 RAD51 XRCC1 BAP1',
    'Immune context': 'CD274 PDCD1LG2 CD276 CD8A CD3D CD3E GZMB PRF1 CXCL9 CXCL10 IFNG STAT1 IDO1 PSMB10 CCL5 NKG7 CXCR6 TIGIT LAG3 CD27 CMKLR1',
    'Antigen presentation': 'B2M HLA-A HLA-B HLA-C HLA-E HLA-DRA HLA-DRB1 HLA-DQA1 TAP1 TAP2 TAPBP NLRC5'}
GENES = {k: v.split() for k, v in GENES.items()}
SHOWN = {'CYR61': 'CCN1', 'CTGF': 'CCN2'}
# expected leader of a Hallmark set across TCGA projects, written down before scoring
KNOWN = {'BILE_ACID_METABOLISM': ['LIHC'], 'XENOBIOTIC_METABOLISM': ['LIHC'], 'COAGULATION': ['LIHC'], 'ANDROGEN_RESPONSE': ['PRAD'], 'ESTROGEN_RESPONSE_EARLY': ['BRCA'],
         'ALLOGRAFT_REJECTION': ['DLBC'], 'MYOGENESIS': ['SARC'], 'OXIDATIVE_PHOSPHORYLATION': ['KICH'], 'E2F_TARGETS': ['TGCT', 'DLBC', 'CESC'], 'HYPOXIA': ['KIRC', 'HNSC', 'GBM'], 'EPITHELIAL_MESENCHYMAL_TRANSITION': ['SARC', 'MESO', 'GBM']}

pct = lambda v, x: 100 * (np.sum(v < x) + .5 * np.sum(v == x)) / len(v)       # mid-rank percentile, project convention
sh = lambda g: SHOWN.get(g, g)

# ---- random-gene-set nulls. Everything in this block was fixed before the first run.
NDRAW, ALPHA = 5000, .05
NULLSETS = {'TEAD_score': 'high', 'TEAD_positive_half': 'high', 'TEAD_negative_half': 'low', 'Wang22': 'high', 'Core4_targets': 'high', 'TIS18_unweighted': 'low'}
NULLS = {'A size': 'random genes, same set sizes', 'B1 expression': 'random genes matched on mesothelioma-cohort expression decile (and panel status)',
         'B2 expression+shift': 'random genes matched on expression decile and capture-shift decile (and panel status)', 'C sign': 'real TEAD genes, positive / negative labels shuffled'}
# A score is "distinguishable from an arbitrary gene set" only if its joint p (weakest of the three cohorts, against the weakest of the
# three cohorts for each random draw) is <= ALPHA under A, B1 and B2 on assay-robust genes, Salmon table. An RNA grade of "moderate" needs that; otherwise "weak".


def nulls(genes, U, panel, expr, shift, sets, PT, REF, MX, ids, PAAD, SC, save, S):
    """Where does the patient land for random gene sets? Matching uses reference cohorts only; the patient chooses nothing."""
    from scipy.sparse import csr_matrix
    names = list(PT) + ['reference']; stack = np.vstack([*PT.values(), REF, *[MX[k] for k in COH], PAAD]); at, i = {}, len(names)
    for k, v in [*[(k, MX[k]) for k in COH], ('PAAD', PAAD)]: at[k] = slice(i, i + len(v)); i += len(v)
    dec = lambda x: np.minimum((rankdata(x, method='ordinal') - 1) * 10 // len(x), 9).astype(int)
    pick30 = {k: set(np.random.default_rng([SEED, j]).choice(len(MX[k]), 30, replace=False)) for j, k in enumerate(COH)}
    rows, ctl, refr, mt, keep = [], [], [], [], {}
    def draw(rng, pool, k, n):                                               # n draws of k distinct genes, in exchangeable order
        out = np.empty((n, k), int)
        for a in range(0, n, 500): r = rng.random((min(500, n - a), len(pool))); q = np.argpartition(r, k - 1, 1)[:, :k]; q = np.take_along_axis(q, np.argsort(np.take_along_axis(r, q, 1), 1), 1); out[a:a + 500] = pool[q]
        return out
    for iu, (u, m) in enumerate(U.items()):
        g = genes[m]; G = len(g); ix = {x: j for j, x in enumerate(g)}; Rk = rankdata(stack[:, m], axis=1) / G; e, c, pn = dec(expr[m]), dec(shift[m]), panel[m]
        mean = lambda idx: (csr_matrix((np.full(idx.size, 1 / idx.shape[1]), idx.ravel(), np.arange(0, idx.size + 1, idx.shape[1])), shape=(len(idx), G)) @ Rk.T).T    # samples x draws
        def matched(rng, sg, use_shift):
            """One random partner per signature gene, distinct within a stratum; thin strata widen in shift, then in expression."""
            free = np.ones(G, bool); free[sg] = False; key = {}; out = np.empty((NDRAW, len(sg)), int); wide = 0
            for j, a in enumerate(sg): key.setdefault((e[a], c[a] if use_shift else -1, pn[a]), []).append(j)
            for (ee, cc, pp), js in key.items():
                for we, wc in [(we, wc) for we in range(10) for wc in (range(10) if use_shift else [9])]:
                    pool = np.flatnonzero(free & (pn == pp) & (abs(e - ee) <= we) & ((abs(c - cc) <= wc) | (not use_shift)))
                    if len(pool) >= max(10, 3 * len(js)): break
                wide += len(js) * bool(we or (use_shift and wc)); out[:, js] = draw(rng, pool, len(js), NDRAW)
            return out, wide
        blocks = {'TEAD': ('TEAD_positive_half', 'TEAD_negative_half'), 'Wang22': ('Wang22',), 'Core4_targets': ('Core4_targets',), 'TIS18_unweighted': ('TIS18_unweighted',)}
        for ib, (b, parts) in enumerate(blocks.items()):
            sg = [np.array([ix[x] for x in dict.fromkeys(sets[q]) if x in ix]) for q in parts]; al_ = np.concatenate(sg); k1 = len(sg[0]); ob = [mean(a[None])[:, 0] for a in sg]
            for i_n, nl in enumerate(NULLS):
                if nl == 'C sign' and b != 'TEAD': continue                  # a one-direction set has no sign structure to shuffle
                rng = np.random.default_rng([SEED, iu, ib, i_n]); wide = 0
                if nl == 'A size': idx = draw(rng, np.setdiff1d(np.arange(G), al_), len(al_), NDRAW)
                elif nl == 'C sign': idx = draw(rng, al_, len(al_), NDRAW)
                else: idx, wide = matched(rng, al_, 'shift' in nl)
                if nl.startswith('B'): mt.append(dict(universe=u, set=b, null=nl, genes=len(al_), genes_with_widened_stratum=wide))
                nd = [mean(idx[:, :k1])] + ([mean(idx[:, k1:])] if len(sg) > 1 else []); sc = dict(zip(parts, zip(ob, nd)))
                if b == 'TEAD': sc = {'TEAD_score': (ob[0] - ob[1], nd[0] - nd[1]), **sc}
                for s, (o, D) in sc.items():
                    hi = NULLSETS[s] == 'high'; ext = lambda d, x: d >= x if hi else d <= x; p_ = lambda d, x: (1 + ext(d, x).sum(-1)) / (1 + d.shape[-1])
                    nset = '/'.join(str(len(a)) for a in sg) if s == 'TEAD_score' else str(len(sg[parts.index(s)]))
                    place = lambda j, sl: (pct(o[sl], o[j]), 100 * ((D[sl] < D[j]).sum(0) + .5 * (D[sl] == D[j]).sum(0)) / (sl.stop - sl.start), (o[j] - o[sl].mean()) / o[sl].std(ddof=1), (D[j] - D[sl].mean(0)) / D[sl].std(0, ddof=1))
                    def row(j, sl, **k): a, d, z, dz = place(j, sl); return (a, z), (d, dz), dict(universe=u, set=s, direction=NULLSETS[s], null=nl, **k, n=sl.stop - sl.start, genes=nset, draws=NDRAW, observed_percentile=a, null_median=np.median(d), null_q05=np.quantile(d, .05), null_q95=np.quantile(d, .95), draws_as_extreme=int(ext(d, a).sum()), empirical_p=p_(d, a), lowest_attainable_p=p_(d, 100 if hi else 0), observed_z=z, empirical_p_z=p_(dz, z), null_share_beyond_95_5=np.mean((d >= 95) | (d <= 5)))
                    for t in PT:
                        O_, D_ = [], []
                        for k in COH:
                            a, d, q = row(names.index(t), at[k], table=t, cohort=k); rows.append(q); O_.append(a); D_.append(d); assert t != 'salmon' or abs(a[0] - pct(SC[u]['M_' + k][s].to_numpy(), SC[u]['pt_salmon'][s][0])) < 1.5, (u, s, k)
                        f = np.min if hi else np.max; (O_, Oz), (D_, Dz) = [np.array(x) for x in zip(*O_)], [np.array(x) for x in zip(*D_)]; a, d = f(O_), f(D_, 0)
                        rows.append(dict(universe=u, set=s, direction=NULLSETS[s], null=nl, table=t, cohort='joint (weakest of three)', n=sum(len(v) for v in MX.values()), genes=nset, draws=NDRAW, observed_percentile=a, null_median=np.median(d), null_q05=np.quantile(d, .05), null_q95=np.quantile(d, .95), draws_as_extreme=int(ext(d, a).sum()), empirical_p=p_(d, a), lowest_attainable_p=p_(d, 100 if hi else 0), observed_z=f(Oz), empirical_p_z=p_(f(Dz, 0), f(Oz)), null_share_beyond_95_5=np.mean((D_ >= 95).all(0) | (D_ <= 5).all(0))))
                        if t == 'salmon': keep[u, s, nl] = dict(zip(COH, zip(O_, D_)))
                    refr.append(row(names.index('reference'), at['PAAD'], cohort='TCGA PAAD (own tumour type)')[2])
                    if nl != 'C sign':
                        for k in COH:                                        # every tumour in turn as the "patient", against the rest of its own cohort
                            loo = lambda x: 100 * (rankdata(x, axis=0) - 1) / (len(x) - 1); a, d = loo(o[at[k]]), loo(D[at[k]]); p = p_(d, a[:, None])
                            ctl += [dict(universe=u, set=s, null=nl, cohort=k, tumour=ids[k][j], in_random_30=j in pick30[k], observed_percentile=a[j], empirical_p=p[j], null_q05=np.quantile(d[j], .05), null_q95=np.quantile(d[j], .95), null_share_beyond_95_5=np.mean((d[j] >= 95) | (d[j] <= 5))) for j in range(len(a))]
    NT, CT = save(pd.DataFrame(rows), 'null_test_patient'), save(pd.DataFrame(ctl), 'null_test_control_tumours'); save(pd.DataFrame(refr), 'null_test_reference_patient'); save(pd.DataFrame(mt), 'null_test_matching')
    P_ = NT[NT.table == 'salmon'].set_index(['universe', 'set', 'null', 'cohort']); out = []
    for key, v in CT.groupby(['universe', 'set', 'null', 'cohort'], sort=False):
        w = v[v.in_random_30]; q = P_.loc[key]; out.append(dict(zip(['universe', 'set', 'null', 'cohort'], key)) | dict(n_all=len(v), share_p05_all=(v.empirical_p <= ALPHA).mean(), n_random=len(w), count_p05_random=int((w.empirical_p <= ALPHA).sum()), median_null_tail_share=v.null_share_beyond_95_5.median(), q95_null_tail_share=v.null_share_beyond_95_5.quantile(.95), patient_p=q.empirical_p, patient_null_tail_share=q.null_share_beyond_95_5, share_of_tumours_with_p_at_or_below_patient=(v.empirical_p <= q.empirical_p).mean(), share_of_tumours_with_tail_share_at_or_above_patient=(v.null_share_beyond_95_5 >= q.null_share_beyond_95_5).mean()))
    CS = save(pd.DataFrame(out), 'null_test_control_summary'); jp = lambda s, nl, u='assay-robust': float(P_.loc[(u, s, nl, 'joint (weakest of three)')].empirical_p)
    S['null_test'] = {s: dict(joint_p={nl: jp(s, nl) for nl in NULLS if nl != 'C sign' or s.startswith('TEAD')}, distinguishable=all(jp(s, nl) <= ALPHA for nl in list(NULLS)[:3])) for s in NULLSETS}
    q = P_.xs('joint (weakest of three)', level='cohort'); S['null_test_share_of_random_sets_beyond_95_5_in_all_three_cohorts'] = {f'{s}: {nl}': float(q.loc[('assay-robust', s, nl)].null_share_beyond_95_5) for s in ['TEAD_positive_half', 'Wang22', 'Core4_targets'] for nl in list(NULLS)[:3]}
    for s in NULLSETS: S['null_test'][s].update(joint_p_uncapped_z={nl: float(q.loc[('assay-robust', s, nl)].empirical_p_z) for nl in S['null_test'][s]['joint_p']}, lowest_attainable_joint_p={nl: float(q.loc[('assay-robust', s, nl)].lowest_attainable_p) for nl in S['null_test'][s]['joint_p']})
    return NT, CS, CT, pd.DataFrame(refr), keep


def main():
    t0 = time.time(); O.mkdir(exist_ok=True, parents=True); S = {}
    save = lambda df, n: (df.to_csv(O / f'{n}.tsv', sep='\t', index=False, float_format='%.5g'), df)[1]
    for f in ['outlier_decomposition.py', 'capture_robust_map.py', 'drug_pathways.py']: OD.track(ROOT / 'analysis' / f)

    # ================================================================ load
    meta, labels, genes, T, Pv, ts, N, ext, absent, pm, al, raw = OD.load()
    h = pd.read_csv(R / 'hgnc_complete_set.txt', sep='\t', low_memory=False)
    sal = pd.read_csv(OD.track(ROOT / 'results/requant/salmon_gencode_v23_gene_tpm.tsv'), sep='\t').set_index('sym').salmon_v23_TPM
    sal = sal.groupby([al(g) for g in sal.index]).sum()
    cache = O / 'same_assay_reference_gene_tpm.tsv.gz'
    if (SCR / 'quant.sf').exists():
        q = pd.read_csv(SCR / 'quant.sf', sep='\t').set_index('Name'); tx = pd.read_csv(SCR / 'tx2gene_v23.tsv', sep='\t', header=None).set_index(0)[2]
        assert q.index.isin(tx.index).all(); y = q.TPM.groupby(tx.reindex(q.index).to_numpy()).sum(); y.rename_axis('sym').rename('TPM').reset_index().to_csv(cache, sep='\t', index=False, float_format='%.6g', compression=dict(method='gzip', mtime=0))
        S['same_assay_reference_quant_sha256'] = OD.sha(SCR / 'quant.sf')
    y = pd.read_csv(OD.track(cache), sep='\t').set_index('sym').TPM; y = y.groupby([al(g) for g in y.index]).sum()
    fl = pd.read_csv(OD.track(ROOT / 'results/capture-robust-map/gene_filters.tsv.gz'), sep='\t').set_index('gene')
    gone = set(absent['MESOMICS (MESO)']) | set(absent['GSE327166 (MESO)'])
    ok = np.array([g in sal.index and g in y.index and g in fl.index and g not in gone for g in genes])
    refmed0 = np.median(T, 0); T = T[:, ok]; N = N.loc[:, ok]; Pv = Pv[:, ok]; ext = {k: v.loc[:, ok] for k, v in ext.items() if '(MESO)' in k}; genes = genes[ok]; G = len(genes)
    gi = {g: i for i, g in enumerate(genes)}; gs = set(genes); fl = fl.loc[genes]
    prev = {}
    for c in ['alias_symbol', 'prev_symbol']:
        for s, qq in zip(h.symbol, h[c].fillna('')): prev.update({x: al(s) for x in qq.split('|') if x})
    bysym = lambda s: al(s) if al(s) in gs else (prev[s] if prev.get(s) in gs else None)
    e2s = {e: al(s) for e, s in zip(h.ensembl_gene_id, h.symbol) if isinstance(e, str)}; byens = lambda e: e2s.get(e.split('.')[0])
    pl = OD.track(R / 'caris-panel/caris_720_genes.txt').read_text().split(); panel = np.isin(genes, [bysym(g) or g for g in pl])
    base_drop = (fl.histone | fl.mitochondrial | fl.short_exon_union | fl.silent_in_TCGA).to_numpy(bool)

    PT = {'salmon': sal.reindex(genes).to_numpy()[None], 'vendor': Pv}; REF = y.reindex(genes).to_numpy()[None]
    tl = pd.read_csv(OD.track(R / 'TCGA_MESO_clinical.tsv'), sep='\t').set_index('sampleID').histological_type.reindex(meta.index[labels == 'MESO']).map({f'{x} mesothelioma': x for x in HIST}).fillna('Not specified').to_numpy()
    cl = pd.read_excel(R / 'MESOMICS_TableS2-3_SamplesOverview.xlsx', header=2).set_index('Sample')
    ml = cl.Type.reindex(ext['MESOMICS (MESO)'].index).map({'MME': 'Epithelioid', 'MMB': 'Biphasic', 'MMS': 'Sarcomatoid'}).to_numpy()
    gl = pd.read_csv(R / 'meso-extra/GSE327166_bulkRNA_sample_metadata.tsv.gz', sep='\t').set_index('dbgap_id').prox_slide_histology.reindex(ext['GSE327166 (MESO)'].index).to_numpy()
    MX = {'TCGA': T[labels == 'MESO'], 'MESOMICS': ext['MESOMICS (MESO)'].to_numpy(), 'GSE327166': ext['GSE327166 (MESO)'].to_numpy()}; HL = {'TCGA': tl, 'MESOMICS': ml, 'GSE327166': gl}
    for v in list(MX.values()) + [T, *PT.values(), REF]: assert np.isfinite(v).all()
    save(pd.DataFrame([dict(cohort=k, histology=s, n=int((HL[k] == s).sum())) for k in COH for s in HIST + ['Not specified']]), 'cohort_sizes')
    projects = sorted(set(labels)); PAAD = T[labels == 'PAAD']

    # calibration cohorts (loaders follow capture_robust_map.py; same sources, same conversions)
    L = OD.covariates(genes, pm, al).exon_union.to_numpy(); refmed = np.median(T, 0)
    def align(df, mapper, counts=False):
        g = pd.Series([mapper(str(i)) for i in df.index], index=df.index); v = df[g.notna().values].groupby(g.dropna().values).sum().reindex(genes).T.to_numpy(float)
        if counts: v = v / np.where(np.isnan(L), np.nanmedian(L), L)
        have = ~np.isnan(v[0]); v = v / np.nansum(v, 1, keepdims=True) * refmed[have].sum(); return np.where(np.isnan(v), refmed, v)
    C = {}; read = lambda n, **k: pd.read_csv(OD.track(CC / n), sep='\t', low_memory=False, **k)
    mm = read('MET500_meta.txt').set_index('Sample_id'); mx = read('MET500_log2fpkm.txt.gz', index_col=0); mm['library'] = np.where(mm.index.str.contains('-capt-'), 'capture', 'polyA')
    mm = mm[mm['sample_type'].eq('tumor')].sort_index(); mm = mm[~mm.duplicated(['sample_source', 'library'])]
    for lib in ['capture', 'polyA']: q = mm[mm.library == lib]; C[f'MET500 {lib}'] = (align(np.maximum(np.exp2(mx[q.index]) - .001, 0), byens), pd.DataFrame({'donor': q.sample_source.values, 'type': q.cohort.values, 'site': q.biopsy_tissue.values}))
    hc = np.exp2(read(CR.HC, index_col=0)) - 1; C['Treehouse hybrid capture'] = (align(hc, lambda g: al(g) if al(g) in gs else None), pd.DataFrame({'donor': hc.columns, 'type': 'GBM', 'site': 'glioma'}))
    va = read('Vareslija2019_brainMetPairs.salmon.cts.txt', index_col=0); C['Vareslija breast pairs'] = (align(va, byens, True), pd.DataFrame({'donor': va.columns, 'type': 'BRCA', 'site': np.where(va.columns.str.contains('M_'), 'brain', 'primary')}))
    g3 = read('GSE345865_BCBM_RNAseq_TPM.txt.gz').set_index('Gene_Symbol').iloc[:, 8:]; C['GSE345865 breast'] = (align(g3, bysym), pd.DataFrame({'donor': g3.columns, 'type': 'BRCA', 'site': 'breast'}))
    lu = pd.read_excel(OD.track(CC / 'GSE271259_processed_data.xlsx'), sheet_name='Table2').set_index('Gene'); C['GSE271259 lung brain mets'] = (align(np.exp2(lu), lambda g: byens(g.split('!')[1]), True), pd.DataFrame({'donor': lu.columns, 'type': 'LUAD', 'site': 'brain'}))
    bm = pd.read_excel(OD.track(CC / 'GSE245467_Brainmets_raw_counts.xlsx')).set_index('#NAME'); C['GSE245467 brain mets'] = (align(bm, bysym, True), pd.DataFrame({'donor': bm.columns, 'type': [{'BRE': 'BRCA', 'LUN': 'LUNG', 'MEL': 'SKCM', 'RCC': 'KDNY'}[c[:3]] for c in bm.columns], 'site': 'brain'}))
    SHC = ['Treehouse hybrid capture', 'Vareslija breast pairs', 'GSE345865 breast']; xr = OD.ranks(T).astype(float); cen = {c: xr[labels == c].mean(0) for c in ['GBM', 'LGG', 'BRCA']}; shifts = {}
    for n in SHC:
        v, m = C[n]; r = OD.ranks(v).astype(float); r = r[(m.site == 'primary').to_numpy()] if n.startswith('Vares') else r
        shifts[n] = r.mean(0) - ((cen['GBM'] + cen['LGG']) / 2 if n.startswith('Tree') else cen['BRCA'])
    def unstable(leave=None): s = np.abs(np.median([v for k, v in shifts.items() if k != leave], axis=0)); return s >= np.quantile(s, .75)
    S['capture_shift_flag_agreement_with_published_filter'] = float((unstable() == fl.capture_shifted.to_numpy()).mean()); assert S['capture_shift_flag_agreement_with_published_filter'] > .97

    # gene universes: published filters, with the exact panel list replacing the earlier proxy cancer-gene lists
    robust = ~panel & ~base_drop & ~fl.capture_shifted.to_numpy(bool); U = {'all genes': np.ones(G, bool), 'panel removed': ~panel, 'assay-robust': robust, 'strict (level 5, panel removed)': fl.retained_level5.to_numpy(bool) & ~panel}
    LOO = {n: ~panel & ~base_drop & ~unstable(n) for n in SHC}                 # a cohort never filters the genes it is scored on
    save(pd.DataFrame([dict(universe=k, genes=int(v.sum()), panel_genes=int((v & panel).sum())) for k, v in U.items()]), 'gene_universes'); S['panel_genes_in_universe'] = int(panel.sum()); S['genes'] = G
    print('loaded', G, {k: int(v.sum()) for k, v in U.items()}, round(time.time() - t0), flush=True)

    # ================================================================ scores
    sig = {k: [al(g) for g in v] for k, v in json.loads(OD.track(R / 'signatures.json').read_text()).items()}
    pos, neg, wang, core = sig['Calvet_positive'], sig['Calvet_negative'], sig['Wang22'], ['CTGF', 'CYR61', 'ANKRD1', 'AMOTL2']
    hall = {p[0][9:]: [al(g) for g in p[2:]] for p in (l.rstrip('\n').split('\t') for l in OD.track(R / 'h.all.v2025.1.Hs.symbols.gmt').read_text().splitlines())}
    sets = {'TEAD_positive_half': pos, 'TEAD_negative_half': neg, 'Wang22': wang, 'Core4_targets': core, 'TIS18_unweighted': TIS, **hall}
    def scoreall(v, m):
        """Mean within-sample rank (0-1) of each set inside gene universe m; TEAD score = positive minus negative half."""
        r = rankdata(v[:, m], axis=1) / m.sum(); ix = {g: i for i, g in enumerate(genes[m])}
        d = {k: r[:, [ix[g] for g in s if g in ix]].mean(1) for k, s in sets.items()}; d['TEAD_score'] = d['TEAD_positive_half'] - d['TEAD_negative_half']; return pd.DataFrame(d)
    save(pd.DataFrame([dict(set=k, published=len(s), on_panel=sum(g in gs and panel[gi[g]] for g in s), **{f'used, {u}': sum(g in gs and m[gi[g]] for g in s) for u, m in U.items()}) for k, s in sets.items()]), 'set_coverage')
    SC = {u: dict(TCGA=scoreall(T, m), ref=scoreall(REF, m), **{'pt_' + k: scoreall(v, m) for k, v in PT.items()}, **{'M_' + k: scoreall(v, m) for k, v in MX.items()}) for u, m in U.items()}
    allsets = list(SC['assay-robust']['TCGA'].columns); isM, isP = labels == 'MESO', labels == 'PAAD'

    rows = []
    for u, d in SC.items():
        for s in allsets:
            off = d['ref'][s][0] - d['TCGA'][s].to_numpy()[isP]              # same-assay reference minus each pancreatic tumour
            for t in PT:
                p = d['pt_' + t][s][0]
                groups = [(k, hh, d['M_' + k][s].to_numpy()[HL[k] == hh]) for k in COH for hh in HIST] + [(k, 'all', d['M_' + k][s].to_numpy()) for k in COH] + [('TCGA pan-cancer', 'all', d['TCGA'][s].to_numpy())]
                for k, hh, v in groups:
                    a = np.array([pct(v, p - o) for o in off]); rows.append(dict(universe=u, set=s, table=t, cohort=k, histology=hh, n=len(v), patient=p, group_median=np.median(v), percentile=pct(v, p), ref_adjusted_percentile=pct(v, p - np.median(off)), ref_adjusted_lo=np.quantile(a, .05), ref_adjusted_hi=np.quantile(a, .95)))
    P = save(pd.DataFrame(rows), 'score_percentiles')
    save(pd.DataFrame([dict(universe=u, set=s, same_assay_reference=d['ref'][s][0], PAAD_median=np.median(d['TCGA'][s][isP]), n_PAAD=int(isP.sum()), percentile_in_PAAD=pct(d['TCGA'][s][isP], d['ref'][s][0]), assay_offset=d['ref'][s][0] - np.median(d['TCGA'][s][isP]), patient_minus_MESO_median=d['pt_salmon'][s][0] - np.median(d['TCGA'][s][isM])) for u, d in SC.items() for s in allsets]), 'same_assay_reference_scores')
    get = lambda s, k, hh='all', u='assay-robust', t='salmon', c='percentile': float(P[(P.universe == u) & (P.set == s) & (P.table == t) & (P.cohort == k) & (P.histology == hh)][c].iloc[0])

    # reproduce the December 5 rank score (ranks inside the 482-gene union) and carry it down the filter ladder
    rows = []
    for u, m in U.items():
        a, b = [gi[g] for g in pos if g in gi and m[gi[g]]], [gi[g] for g in neg if g in gi and m[gi[g]]]; f = lambda v: (lambda r: r[:, :len(a)].mean(1) - r[:, len(a):].mean(1))(rankdata(v[:, a + b], axis=1) / len(a + b))
        for t in PT:
            for k in COH:
                for hh in ['all'] + HIST: v = f(MX[k][HL[k] == hh] if hh != 'all' else MX[k]); rows.append(dict(universe=u, table=t, cohort=k, histology=hh, n=len(v), n_positive=len(a), n_negative=len(b), patient=f(PT[t])[0], median=np.median(v), percentile=pct(v, f(PT[t])[0])))
    old = save(pd.DataFrame(rows), 'tead_union_rank_ladder'); o_ = old[(old.universe == 'all genes') & (old.table == 'vendor') & (old.histology == 'all')].set_index('cohort').percentile
    S['reproduction_of_published_TEAD_percentiles'] = {'TCGA': [float(o_['TCGA']), 94.3], 'MESOMICS': [float(o_['MESOMICS']), 96.3]}
    for k, (a, b) in S['reproduction_of_published_TEAD_percentiles'].items(): assert abs(a - b) < 3, (k, a, b)

    # Wang22 and the four core targets as gene-wise z averages (the December 5 definition), off-panel library size
    rows = []
    for u, m in U.items():
        lg = lambda v: np.log2(v / v[:, m].sum(1, keepdims=True) * 1e6 + 1)
        for s, gg in [('Wang22', wang), ('Core4_targets', core)]:
            ix = [gi[g] for g in gg if g in gi and m[gi[g]]]
            for k in COH:
                X = lg(MX[k])[:, ix]; mu, sd = X.mean(0), X.std(0, ddof=1); z = ((X - mu) / sd).mean(1)
                for t in PT:
                    pz = (lg(PT[t])[0, ix] - mu) / sd
                    for hh in ['all'] + HIST: v = z if hh == 'all' else z[HL[k] == hh]; rows.append(dict(universe=u, set=s, table=t, genes_used=len(ix), cohort=k, histology=hh, n=len(v), patient_z=pz.mean(), percentile=pct(v, pz.mean()), per_gene_z=', '.join(f'{sh(genes[i])} {a:+.1f}' for i, a in zip(ix, pz))))
    ZW = save(pd.DataFrame(rows), 'wang22_core_zscores')

    # which half carries the TEAD deviation, and against what the halves move
    d = SC['assay-robust']; rows = []
    for k in COH:
        for hh in ['all'] + HIST:
            m = np.ones(len(HL[k]), bool) if hh == 'all' else HL[k] == hh; v = d['M_' + k][m]; q = d['pt_salmon'].iloc[0]; dp, dn = q.TEAD_positive_half - v.TEAD_positive_half.median(), q.TEAD_negative_half - v.TEAD_negative_half.median()
            rows.append(dict(cohort=k, histology=hh, n=int(m.sum()), positive_half_deviation=dp, negative_half_deviation=dn, score_deviation=dp - dn, share_from_low_negative_half=-dn / (dp - dn), group_median_positive=v.TEAD_positive_half.median(), group_median_negative=v.TEAD_negative_half.median()))
    HV = save(pd.DataFrame(rows), 'tead_halves')
    m = robust; ix = np.flatnonzero(m); f = lambda v: rankdata(v[:, m], axis=1) / m.sum(); pr, rr, me, pa = f(PT['salmon'])[0], f(REF)[0], np.mean([f(MX[k]).mean(0) for k in COH], 0), f(PAAD).mean(0); loc = {genes[i]: j for j, i in enumerate(ix)}
    save(pd.DataFrame([dict(gene=sh(g), half=hn, patient_rank=pr[loc[g]], mean_rank_three_cohorts=me[loc[g]], patient_deviation=pr[loc[g]] - me[loc[g]], same_assay_reference_deviation_vs_PAAD=rr[loc[g]] - pa[loc[g]]) for hn, gg in [('positive', pos), ('negative', neg)] for g in gg if g in loc]).sort_values(['half', 'patient_deviation']), 'tead_half_genes')

    # assay displacement in cohorts of known identity: sample score minus the median of the same TCGA type
    rows, per = [], {}
    for n, (v, md) in C.items():
        m = LOO.get(n, robust); sc = scoreall(v, m); tc = SC['assay-robust']['TCGA'] if n not in LOO else scoreall(T, m); keep = md.type.isin(CR.EXPECT).to_numpy()
        medt = {t: tc[np.isin(labels, CR.EXPECT[t] if t != 'GBM' else ['GBM', 'LGG'])] for t in md.type[keep].unique()}
        D = pd.DataFrame([sc.iloc[i] - medt[md.type[i]].median() for i in np.flatnonzero(keep)]); Q = pd.DataFrame([{s: pct(medt[md.type[i]][s].to_numpy(), sc[s][i]) for s in allsets} for i in np.flatnonzero(keep)]); per[n] = (sc, md)
        for s in allsets: rows.append(dict(cohort=n, set=s, n=len(D), median_displacement=D[s].median(), q05=D[s].quantile(.05), q95=D[s].quantile(.95), median_percentile_in_own_type=Q[s].median(), share_at_or_above_95th=(Q[s] >= 95).mean(), share_at_or_below_5th=(Q[s] <= 5).mean()))
        S.setdefault('calibration_hallmark_sets_extreme_per_sample', {})[n] = dict(n=len(Q), median=float(((Q[list(hall)] >= HI) | (Q[list(hall)] <= LO)).sum(1).median()))
    CAL = save(pd.DataFrame(rows), 'calibration_displacement')
    a, b = per['MET500 capture'], per['MET500 polyA']; j = a[1].reset_index().merge(b[1].reset_index(), on='donor'); df = a[0].iloc[j.index_x].to_numpy() - b[0].iloc[j.index_y].to_numpy()
    save(pd.DataFrame(dict(set=allsets, n_pairs=len(j), median_capture_minus_polyA=np.median(df, 0), q05=np.quantile(df, .05, 0), q95=np.quantile(df, .95, 0))), 'met500_paired_capture_effect')
    # brain admixture: GTEx tissue mixed into TCGA mesotheliomas in linear TPM (same Toil pipeline)
    rows = []
    for reg, fr in [('Brain - Cerebellum', .10), ('Brain - Spinal cord (cervical c-1)', .20)]:
        cand = [c for c in ts.detailed_category.unique() if c.lower() == reg.lower() or (('spinal' in reg.lower()) and 'spinal' in c.lower())]; assert len(cand) == 1, ts.detailed_category.unique()
        b = N.loc[ts.index[ts.detailed_category == cand[0]]].to_numpy().mean(0); dd = scoreall(OD.mix(MX['TCGA'], b, fr), robust) - d['M_TCGA']; rows += [dict(tissue=cand[0], fraction=fr, set=s, n=len(dd), median_displacement=dd[s].median()) for s in allsets]
    BR = save(pd.DataFrame(rows), 'brain_admixture_displacement'); print('scores', round(time.time() - t0), flush=True)

    # ================================================================ random-gene-set nulls
    expr = np.mean([np.log2(MX[k] + 1).mean(0) for k in COH], 0); NT, CS, CT, RT, KP = nulls(genes, U, panel, expr, np.median(list(shifts.values()), 0), sets, PT, REF, MX, {'TCGA': list(meta.index[isM]), **{k: list(ext[f'{k} (MESO)'].index) for k in COH[1:]}}, PAAD, SC, save, S)
    print(json.dumps(S['null_test'], indent=1), round(time.time() - t0), flush=True)

    # ================================================================ single genes
    # x = log2(TPM+0.5) minus a sample-and-class factor (median log-ratio to the TCGA median over expressed genes of that class).
    # Off-panel genes use the off-panel factor. Panel genes use the panel factor: "how high for a boosted gene", never a raw level.
    lgt = np.log2(refmed + .5); cls = {True: panel & (refmed > 1), False: robust & (refmed > 1)}
    def norm(v): l = np.log2(v + .5); f = {c: np.median(l[:, w] - lgt[w], 1, keepdims=True) for c, w in cls.items()}; return np.where(panel, l - f[True], l - f[False]), f
    XT, _ = norm(T); XM = {k: norm(v)[0] for k, v in MX.items()}; XP = {t: norm(v) for t, v in PT.items()}; XR, fr = norm(REF)
    S['median_log2_class_factor'] = {n: dict(panel=float(f[True][0, 0]), off_panel=float(f[False][0, 0])) for n, f in [('patient, Salmon', XP['salmon'][1]), ('patient, vendor', XP['vendor'][1]), ('same-assay reference', fr)]}
    ctx = pd.read_csv(OD.track(ROOT / 'notes/caris-report-extracted.txt'), sep='\0', header=None, engine='python')[0].astype(str); i0 = ctx.index[ctx.str.strip() == 'Gene Expression'][0]; i1 = ctx.index[ctx.str.startswith('Gene Expression of Selected Genes')][0]
    vend = {m.group(1): int(m.group(2)) for l in ctx[i0:i1] if (m := re.match(r'^([A-Z][A-Z0-9]+) (\d{1,3})(?:PATIENT.*)?$', l.strip()))}; S['vendor_percentiles_parsed'] = len(vend)
    def gene_rows(g, group):
        if g not in gi: return []
        i = gi[g]; pan = bool(panel[i]); flags = [n for n, w in [('on panel', panel[i]), ('capture-shifted', fl.capture_shifted.iloc[i]), ('short', fl.short_exon_union.iloc[i]), ('silent in TCGA', fl.silent_in_TCGA.iloc[i])] if w]; off = XR[0, i] - XT[isP, i]; out = []
        for k, hh, v in [(k, 'all', XM[k][:, i]) for k in COH] + [(k, hh, XM[k][HL[k] == hh, i]) for k in COH for hh in HIST] + [('TCGA pan-cancer', 'all', XT[:, i])]:
            x = XP['salmon'][0][0, i]; a = [pct(v, x - o) for o in off]
            out.append(dict(group=group, gene=sh(g), on_panel=pan, assay_robust=bool(robust[i]), flags='; '.join(flags), cohort=k, histology=hh, n=len(v), patient_TPM_salmon=PT['salmon'][0, i], patient_TPM_vendor=PT['vendor'][0, i], same_assay_reference_TPM=REF[0, i], normalised_log2=x, group_median_log2=np.median(v), percentile=pct(v, x), percentile_vendor_table=pct(v, XP['vendor'][0][0, i]),
                            reference_percentile_in_PAAD=pct(XT[isP, i], XR[0, i]), ref_adjusted_percentile=pct(v, x - np.median(off)), ref_adjusted_lo=np.quantile(a, .05), ref_adjusted_hi=np.quantile(a, .95), vendor_report_percentile_in_cancer_type=vend.get(sh(g), np.nan)))
        return out
    GT = save(pd.DataFrame(sum([gene_rows(g, k) for k, gg in GENES.items() for g in gg], [])), 'gene_percentiles'); miss = sorted({g for v in GENES.values() for g in v} - gs); S['genes_not_available'] = miss
    ga = lambda g, k, c='percentile', hh='all': float(GT[(GT.gene == g) & (GT.cohort == k) & (GT.histology == hh)][c].iloc[0])

    q = np.array([(XM[k][:, robust] < XP['salmon'][0][0, robust]).mean(0) + .5 * (XM[k][:, robust] == XP['salmon'][0][0, robust]).mean(0) for k in COH]) * 100
    S['share_of_assay_robust_genes_at_the_edge_in_all_three_cohorts'] = dict(n=int(robust.sum()), at_or_above_95=float((q >= 95).all(0).mean()), at_or_below_5=float((q <= 5).all(0).mean()))

    # published expression ratios, sourced and verified; each is a two-gene ratio so a uniform assay factor cancels
    RATIOS = {'CLNS1A / RIOK1': ('CLNS1A', 'RIOK1', 'high ratio went with PRMT5-inhibitor (EPZ015666) sensitivity across 18 cell lines; Braun 2017 PMC5929990'),
              'FPGS / TYMS': ('FPGS', 'TYMS', 'high ratio went with longer overall survival on pemetrexed, 56 mesotheliomas by qPCR; Mairinger 2017 PMC5514925. A 85-patient protein study found no predictive value (Lustgarten 2013 PMC3601580)'),
              'SLC19A1 / TYMS': ('SLC19A1', 'TYMS', 'same study and caveat as FPGS / TYMS')}
    rows = []
    for nm, (a, b, src) in RATIOS.items():
        i, j = gi[a], gi[b]; ra = lambda v: np.log2((v[:, i] + .5) / (v[:, j] + .5)); ref_off = ra(REF)[0] - ra(PAAD)
        for k in COH + ['TCGA pan-cancer']:
            v = ra(MX[k] if k in MX else T)
            for t in PT: x = ra(PT[t])[0]; q = [pct(v, x - o) for o in ref_off]; rows.append(dict(ratio=nm, numerator_on_panel=bool(panel[i]), denominator_on_panel=bool(panel[j]), cohort=k, n=len(v), table=t, patient_log2_ratio=x, cohort_median=np.median(v), percentile=pct(v, x), same_assay_reference_log2_ratio=ra(REF)[0], PAAD_median=np.median(ra(PAAD)), reference_percentile_in_PAAD=pct(ra(PAAD), ra(REF)[0]), ref_adjusted_percentile=pct(v, x - np.median(ref_off)), ref_adjusted_lo=np.quantile(q, .05), ref_adjusted_hi=np.quantile(q, .95), published_direction=src))
    CLR = save(pd.DataFrame(rows), 'published_ratio_biomarkers'); ratio = lambda nm, k, c='percentile': float(CLR[(CLR.ratio == nm) & (CLR.cohort == k) & (CLR.table == 'salmon')][c].iloc[0])

    # ================================================================ MTAP and the 9p neighbourhood
    gp = O / 'chr9p_genes_hg19.tsv'
    if not gp.exists():
        import requests
        r = requests.get('https://api.genome.ucsc.edu/getData/track?genome=hg19;track=ncbiRefSeqCurated;chrom=chr9;start=0;end=47300000', timeout=120, headers={'User-Agent': 'python-requests'}); r.raise_for_status(); q = pd.DataFrame(r.json()['ncbiRefSeqCurated'])
        q.groupby('name2').agg(start=('txStart', 'min'), end=('txEnd', 'max')).reset_index().rename(columns={'name2': 'gene'}).sort_values('start').to_csv(gp, sep='\t', index=False)
    nb = pd.read_csv(OD.track(gp), sep='\t'); nb['gene'] = [bysym(g) or g for g in nb.gene]; nb = nb[nb.gene.isin(gs) & (nb.end - nb.start < 3e6)].drop_duplicates('gene'); nb = nb[(nb.end > 15e6) & (nb.start < 36e6)]
    seg = []
    with tarfile.open(OD.track(R / 'loh/ascat_segments.tar.gz')) as tf:
        for f in tf:
            if f.isfile(): seg += [l.split('\t') for l in tf.extractfile(f).read().decode().splitlines()[1:] if l.split('\t')[1] == '9']
    seg = pd.DataFrame(seg, columns=['donor', 'chr', 's', 'e', 'maj', 'min']); seg['donor'] = seg.donor.str.strip('"').str[:12]; seg[['s', 'e', 'cn']] = np.c_[seg[['s', 'e']].astype(float), seg.maj.astype(int) + seg['min'].astype(int)]
    don = pd.Index(meta.index.str[:12]); has = np.asarray(don.isin(seg.donor))
    def state(a, b):                                                         # copy number of the segment holding the gene midpoint
        q = seg[(seg.s <= (a + b) / 2) & (seg.e >= (a + b) / 2)].drop_duplicates('donor').set_index('donor').cn; return q.reindex(don).to_numpy(float)
    g_ = nb.set_index('gene'); cnM = state(g_.start['MTAP'], g_.end['MTAP']); S['n_TCGA_expression_with_ASCAT'] = int(has.sum())
    save(pd.DataFrame(dict(sample=meta.index, project=labels, MTAP_total_copies=cnM, MTAP_TPM=T[:, gi['MTAP']])), 'tcga_mtap_calls'); hd = cnM == 0; kept = cnM >= 1; iM = gi['MTAP']
    rows = []
    for sc_, w in [('TCGA MESO', isM), ('TCGA pan-cancer', np.ones(len(labels), bool))]:
        for t in PT:
            x = XP[t][0][0, iM]; off = XR[0, iM] - XT[isP, iM]; a, b = XT[w & hd, iM], XT[w & kept, iM]; adj = x - np.median(off)
            rows.append(dict(scope=sc_, table=t, n_deleted=len(a), n_retained=len(b), median_TPM_deleted=np.median(T[w & hd, iM]), median_TPM_retained=np.median(T[w & kept, iM]), AUC_retained_over_deleted=mannwhitneyu(b, a).statistic / len(a) / len(b), patient_TPM=PT[t][0, iM], raw_TPM_percentile_in_deleted=pct(T[w & hd, iM], PT[t][0, iM]), raw_TPM_percentile_in_retained=pct(T[w & kept, iM], PT[t][0, iM]),
                             panel_relative_percentile_in_deleted=pct(a, x), panel_relative_percentile_in_retained=pct(b, x), ref_adjusted_percentile_in_deleted=pct(a, adj), ref_adjusted_percentile_in_retained=pct(b, adj), ref_adjusted_lo_in_retained=np.quantile([pct(b, x - o) for o in off], .05), ref_adjusted_hi_in_retained=np.quantile([pct(b, x - o) for o in off], .95)))
    MT = save(pd.DataFrame(rows), 'mtap_vs_tcga_deletion')
    pp = np.flatnonzero(panel & (refmed > 1)); dr = np.log2(PT['salmon'][0, pp] + .5) - np.log2(REF[0, pp] + .5); xM = np.log2(PT['salmon'][0, iM] + .5) - np.log2(REF[0, iM] + .5); expd = np.median(XT[isM][:, pp], 0) - np.median(XT[isP][:, pp], 0); jM = list(pp).index(iM)
    S['MTAP_same_assay'] = dict(patient_TPM=float(PT['salmon'][0, iM]), patient_TPM_vendor=float(PT['vendor'][0, iM]), reference_TPM=float(REF[0, iM]), fold_patient_over_reference=float(2 ** xM), median_fold_other_panel_genes=float(2 ** np.median(np.delete(dr, jM))), n_panel_genes=len(pp), percentile_among_panel_genes=pct(dr, xM), percentile_after_removing_TCGA_MESO_vs_PAAD_difference=pct(dr - expd, (dr - expd)[jM]))
    save(pd.DataFrame(dict(gene=genes[pp], log2_patient_over_reference=dr, log2_TCGA_MESO_over_PAAD=expd, difference=dr - expd)).sort_values('difference'), 'panel_gene_ratio_two_caris_patients')
    rows = []
    for g, a, b in zip(nb.gene, nb.start, nb.end):
        i = gi[g]; cn = state(a, b); w = isM & (cn == 0); u = isM & (cn >= 1); wp, up = (cn == 0) & ~np.isin(labels, ['LAML']), (cn >= 1) & ~np.isin(labels, ['LAML']); expm = np.median(MX['TCGA'][:, i]) ; off = np.median(XR[0, i] - XT[isP, i]); base = XP['salmon'][0][0, i] - off
        rows.append(dict(gene=sh(g), start_hg19=a, end_hg19=b, inside_patient_deletion=DEL9P[0] <= (a + b) / 2 <= DEL9P[1], on_panel=bool(panel[i]), assay_robust=bool(robust[i]), informative=bool(np.median(T[isM & kept, i]) >= 2), TCGA_MESO_median_TPM=expm, patient_TPM_salmon=PT['salmon'][0, i], patient_TPM_vendor=PT['vendor'][0, i], same_assay_reference_TPM=REF[0, i], n_TCGA_MESO_deleted=int(w.sum()), n_TCGA_MESO_retained=int(u.sum()),
                         log2_deleted_vs_retained_MESO=np.median(XT[w, i]) - np.median(XT[u, i]) if w.sum() >= 5 else np.nan, n_pan_deleted=int(wp.sum()), log2_deleted_vs_retained_pan=np.mean([np.median(XT[wp & (labels == c), i]) - np.median(XT[up & (labels == c), i]) for c in projects if (wp & (labels == c)).sum() >= 5]) if any((wp & (labels == c)).sum() >= 5 for c in projects) else np.nan,
                         patient_vs_retained_MESO_log2=XP['salmon'][0][0, i] - np.median(XT[isM & kept, i]), patient_vs_retained_MESO_log2_ref_adjusted=base - np.median(XT[isM & kept, i]), percentile_in_retained_MESO=pct(XT[isM & kept, i], XP['salmon'][0][0, i]), percentile_in_deleted_MESO=pct(XT[isM & hd, i], XP['salmon'][0][0, i])))
    NB = save(pd.DataFrame(rows).sort_values('start_hg19'), 'chr9p_neighbourhood'); q = NB[NB.informative]
    S['chr9p'] = {('inside' if a else 'flank'): dict(n_informative=len(v), genes=', '.join(v.gene), median_log2_vs_retained=float(v.patient_vs_retained_MESO_log2.median()), median_log2_vs_retained_ref_adjusted=float(v.patient_vs_retained_MESO_log2_ref_adjusted.median())) for a, v in q.groupby('inside_patient_deletion')}
    a, b = q[q.inside_patient_deletion], q[~q.inside_patient_deletion]; S['chr9p']['one_sided_MWU_p_inside_lower'] = float(mannwhitneyu(a.patient_vs_retained_MESO_log2, b.patient_vs_retained_MESO_log2, alternative='less').pvalue); S['chr9p']['one_sided_MWU_p_inside_lower_ref_adjusted'] = float(mannwhitneyu(a.patient_vs_retained_MESO_log2_ref_adjusted, b.patient_vs_retained_MESO_log2_ref_adjusted, alternative='less').pvalue)
    print('9p', json.dumps(S['chr9p'], indent=1), json.dumps(S['MTAP_same_assay']), MT.T.to_string(), round(time.time() - t0), flush=True)

    # ================================================================ Hallmark scan
    maxcal = CAL[~CAL.cohort.str.contains('polyA')].groupby('set').median_displacement.agg(['min', 'max']); rows = []
    for s in hall:
        r = dict(set=s); p = {c: [get(s, k, u=u, t=t, c=cc) for k in COH] for c, (u, t, cc) in {'primary': ('assay-robust', 'salmon', 'percentile'), 'vendor': ('assay-robust', 'vendor', 'percentile'), 'strict': ('strict (level 5, panel removed)', 'salmon', 'percentile'), 'refadj': ('assay-robust', 'salmon', 'ref_adjusted_percentile')}.items()}
        for k, v in zip(COH, p['primary']): r[f'pct_{k}'] = v
        for k in COH:
            for hh in HIST: r[f'pct_{k}_{hh}'] = get(s, k, hh)
        r['pct_TCGA_pan_cancer'] = get(s, 'TCGA pan-cancer')
        for k, v in zip(COH, p['refadj']): r[f'ref_adjusted_pct_{k}'] = v
        side = 1 if min(p['primary']) >= HI else -1 if max(p['primary']) <= LO else 0; still = lambda v: min(v) >= HI2 if side > 0 else max(v) <= LO2
        dev = [d['pt_salmon'][s][0] - d['M_' + k][s].median() for k in COH]; small = min(dev, key=abs); br = BR[BR.set == s].median_displacement; w = maxcal.loc[s]
        r.update(min_deviation=small, reference_percentile_in_PAAD=pct(d['TCGA'][s][isP], d['ref'][s][0]), assay_offset=d['ref'][s][0] - np.median(d['TCGA'][s][isP]), calibration_min=w['min'], calibration_max=w['max'], brain_max_abs_displacement=br.abs().max(), extreme={1: 'high', -1: 'low', 0: ''}[side])
        if side: r.update(ok_vendor=still(p['vendor']), ok_strict=still(p['strict']), ok_ref_adjusted=still(p['refadj']), ok_beyond_calibration=bool(small > max(w['max'], 0) if side > 0 else small < min(w['min'], 0)), ok_beyond_brain=bool(small > br.max() if side > 0 else small < br.min())); r['survives'] = all(r[c] for c in r if c.startswith('ok_'))
        rows.append(r)
    HS = pd.DataFrame(rows); HS['survives'] = HS.survives.fillna(False).astype(bool); save(HS, 'hallmark_scan')
    A, B = SC['all genes']['TCGA'], d['TCGA']; cm = pd.DataFrame({c: B[labels == c].median() for c in projects}).loc[list(hall)]; cu = pd.DataFrame({c: A[labels == c].median() for c in projects}).loc[list(hall)]; rows = []
    for s in hall: top = cm.loc[s].sort_values(ascending=False).index[:3]; tu = cu.loc[s].sort_values(ascending=False).index[:3]; rows.append(dict(set=s, n=len(labels), spearman_filtered_vs_all_genes=spearmanr(A[s], B[s])[0], spearman_within_MESO=spearmanr(A[s][isM], B[s][isM])[0], top3_filtered=', '.join(top), top3_all_genes=', '.join(tu), expected=', '.join(KNOWN.get(s, [])), expected_in_top3=any(x in top for x in KNOWN[s]) if s in KNOWN else ''))
    HC_ = save(pd.DataFrame(rows), 'hallmark_tcga_control'); S['hallmark_control'] = dict(median_spearman=float(HC_.spearman_filtered_vs_all_genes.median()), min_spearman=float(HC_.spearman_filtered_vs_all_genes.min()), expected_leaders_recovered=f"{sum(HC_.expected_in_top3 == True)} of {len(KNOWN)}")
    # how often do real mesotheliomas trip the primary rule against the other two cohorts?
    rows = []
    for k in COH:
        oth = [c for c in COH if c != k]; x = np.stack([np.array([[pct(d['M_' + c][s].to_numpy(), z) for z in d['M_' + k][s]] for s in hall]) for c in oth]); e = ((x >= HI).all(0) | (x <= LO).all(0)).sum(0); pe = sum((get(s, oth[0]) >= HI and get(s, oth[1]) >= HI) or (get(s, oth[0]) <= LO and get(s, oth[1]) <= LO) for s in hall)
        rows.append(dict(cohort_scored=k, against=' and '.join(oth), n=len(e), median_extreme_sets=np.median(e), q95_extreme_sets=np.quantile(e, .95), max_extreme_sets=e.max(), patient_extreme_sets=pe, share_of_tumours_at_or_above_patient=np.mean(e >= pe)))
    save(pd.DataFrame(rows), 'hallmark_false_extreme_control'); print(pd.DataFrame(rows).to_string())
    print(HS[HS.extreme != ''][['set', 'pct_TCGA', 'pct_MESOMICS', 'pct_GSE327166', 'pct_TCGA_pan_cancer', 'extreme', 'reference_percentile_in_PAAD', 'ok_vendor', 'ok_strict', 'ok_ref_adjusted', 'ok_beyond_calibration', 'ok_beyond_brain', 'survives']].to_string()); print(HC_.to_string(), flush=True)

    S['hallmark'] = dict(extreme_in_all_three=HS[HS.extreme != ''].set.tolist(), surviving=HS[HS.survives].set.tolist())
    evidence(S, get, ga, ratio, MT, NB, HS, save)
    figures(SC, d, HL, GT, NB, HS, CAL, HV, get, NT, CT, RT, KP)
    (O / 'summary.json').write_text(json.dumps(S, indent=2, default=float)); rel = lambda p: str(Path(p).relative_to(ROOT))
    (O / 'manifest.json').write_text(json.dumps(dict(script=rel(__file__), command='.venv/bin/python analysis/drug_pathways.py', seed=SEED, versions=dict(python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__), network='UCSC hg19 ncbiRefSeqCurated for chr9p, once, cached; no patient data sent',
        same_assay_reference='https://github.com/popvax/yash (case TN25-112103), Salmon GENCODE v23; local analysis only, no redistribution', inputs={rel(p): OD.sha(p) for p in OD.INPUTS}, outputs={rel(p): OD.sha(p) for p in sorted(O.iterdir()) if p.name != 'manifest.json'}), indent=2)); print('done', round(time.time() - t0), 's')


def evidence(S, get, ga, ratio, MT, NB, HS, save):
    """One row per drug class. Grades are assigned by the rules written in the note, not by a formula."""
    r3 = lambda f: ' / '.join(f'{f(k):.0f}' for k in COH); np3 = lambda s: ' / '.join(f'{S["null_test"][s]["joint_p"][n]:.2g}' for n in list(NULLS)[:3]); rna_grade = lambda s: 'moderate' if S['null_test'][s]['distinguishable'] else 'weak'
    fold = lambda g: ga(g, 'TCGA', 'patient_TPM_salmon') / ga(g, 'TCGA', 'same_assay_reference_TPM')
    m = MT[(MT.scope == 'TCGA MESO') & (MT.table == 'salmon')].iloc[0]; q = NB[NB.informative]; ins, fla = q[q.inside_patient_deletion], q[~q.inside_patient_deletion]
    rows = [
        dict(drug_or_class='TEAD palmitoylation inhibitors (VT3989 NCT04665206, ISM6331 NCT06566079)', target='TEAD1-4 / YAP-TAZ output', readout='Calvet 482-effector rank score, Wang22, four core targets',
             dna_evidence='BAP1 p.R57fs on 3p loss, LATS1 p.N127fs on 6q loss (both with no intact copy); LATS2 p.G960R on monosomy 13, effect unknown; NF2 unaltered by exome and array',
             rna_evidence_robust=f'TEAD score percentile {r3(lambda k: get("TEAD_score", k))} (pan-cancer {get("TEAD_score", "TCGA pan-cancer"):.0f}); positive half {r3(lambda k: get("TEAD_positive_half", k))}, negative half {r3(lambda k: get("TEAD_negative_half", k))}; core targets split: ANKRD1 high, CCN1/CCN2 not raised',
             concordance=f'high in all three cohorts and every gene universe; not high against sarcomatoid tumours in TCGA (50th, n=2) or MESOMICS (69th, n=13). RANDOM-SET TEST: joint p {np3("TEAD_score")} (size / expression / expression+shift matched, {NDRAW:,} draws), so not distinguishable from an arbitrary gene set; positive half alone {np3("TEAD_positive_half")}, negative half {np3("TEAD_negative_half")}', assay_risk='high for the percentile itself: the patient lands beyond the 95th or 5th percentile for about 4 in 10 random gene sets, against about 1 in 10 for ordinary mesotheliomas. The checks for a directional push (reference patient at the 12th percentile of pancreatic tumours, calibration medians within 0.03, paired MET500 0.00) do not cover this',
             grade=rna_grade('TEAD_score'), reason='LATS1 and BAP1 lesions are a DNA rationale, but NF2 is unaltered and the high RNA score is not distinguishable from random gene sets, so this RNA does not establish raised TEAD output (nor exclude it)'),
        dict(drug_or_class='MTA-cooperative PRMT5 inhibitors (TNG462 NCT05732831, BAY 3713372 NCT06914128, MRTX1719 NCT05245500)', target='PRMT5-MTA complex, exploited by MTAP deletion', readout='MTAP RNA against a same-assay reference and against MTAP-deleted and MTAP-retained TCGA tumours; 9p21 neighbourhood as a deletion cross-check',
             dna_evidence='CDKN2A/CDKN2B/MTAP 8 Mb deep deletion at 9p21 on two assays; MTAP and p16 protein loss by IHC on a later node biopsy',
             rna_evidence_robust=f'MTAP {m.patient_TPM:.1f} TPM on a boosted panel gene; {1 / S["MTAP_same_assay"]["fold_patient_over_reference"]:.0f}x below the same-assay reference while the other {S["MTAP_same_assay"]["n_panel_genes"] - 1} expressed panel genes sit at {S["MTAP_same_assay"]["median_fold_other_panel_genes"]:.2f}x (MTAP is in the bottom {S["MTAP_same_assay"]["percentile_among_panel_genes"]:.1f}% of them); percentile {m.panel_relative_percentile_in_retained:.0f} among {int(m.n_retained)} MTAP-retained TCGA mesotheliomas and {m.panel_relative_percentile_in_deleted:.0f} among {int(m.n_deleted)} MTAP-deleted; the {len(ins)} informative genes inside the deleted segment sit {ins.patient_vs_retained_MESO_log2_ref_adjusted.median():.1f} log2 below retained mesotheliomas against {fla.patient_vs_retained_MESO_log2_ref_adjusted.median():+.1f} for {len(fla)} flanking genes',
             concordance='MTAP low against the same-assay reference and against retained tumours, on both patient tables; the positional contrast is one-sided p={:.0e} (0.04 without the reference adjustment), with two of the nine inside genes (KLHL9, C9orf72) not clearly low and some flanking genes low too. Against it: the only published expression correlate of PRMT5-inhibitor sensitivity that could be sourced and verified, the CLNS1A/RIOK1 ratio (Braun 2017), is low in this tumour (percentile {:.0f} / {:.0f} / {:.0f}), the direction reported with resistance - but the same-assay reference patient has an equally low ratio (0th percentile of pancreatic tumours), so that readout is assay-confounded and should not be used either way. PRMT5 itself is high (percentile {:.0f} to {:.0f}), MAT2A mid, WDR77 low.'.format(
                 S['chr9p']['one_sided_MWU_p_inside_lower_ref_adjusted'], *[ratio('CLNS1A / RIOK1', k) for k in COH], min(ga('PRMT5', k) for k in COH), max(ga('PRMT5', k) for k in COH)),
             assay_risk='low for MTAP itself, because the comparison is a second patient on the same assay and a positional contrast inside one sample',
             grade='strong', reason='the DNA biomarker the trials require is documented twice, protein loss is reported, and MTAP RNA is low on the same-assay and positional comparisons; the grade rests on the DNA and protein, not the RNA'),
        dict(drug_or_class='TNG456 with abemaciclib (NCT06810544)', target='PRMT5 plus CDK4/6', readout='CDK4, CDK6, cyclin D, RB1, E2F1',
             dna_evidence='same 9p21 deletion removes CDKN2A (p16), which releases CDK4/6; CCND1 copy-neutral; RB1 has lost one copy (monosomy 13), no RB1 mutation reported',
             rna_evidence_robust='CDK4, CDK6, CCND1 and RB1 are all panel genes, so their levels are not comparable with public cohorts; read against the same-assay reference, CDK4 is {:.1f}x and CDK6 {:.1f}x above it while RB1 is {:.1f}x below; off-panel E2F1 is at percentile {:.0f} / {:.0f} / {:.0f}'.format(*[fold(g) for g in ['CDK4','CDK6']], 1 / fold('RB1'), *[ga('E2F1', k) for k in COH]),
             concordance=f'mixed: E2F1 is mid to low, but the Hallmark E2F-target and G2M sets are high ({r3(lambda k: get("E2F_TARGETS", k))} and {r3(lambda k: get("G2M_CHECKPOINT", k))}; not tested against random sets). The vendor report, on its own same-assay cohort, puts CCND1 at the 99th percentile and RB1 at the 12th', assay_risk='high: every informative gene in this axis except E2F1 is on the boosted panel',
             grade='weak', reason='p16 loss is a real DNA rationale, but our public-cohort comparison cannot read the panel genes, and the off-panel proliferation readouts disagree'),
        dict(drug_or_class='Pemetrexed (current regimen)', target='TYMS, DHFR, GARFT', readout='folate pathway genes and the two published ratios',
             dna_evidence=f'MTAP deletion has been linked to antifolate sensitivity in 9p21-loss urothelial cancer (Alhalabi 2022 PMC8980015, 7 and 14 patients); no mesothelioma evidence',
             rna_evidence_robust=f'TYMS high ({r3(lambda k: ga("TYMS", k))}), FPGS low ({r3(lambda k: ga("FPGS", k))}), GART high ({r3(lambda k: ga("GART", k))}), SLC19A1 {r3(lambda k: ga("SLC19A1", k))}, SLC46A1 {r3(lambda k: ga("SLC46A1", k))}; FPGS/TYMS ratio at percentile {r3(lambda k: ratio("FPGS / TYMS", k))} and SLC19A1/TYMS at {r3(lambda k: ratio("SLC19A1 / TYMS", k))}',
             concordance='the FPGS/TYMS direction is the unfavourable one in all three cohorts and pan-cancer', assay_risk='low to moderate: these genes are off-panel, and the same-assay reference patient sits at the 98th percentile of pancreatic tumours for FPGS/TYMS, so the patient\'s low ratio is not produced by the assay',
             grade='weak', reason='FPGS/TYMS points the unfavourable way, but the published studies conflict, the ratio was added after TYMS and FPGS had been seen, and these percentiles were not tested against random genes, so this neither supports nor argues against the regimen'),
        dict(drug_or_class='Platinum (current regimen)', target='DNA crosslink repair', readout='ERCC1, SLFN11, HR context',
             dna_evidence='BAP1 truncating with 3p loss; genome-wide LOH 82%; TMB 3/Mb, MSS; no BRCA1/2 alteration reported',
             rna_evidence_robust=f'ERCC1 and BRCA1/2 are panel genes; off-panel SLFN11 at percentile {r3(lambda k: ga("SLFN11", k))}, and it is one of the capture-shifted genes',
             concordance='SLFN11 mid-range to low across cohorts; vendor reported its own percentile as 83 in mesothelioma', assay_risk='high: ERCC1 on panel, SLFN11 capture-shifted, vendor and Salmon percentiles disagree',
             grade='uninformative', reason='no platinum biomarker here is both off-panel and assay-stable'),
        dict(drug_or_class='Pembrolizumab (current regimen)', target='PD-1 / PD-L1 axis', readout='18-gene tumour inflammation signature, T-cell and antigen-presentation genes',
             dna_evidence='TMB 3/Mb (low), MSS, PD-L1 TPS 3% by 22C3, HLA-A LOH not detected by the vendor; 6p gained and 15q copy-neutral LOH, so B2M is on an LOH arm',
             rna_evidence_robust=f'TIS18 at percentile {r3(lambda k: get("TIS18_unweighted", k))}; CD8A {r3(lambda k: ga("CD8A", k))}, PRF1 {r3(lambda k: ga("PRF1", k))}, CXCL9 {r3(lambda k: ga("CXCL9", k))}, B2M {r3(lambda k: ga("B2M", k))} (on panel), HLA-A {r3(lambda k: ga("HLA-A", k))}, TAP1 {r3(lambda k: ga("TAP1", k))}',
             concordance=f'bottom few percent in all three cohorts; 8th-17th after the same-assay adjustment, with 5-95% ranges reaching the 54th-70th. RANDOM-SET TEST: joint p {np3("TIS18_unweighted")} (size / expression / expression+shift matched, {NDRAW:,} draws), so not distinguishable from an arbitrary gene set', assay_risk='high for the percentile itself, for the same reason as TEAD; calibration cohorts also sit low (median percentile 18-49 in their own tumour types)',
             grade=rna_grade('TIS18_unweighted'), reason='the low signature agrees with PD-L1 TPS 3% and TMB 3/Mb, but it is not distinguishable from random gene sets, so the RNA adds little to those clinical measurements'),
        dict(drug_or_class='Broad pathway scan', target='50 Hallmark sets', readout='rank score on assay-robust genes',
             dna_evidence='not applicable', rna_evidence_robust=f'extreme in all three cohorts: {", ".join(s.lower().replace("_", " ") for s in HS[HS.extreme != ""].set)}; only {", ".join(s.lower().replace("_", " ") for s in HS[HS.survives].set) or "none"} survives every assay and admixture check',
             concordance='13-16 of 50 sets are extreme against each pair of cohorts; 9% of TCGA and 19% of MESOMICS mesotheliomas trip the same rule as often', assay_risk='high: the same-assay reference is itself extreme for several sets',
             grade='weak', reason='one set of 50 survives by a small margin; how often that happens by chance was not tested, and random gene sets are often extreme in this sample, so the scan gives no dependable second target')]
    ev = save(pd.DataFrame(rows), 'evidence_table')
    (O / 'evidence_table.md').write_text('| ' + ' | '.join(ev.columns) + ' |\n|' + '---|' * len(ev.columns) + '\n' + '\n'.join('| ' + ' | '.join(str(x).replace('|', '/') for x in r) + ' |' for r in ev.itertuples(index=False)) + '\n')
    print(ev[['drug_or_class', 'grade', 'reason']].to_string(), flush=True); S['grades'] = dict(zip(ev.drug_or_class, ev.grade))


INK, MUT, GR = '#1f1f1f', '#666666', '#e4e4e4'
BL, OR, AQ, YE, RD, VI = '#257de0', '#f47230', '#00b894', '#f2a600', '#ec4647', '#6a4ce2'


def figures(SC, d, HL, GT, NB, HS, CAL, HV, get, NT, CT, RT, KP):
    import matplotlib, textwrap; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 9.5, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': MUT, 'axes.titlesize': 10.5, 'axes.titlelocation': 'left', 'axes.titlecolor': INK, 'legend.frameon': False, 'text.color': INK, 'figure.facecolor': 'white'})
    def end(f, n, cap, lines=None):
        w = textwrap.fill(' '.join(cap.split()), int(f.get_size_inches()[0] * 15)); f.subplots_adjust(bottom=max(f.subplotpars.bottom, .035 + .018 * w.count('\n')))
        f.text(.006, .008, w, fontsize=8, color=MUT, va='bottom'); f.savefig(O / n, dpi=170); plt.close(f)
    rg = np.random.default_rng(SEED); HC = {'Epithelioid': BL, 'Biphasic': YE, 'Sarcomatoid': RD, 'Not specified': '#9c9c9c'}

    # 1. the two halves of the TEAD score, by cohort and histology
    f, ax = plt.subplots(1, 3, figsize=(16.5, 6.6), gridspec_kw={'width_ratios': [1.35, 1.35, 1]})
    for a, s, t in zip(ax, ['TEAD_positive_half', 'TEAD_negative_half', 'TEAD_score'], ['A. Positive effectors (160 genes): patient high', 'B. Negative effectors (155 genes): patient low', 'C. Score = A minus B']):
        i = 0; tk = []; v_all = [d['M_' + k][s].to_numpy() for k in COH] + [np.array([d['pt_salmon'][s][0], d['ref'][s][0]])]
        lo, hi = min(v.min() for v in v_all), max(v.max() for v in v_all); a.set_ylim(lo - (hi - lo) * .07, hi + (hi - lo) * .17)
        for k in COH:
            for hh in HIST:
                v = d['M_' + k][s].to_numpy()[HL[k] == hh]
                if not len(v): continue
                a.scatter(i + rg.uniform(-.26, .26, len(v)), v, s=16, color=HC[hh], alpha=.75, lw=0); a.plot([i - .34, i + .34], [np.median(v)] * 2, color=INK, lw=1.8); tk.append((i, f'{hh[:4]}.\nn={len(v)}')); i += 1
            a.text(i - 1.5, a.get_ylim()[1], k, ha='center', va='top', fontsize=9.5, color=INK); i += .7
        a.set_xlim(-.7, i - .3)
        p = d['pt_salmon'][s][0]; a.axhline(p, color=INK, ls='--', lw=1.5); a.annotate('patient', (i - .35, p), xytext=(-2, 3), textcoords='offset points', ha='right', fontweight='bold', fontsize=9)
        a.axhline(d['ref'][s][0], color=VI, ls=':', lw=1.6); a.annotate('same-assay reference (pancreatic, n=1)', (i - .35, d['ref'][s][0]), xytext=(-2, 4), textcoords='offset points', ha='right', color=VI, fontsize=8)
        a.set_xticks([x for x, _ in tk], [l for _, l in tk], fontsize=7.5); a.set_title(t, pad=10); a.grid(axis='y', color=GR); a.set_axisbelow(True); a.set_ylabel('mean within-sample rank' if a is not ax[2] else 'score')
    for hh, c in list(HC.items())[:3]: ax[0].scatter([], [], color=c, label=hh)
    ax[0].legend(fontsize=8.5, loc='upper center', bbox_to_anchor=(.5, -.09), ncol=3)
    f.tight_layout(rect=(0, .1, 1, 1))
    end(f, 'fig1_tead_halves.png', 'Assay-robust genes (panel, short, TCGA-silent and capture-shifted genes removed). Dashed line: patient, Salmon re-quantification. Dotted: a second patient of a different cancer on the same Caris assay. '
        'The low negative half supplies 25-44% of the patient deviation at whole-cohort level and 18-57% within histology groups (57% is the 2-tumour TCGA group; results/drug-pathways/tead_halves.tsv). The random-gene-set test (fig5) does not separate this score from arbitrary gene sets. Pathway activity inferred from RNA is not protein activity and not drug sensitivity.')

    # 2. the 9p neighbourhood
    q = NB[NB.informative].copy(); f, ax = plt.subplots(2, 1, figsize=(15, 8.4), sharex=True, gridspec_kw={'height_ratios': [1.5, 1]})
    LAB = ('MTAP', 'CDKN2A', 'CDKN2B', 'KLHL9', 'TUSC1', 'IFT74', 'CAAP1', 'PLAA', 'C9orf72')
    for a, col, t, lab in zip(ax, ['patient_vs_retained_MESO_log2_ref_adjusted', 'log2_deleted_vs_retained_MESO'], ['A. Patient minus MESO tumours with 9p retained, after removing the same-assay offset', 'B. For reference: TCGA mesotheliomas with this gene deleted, minus those with it retained'], [LAB + ('FOCAD', 'DMRTA1'), ('MTAP', 'CDKN2A', 'TUSC1', 'C9orf72')]):
        x = q.start_hg19 / 1e6; y = q[col]; c = [OR if i else BL for i in q.inside_patient_deletion]
        a.axhspan(-.5, .5, color=GR, zorder=0); a.scatter(x, y, s=46, c=c, zorder=3, lw=.5, edgecolor='white'); a.axhline(0, color=INK, lw=1)
        side = {}
        for g, xx, yy in zip(q.gene, x, y):
            if g in lab and np.isfinite(yy):
                k = round(xx); dy = 8 if (yy > 0) != (side.get(k, 0) % 2 == 1) else -14; side[k] = side.get(k, 0) + 1
                a.annotate(g, (xx, yy), xytext=(0, dy), textcoords='offset points', ha='center', fontsize=8, color=INK)
        a.axvspan(DEL9P[0] / 1e6, DEL9P[1] / 1e6, color=OR, alpha=.07, zorder=0); a.set_title(t, pad=8); a.grid(axis='y', color=GR); a.set_axisbelow(True); a.set_ylabel('log2 difference'); a.margins(y=.16)
    ax[1].set_xlabel('chromosome 9p position (Mb, hg19)')
    ax[0].scatter([], [], color=OR, label='inside the reported 9p loss segment (21.1-29.5 Mb)'); ax[0].scatter([], [], color=BL, label='flanking 9p'); ax[0].legend(fontsize=8.5, loc='lower right')
    f.tight_layout(rect=(0, .055, 1, 1))
    end(f, 'fig2_chr9p_neighbourhood.png', f'{len(q)} genes with a TCGA MESO median of 2 TPM or more. Grey band: half a log2 unit either side of no difference. '
        'Panel A median: {:+.2f} inside the segment against {:+.2f} outside. Panel B uses ASCAT copy number in the same TCGA tumours, so it shows what a real deletion does to each gene here.'.format(q[q.inside_patient_deletion][ 'patient_vs_retained_MESO_log2_ref_adjusted'].median(), q[~q.inside_patient_deletion]['patient_vs_retained_MESO_log2_ref_adjusted'].median()))

    # 3. drug-relevant single genes
    cols_ = [['MTAP / 9p21', 'PRMT5 axis', 'CDK4/6 axis', 'Pemetrexed-related', 'Platinum / DNA repair'], ['Immune context', 'Antigen presentation']]
    g = GT[GT.histology == 'all']; f, ax = plt.subplots(1, 2, figsize=(15.5, 10.5), gridspec_kw={'wspace': .32})
    for a, grp in zip(ax, cols_):
        rowy, lbl, heads = [], [], []; i = 0
        for k in grp:
            heads.append((i + .9, k)); i += 1.9
            for n in list(dict.fromkeys(g[g.group == k].gene)): rowy.append((n, k, i)); lbl.append(n); i += 1
            i += .4
        top = i
        for n, k, yv in rowy:
            q = g[(g.group == k) & (g.gene == n)].set_index('cohort'); y = top - yv
            a.plot([q.ref_adjusted_lo['TCGA'], q.ref_adjusted_hi['TCGA']], [y, y], color='#cfcfcf', lw=6, zorder=1, solid_capstyle='butt')
            for c, col, mk in [('TCGA', BL, 'o'), ('MESOMICS', AQ, 's'), ('GSE327166', OR, '^')]: a.scatter(q.percentile[c], y, s=38, color=col, marker=mk, zorder=3, lw=.5, edgecolor='white')
        a.set_yticks([top - v for _, _, v in rowy], [f'{n}*' if g[(g.gene == n) & (g.cohort == "TCGA")].on_panel.iloc[0] else n for n, _, _ in rowy], fontsize=8.5)
        for yv, k in heads: a.text(-3, top - yv, k.upper(), fontsize=9, fontweight='bold', color=INK, va='center', ha='left')
        a.set_xlim(-4, 104); a.set_ylim(-.6, top + 1.4); a.set_xticks([0, 25, 50, 75, 100]); a.grid(axis='x', color=GR); a.set_axisbelow(True); a.axvline(50, color='#dcdcdc', lw=1); a.set_xlabel('patient percentile within the cohort'); a.spines['left'].set_visible(False); a.tick_params(axis='y', length=0)
    for c, col, mk in [('TCGA MESO (87)', BL, 'o'), ('MESOMICS (109)', AQ, 's'), ('GSE327166 (79)', OR, '^')]: ax[0].scatter([], [], color=col, marker=mk, label=c)
    ax[0].legend(fontsize=8.5, loc='upper center', bbox_to_anchor=(.5, -.045), ncol=3)
    f.suptitle('Patient percentile within each mesothelioma cohort, one gene per row', x=.006, ha='left', fontsize=11)
    f.tight_layout(rect=(0, .07, 1, .975)); end(f, 'fig3_gene_panel.png', '* on the Caris 720-gene panel: that gene is boosted about six-fold in this library, so its percentile against these cohorts is not interpretable and is drawn only for completeness. '
        'Grey bars: 5th-95th percentile range in TCGA MESO after subtracting the same-assay reference offset measured against each of 100 TCGA pancreatic tumours; a wide bar means the assay alone could place the gene almost anywhere. Levels are normalised within class (panel / off-panel) against the TCGA median.')

    # 4. Hallmark heat strip
    hs = HS.copy(); cols = [f'pct_{k}' for k in COH] + ['pct_TCGA_pan_cancer']; hs['ord'] = hs[cols[:3]].mean(1); hs = hs.sort_values('ord')
    f, ax = plt.subplots(1, 2, figsize=(14.5, 11.5), gridspec_kw={'width_ratios': [3.1, 1.5], 'wspace': .03}, sharey=True)
    im = ax[0].imshow(hs[cols].to_numpy(), aspect='auto', cmap='RdBu_r', vmin=0, vmax=100, interpolation='nearest')
    ax[0].set_xticks(range(4), ['TCGA MESO\n(87)', 'MESOMICS\n(109)', 'GSE327166\n(79)', 'TCGA pan-cancer\n(3,041)'], fontsize=9)
    ax[0].set_yticks(range(len(hs)), [s.replace('_', ' ').title().replace('Epithelial Mesenchymal', 'Epith.-Mesench.').replace('Reactive Oxygen Species', 'Reactive Oxygen Sp.') for s in hs.set], fontsize=8); ax[0].set_title('A. Patient percentile per Hallmark set, assay-robust genes', pad=10)
    for i, r in enumerate(hs.itertuples()):
        for j, c in enumerate(cols): ax[0].text(j, i, f'{getattr(r, c):.0f}', ha='center', va='center', fontsize=7, color='white' if abs(getattr(r, c) - 50) > 33 else INK)
    f.subplots_adjust(left=.165, right=.985, top=.93, bottom=.155)
    cb = f.colorbar(im, cax=f.add_axes([.165, .108, .42, .011]), orientation='horizontal'); cb.set_label('patient percentile within the group', color=MUT); cb.outline.set_visible(False)
    for i, r in enumerate(hs.itertuples()):
        ax[1].barh(i, r.min_deviation, .62, color=OR if r.min_deviation > 0 else BL)
        ax[1].plot([r.calibration_min, r.calibration_max], [i, i], color=MUT, lw=4, alpha=.4, solid_capstyle='butt')
        if r.extreme: ax[1].text(.112, i, 'survives every check' if r.survives else 'does not survive', va='center', fontsize=7.5, color=INK if r.survives else MUT, fontweight='bold' if r.survives else 'normal')
    ax[1].axvline(0, color=INK, lw=1); ax[1].set_xlim(-.13, .29); ax[1].set_xticks([-.1, 0, .1]); ax[1].set_xlabel('score deviation'); ax[1].set_title('B. Smallest deviation from a cohort median,\nagainst the range of displacements measured\nin capture and FFPE cohorts (grey)', fontsize=9.5, pad=10); ax[1].grid(axis='x', color=GR); ax[1].set_axisbelow(True)
    end(f, 'fig4_hallmark_strip.png', 'Rule fixed in advance: a set counts as extreme only at or beyond the 95th or 5th percentile in all three mesothelioma cohorts, and then has to stay beyond the 90th / 10th on the vendor table and the strict gene set, '
        'stay extreme after the same-assay adjustment, and exceed every displacement measured in six capture or FFPE cohorts and in brain-mixed mesotheliomas. Grey bars in B: that range of measured displacements. 9% of TCGA and 19% of MESOMICS mesotheliomas trip the first part of the rule as often as the patient.')

    # 5. observed position against random gene sets
    TT = {'TEAD_score': 'TEAD score', 'TEAD_positive_half': 'TEAD positive half', 'TEAD_negative_half': 'TEAD negative half', 'Wang22': 'Wang22', 'Core4_targets': 'Four core targets', 'TIS18_unweighted': 'TIS18 (immune)'}
    f, ax = plt.subplots(6, 4, figsize=(15, 15), gridspec_kw={'width_ratios': [1, 1, 1, 1.15]}); b = np.linspace(0, 100, 21); q = NT[(NT.universe == 'assay-robust') & (NT.table == 'salmon')].set_index(['set', 'null', 'cohort'])
    for i, (s, t) in enumerate(TT.items()):
        for j, k in enumerate(COH):
            a = ax[i, j]; o = KP['assay-robust', s, 'A size'][k][0]; w = np.full(NDRAW, 100 / NDRAW)
            a.hist(KP['assay-robust', s, 'A size'][k][1], b, weights=w, color='#c9c9c9'); a.hist(KP['assay-robust', s, 'B2 expression+shift'][k][1], b, weights=w, histtype='step', color=OR, lw=1.6); a.axvline(o, color=BL, lw=2.2)
            pa, pb = [q.loc[(s, n, k)].empirical_p for n in ['A size', 'B2 expression+shift']]; a.text(50, a.get_ylim()[1] * .97, f'patient {o:.0f}, {"high" if NULLSETS[s] == "high" else "low"} tested\np = {pa:.2g} size, {pb:.2g} matched', ha='center', va='top', fontsize=8); a.set_xlim(0, 100)
            if i == 0: a.set_title(f'{k} ({len(d["M_" + k])})', pad=8)
            if j == 0: a.set_ylabel(f'{t}\n% of draws', color=INK)
            if i == 5: a.set_xlabel('percentile in cohort')
        a = ax[i, 3]
        for j, k in enumerate(COH):
            v = 100 * CT[(CT.universe == 'assay-robust') & (CT.set == s) & (CT.null == 'A size') & (CT.cohort == k)].null_share_beyond_95_5.to_numpy(); a.scatter(v, j + rg.uniform(-.22, .22, len(v)), s=9, color='#9c9c9c', alpha=.7, lw=0); a.scatter(100 * q.loc[(s, 'A size', k)].null_share_beyond_95_5, j, s=62, color=BL, zorder=3, edgecolor='white')
        a.scatter(100 * RT[(RT.universe == 'assay-robust') & (RT.set == s) & (RT.null == 'A size')].null_share_beyond_95_5.iloc[0], 3, s=62, color=VI, zorder=3, marker='D', edgecolor='white')
        a.set_yticks(range(4), COH + ['Caris reference\nin TCGA PAAD'], fontsize=8); a.set_ylim(3.5, -.5); a.set_xlim(0, 75); a.axvline(10, color=INK, lw=.8, ls=':'); a.grid(axis='x', color=GR); a.set_axisbelow(True)
        if i == 0: a.set_title('% of random sets landing beyond 95 / 5', pad=8)
        if i == 5: a.set_xlabel('% of size-matched random sets')
    from matplotlib.patches import Patch; from matplotlib.lines import Line2D as L2
    f.legend(handles=[Patch(color='#c9c9c9', label='random sets, size-matched'), L2([], [], color=OR, lw=1.6, label='random sets, also expression and capture-shift matched'), L2([], [], color=BL, lw=2.2, label='patient'), L2([], [], color='#9c9c9c', marker='o', lw=0, ms=4, label='each ordinary mesothelioma'), L2([], [], color=VI, marker='D', lw=0, label='second Caris patient')], loc='upper center', ncol=5, fontsize=9, bbox_to_anchor=(.5, .995))
    f.tight_layout(rect=(0, .05, 1, .97)); end(f, 'fig5_random_set_nulls.png', f'Assay-robust genes, {NDRAW:,} random draws per null, fixed seed. Left three columns: where the patient lands for random gene sets, against where the real set puts them. Right column: how often a sample is at the edge of its cohort for an arbitrary gene set; the dotted line is the 10% expected if a sample were a typical member of the cohort. Ordinary tumours are each scored against the rest of their own cohort.')
    print('figures written', flush=True)


if __name__ == '__main__': main()
