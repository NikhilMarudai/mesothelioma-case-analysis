"""What does an RNA library method do to a tumour's expression profile, and can that be modelled, removed or side-stepped?

Q1 size and causes of each platform's per-gene shift       Q5 do older-assay Caris samples help the hybrid assay?
Q2 can the platform be recognised from expression?         Q6 features that are stable across platforms
Q3 is the shift removable with same-kit pairs?             Q7 change the reference instead of the sample
Q4 does it transfer to another kit?                        Q8 the patient, only if a rule in protocol.txt is met

Rules: results/platform-footprint/protocol.txt, written first. The patient chooses nothing. Research support only.
    .venv/bin/python analysis/platform_footprint.py        (no network; tables from the Spark scripts are in references/platform-footprint/spark)
"""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import hashlib, json, time, warnings
import numpy as np, pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import rankdata, norm, spearmanr
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score
import platform_footprint_data as DATA

ROOT, R, D, O, SEED = DATA.ROOT, DATA.R, DATA.D, DATA.O, 41
NDRAW, NPOS, NNEG = 5000, 160, 155
t0 = time.time(); S = {}
say = lambda *a: print(f'[{time.time() - t0:5.0f}s]', *a, flush=True)
def save(df, n, index=False): df.to_csv(O / f'{n}.tsv', sep='\t', index=index, float_format='%.5g'); return df
rng = lambda *k: np.random.default_rng([SEED, *k])


# ---------------------------------------------------------------- measures, same definitions as the earlier normalisation work
def ns(v): return norm.ppf((rankdata(v, axis=1) - .5) / v.shape[1])
def rk(x): return (rankdata(x, axis=1) / x.shape[1]).astype(np.float32)
def place(a, ref):
    s = np.sort(ref, 0); out = np.empty(a.shape, np.float32)
    for j in range(a.shape[1]): out[:, j] = 50 * (np.searchsorted(s[:, j], a[:, j], 'left') + np.searchsorted(s[:, j], a[:, j], 'right')) / len(s)
    return out
def draw_sets(m, a, b, n, key):
    r = rng(*key); idx = np.argsort(r.random((n, m), dtype=np.float32), 1)[:, :a + b] if m * n < 1e8 else np.array([r.choice(m, a + b, replace=False) for _ in range(n)])
    return csr_matrix((np.tile(np.r_[np.full(a, 1 / a), np.full(b, -1 / b)], n).astype(np.float32), idx.ravel(), np.arange(0, n * (a + b) + 1, a + b)), shape=(n, m))


class Yard:
    """TCGA yardstick on one gene list: extreme rate, Hallmark and TEAD percentiles, neighbours."""
    def __init__(self, W, keep, sig, key=0, tcga=None):
        self.g = W['genes'][keep]; self.keep = keep; self.lab = W['labels']; self.xT = ns(W['T'][:, keep]) if tcga is None else tcga; self.rT = rk(self.xT); ix = {g: i for i, g in enumerate(self.g)}
        f = len(self.g) / 11415; self.a, self.b = max(20, round(NPOS * min(f, 1))), max(20, round(NNEG * min(f, 1))); self.Q = draw_sets(len(self.g), self.a, self.b, NDRAW, (1, key)); self.SQ = (self.Q @ self.rT.T).T
        self.pos, self.neg = [np.array([ix[g] for g in dict.fromkeys(sig[k]) if g in ix]) for k in ('Calvet_positive', 'Calvet_negative')]
        H = {k: np.array([ix[g] for g in dict.fromkeys(v) if g in ix]) for k, v in W['hallmark'].items()}; self.H = {k: v for k, v in H.items() if len(v) >= 10}; self.hT = self.sets(self.rT)
        self.types = sorted(set(self.lab)); self.cen = {t: self.xT[self.lab == t].mean(0) for t in self.types}; self.mu0 = np.mean(list(self.cen.values()), 0); self.base = {}
    def mean(self, t): return np.mean([self.cen[k] for k in t.split('/')], 0)
    def ref(self, t): return np.isin(self.lab, t.split('/'))
    def sets(self, r): return np.column_stack([r[:, v].mean(1) for v in self.H.values()] + [r[:, self.pos].mean(1) - r[:, self.neg].mean(1)])      # last column: TEAD
    def extreme(self, y, types):
        s = (self.Q @ rk(y).T).T; o = np.empty(len(y)); types = np.asarray(types, object)
        for t in set(types): i = types == t; p = place(s[i], self.SQ[self.ref(t)]); o[i] = ((p >= 95) | (p <= 5)).mean(1)
        return o
    def ordinary(self, t):
        if t not in self.base: r = self.SQ[self.ref(t)]; p = 100 * (rankdata(r, axis=0) - 1) / (len(r) - 1); self.base[t] = ((p >= 95) | (p <= 5)).mean(1)
        return self.base[t]
    def pct(self, y, types):
        h = self.sets(rk(y)); o = np.empty(h.shape); types = np.asarray(types, object)
        for t in set(types): i = types == t; o[i] = place(h[i], self.hT[self.ref(t)])
        return o, h
    def near(self, y, k=15):
        a, b = rk(y), self.rT; d = (a ** 2).sum(1)[:, None] + (b ** 2).sum(1)[None] - 2 * a @ b.T; return self.lab[np.argsort(d, 1)[:, :k]]


def top(L): return np.array([pd.Series(l).value_counts().index[0] for l in L])
def truth(Y, cap, pol, types):
    """per tumour: mean absolute percentile gap over Hallmark sets, and the TEAD gap; plus set-score correlation across tumours after removing type means"""
    a, ha = Y.pct(cap, types); b, hb = Y.pct(pol, types); g = np.abs(a - b); c = np.array([Y.hT[Y.ref(t)].mean(0) for t in types]); r = [spearmanr(ha[:, j] - c[:, j], hb[:, j] - c[:, j])[0] for j in range(ha.shape[1])]
    return dict(T=g[:, :-1].mean(1), tead_gap=g[:, -1], set_r=float(np.median(r[:-1])), tead_r=float(r[-1]))


# ---------------------------------------------------------------- corrections. Each is fitted on (capture, polyA) pairs and returns a function of one sample
def dummies(v, q=12):
    b = pd.qcut(pd.Series(np.asarray(v, float)), q, labels=False, duplicates='drop').fillna(-1).astype(int); return pd.get_dummies(b).to_numpy(float)
BLOCKS = {'share of transcript under a probe': ['kit_cov'], 'coding and 3′UTR share': ['cds_share', 'utr3_share'], 'length and exon count': ['tx_len', 'exons'], 'GC content': ['gc'], 'expression level': ['mean_level'], 'polyA status, histones': ['non_polyA', 'short_polyA_tail', 'histone']}
def design(cv, kit, skip=()):
    c = cv.assign(kit_cov=cv[kit]); X = []
    for b, cols in BLOCKS.items():
        if b in skip: continue
        for k in cols: X.append(c[k].to_numpy(float)[:, None] if c[k].dtype == bool else dummies(c[k]))
    return np.column_stack(X)
KIT = {'BG': 'v7utr_cov', 'V7': 'caris_cov', 'TE': 'caris_cov', 'SU': 'caris_cov', 'TF': None}


def ruv(Dv, nc, mu0, P, k):
    """RUV-III with paired replicates: directions from within-pair residuals; a new sample's loadings come from negative-control genes only"""
    r = Dv - Dv.mean(0); _, _, vt = np.linalg.svd(r / np.sqrt(len(r)), full_matrices=False); V = vt[:k]; A = np.linalg.pinv(V[:, nc])
    def f(x): y = x - P; w = (y[:, nc] - mu0[nc] - (y[:, nc] - mu0[nc]).mean(1, keepdims=True)) @ A; return y - w @ V
    return f
def gene_ridge(c, p, lam):
    mc, mp = c.mean(0), p.mean(0); v = ((c - mc) ** 2).mean(0); s = ((c - mc) * (p - mp)).mean(0); b = (s + lam) / (v + lam)      # shrunk towards slope 1
    return lambda x: mp + b * (x - mc)


def missing(W):
    """genes that some paired table simply does not list; a missing gene is not a gene at zero"""
    return np.any([np.isnan(c['v'][0]) for c in W['C'].values()] + [np.isnan(v[0]) for v in W['P'].values()] + [np.isnan(W['V7'][k][0]) for k in ('V7', 'PolyA')], 0)


# ================================================================ Q1  what each platform changes
def scaled(v, off): return np.log2(v / v[:, off].sum(1, keepdims=True) * 1e6 + 1)
CLASS = {'histone genes': lambda c, g: c.histone, 'non-polyadenylated (published list)': lambda c, g: c.non_polyA & ~c.histone, 'mitochondrial-encoded': lambda c, g: pd.Series(g, index=c.index).str.startswith('MT-'), 'ribosomal proteins': lambda c, g: pd.Series(g, index=c.index).str.fullmatch(r'RP[SL]\d+[AXY]?L?'),
         'transcript under 1 kb': lambda c, g: c.tx_len < 1000, 'over 70% 3′UTR': lambda c, g: c.utr3_share > .7, 'under 15% 3′UTR': lambda c, g: c.utr3_share < .15, 'GC over 60%': lambda c, g: c.gc > 60, 'GC under 38%': lambda c, g: c.gc < 38, 'Caris panel genes': lambda c, g: c.panel}


def shifts(W, off):
    """per-gene log2 shift of each platform, and whether the comparison is the same specimen (paired) or tumours against their TCGA type"""
    L = lambda v: scaled(np.nan_to_num(v), off); T, lab = np.log2(W['T'] / W['T'][:, off].sum(1, keepdims=True) * 1e6 + 1), W['labels']; tm = {t: T[lab == t].mean(0) for t in set(lab)}; M = lambda t: np.mean([tm[k] for k in t.split('/')], 0)
    out = {}; bg = W['BG']; out['Agilent V7+UTR, FFPE (BostonGene)'] = ('same specimen', L(bg['cap']) - L(bg['pol'])); v = W['V7']; hole = lambda d, *r: np.where(np.any([np.isnan(q[0]) for q in r], 0), np.nan, d); out['Agilent V7, FFPE (BostonGene)'] = ('same specimen', hole(L(v['V7']) - L(v['PolyA']), v['V7'], v['PolyA']))
    for n, k in [('Tempus paired pancreas', 'IDT exome, FFPE (Tempus)'), ('SU2C paired prostate', 'Agilent V4 capture, frozen (SU2C)'), ('TCGA FFPE paired', 'Ribo-depleted FFPE (TCGA)')]:
        d = L(W['C'][n]['v']) - L(W['P'][n]); d[:, np.isnan(W['C'][n]['v'][0]) | np.isnan(W['P'][n][0])] = np.nan; out[k] = ('same specimen', d)
    t = W['TRI']; out['Capture alone (same frozen tissue)'] = ('same specimen', hole(L(t['cap_FF']) - L(t['polyA_FF']), t['cap_FF'], t['polyA_FF'])); out['Fixation alone (same capture kit)'] = ('same specimen', hole(L(t['cap_FFPE']) - L(t['cap_FF']), t['cap_FFPE'], t['cap_FF']))
    out['Ribo-depleted, fresh cells (Treehouse)'] = ('same RNA', L(W['RD']['RiboD']) - L(W['RD']['polyA'])); C = W['CARIS']; y = L(C['tpm']); d = y - np.array([M(t) for t in C['type']]); a = np.array(C['assay'])
    out['Caris older assay (Agilent V7), FFPE'] = ('against TCGA type', d[a == 'older']); out['Caris hybrid assay, FFPE'] = ('against TCGA type', d[a == 'hybrid'])
    out['Outside-lab polyA (BostonGene), frozen'] = ('against TCGA type', (L(bg['pol']) - np.array([M(t) if t else T.mean(0) for t in bg['pairs'].type]))[bg['pairs'].type.ne('').to_numpy()]); return out


def q1(W):
    cv, g = W['gcov'].copy(), W['genes']; cv['panel'] = W['panel']; off = ~W['panel']; SH = shifts(W, off); lvl = cv.mean_level.to_numpy() >= 1; use = off & lvl & cv.tx_len.notna().to_numpy(); rows, cls = [], []; mean = {k: np.nanmean(d, 0) for k, (_, d) in SH.items()}
    for k, (kind, d) in SH.items():
        m = mean[k][use]; ok = ~np.isnan(m); z = m - np.nanmedian(m); r = {c: spearmanr(cv[c].to_numpy(float)[use][ok], z[ok], nan_policy='omit')[0] for c in ['mean_level', 'gc', 'tx_len', 'utr3_share', 'exons', 'v7utr_cov', 'caris_cov']}
        rows.append(dict(platform=k, compared_with=kind, libraries=len(d), genes=int(ok.sum()), spread_sd_log2=np.nanstd(z), share_off_2fold=np.nanmean(np.abs(z[ok]) > 1), share_off_4fold=np.nanmean(np.abs(z[ok]) > 2), **{'rho_' + c: v for c, v in r.items()}))
        for c, f in CLASS.items():
            i = f(cv, g).to_numpy(bool) & (cv.mean_level.to_numpy() >= (.2 if c in ('histone genes', 'non-polyadenylated (published list)', 'mitochondrial-encoded') else 1)) & (off if 'panel' not in c else True); q = mean[k][i]; q = q[~np.isnan(q)]
            if len(q) >= 5: cls.append(dict(platform=k, gene_class=c, genes=len(q), median_fold=2 ** (np.median(q) - np.nanmedian(m))))
    P = save(pd.DataFrame(rows), 'q1_platform_shifts'); K = save(pd.DataFrame(cls), 'q1_gene_classes'); Z = pd.DataFrame({k: v[use] for k, v in mean.items()}); RC = Z.corr('spearman'); save(RC, 'q1_footprint_similarity', True); print(P.round(2).to_string()); print(K.pivot(index='gene_class', columns='platform', values='median_fold').round(2).to_string()); print(RC.round(2).to_string())
    # what explains the per-gene mean shift, in genes not used for fitting
    ex, EXPL = [], {}
    for k, kit in [('Agilent V7+UTR, FFPE (BostonGene)', 'v7utr_cov'), ('Agilent V7, FFPE (BostonGene)', 'caris_cov'), ('IDT exome, FFPE (Tempus)', 'caris_cov'), ('Agilent V4 capture, frozen (SU2C)', 'caris_cov'), ('Ribo-depleted FFPE (TCGA)', 'caris_cov'), ('Capture alone (same frozen tissue)', 'v7utr_cov'), ('Fixation alone (same capture kit)', 'v7utr_cov'), ('Caris older assay (Agilent V7), FFPE', 'caris_cov'), ('Caris hybrid assay, FFPE', 'caris_cov')]:
        m = mean[k]; i = np.flatnonzero(use & ~np.isnan(m)); y = np.clip(m[i] - np.median(m[i]), -5, 5); f = rng(2).integers(0, 10, len(i)); c = cv.iloc[i]
        def r2(X):
            p = np.empty(len(y))
            for j in range(10): p[f == j] = Ridge(3.).fit(X[f != j], y[f != j]).predict(X[f == j])
            return 1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum(), p
        full, p = r2(design(c, kit)); EXPL[k] = dict(heldout_r2=round(full, 3)); d = SH[k][1][:, i]; n = len(d); nz = np.nanvar(d, 0, ddof=1).mean() / n if n > 1 else np.nan; EXPL[k]['share_of_mean_shift_that_is_sampling_noise'] = round(float(nz / y.var()), 3)
        for b in BLOCKS:
            only = r2(design(c, kit, [q for q in BLOCKS if q != b])); ex.append(dict(platform=k, term=b, r2_alone=only[0], r2_lost_if_removed=full - r2(design(c, kit, [b]))[0], fold_10th_to_90th=2 ** (np.quantile(only[1], .9) - np.quantile(only[1], .1)), full_r2=full))
    X = save(pd.DataFrame(ex), 'q1_explained_terms'); print(X.pivot(index='term', columns='platform', values='r2_lost_if_removed').round(3).to_string()); print(X.pivot(index='term', columns='platform', values='r2_alone').round(3).to_string()); S['Q1_explained'] = EXPL; print(json.dumps(EXPL, indent=1))
    # where the same-specimen difference lives: shared by all pairs / whole sample / a few shared directions / counting noise / rest
    var = []; bg = W['BG']; p = bg['pairs']; pat = (p.Sample_origin == 'Patient').to_numpy(); d = SH['Agilent V7+UTR, FFPE (BostonGene)'][1][:, use]; nc = 1 / np.log(2) ** 2 * (1 / (bg['ncap'][:, use] + 1) + 1 / (bg['npol'][:, use] + 1))
    for nm, q in [('patient tissue, two pieces', pat), ('cell lines, no tissue difference', ~pat)]:
        e = d[q]; e = e - np.median(e, 1, keepdims=True); tot = (e ** 2).mean(); g_ = e.mean(0); h = e - g_; s = h.mean(1, keepdims=True); h = h - s; sv = np.linalg.svd(h, compute_uv=False) ** 2 / h.size; noise = min(nc[q].mean(), (h ** 2).mean()); k3 = sv[:3].sum()
        var.append(dict(specimens=nm, pairs=int(q.sum()), total_mean_square_log2=tot, shared_gene_shift=(g_ ** 2).mean() / tot, whole_sample_offset=(s ** 2).mean() / tot, top3_shared_directions=k3 / tot, counting_noise=noise / tot, rest=max(0, (h ** 2).mean() - k3 - noise) / tot))
    VV = save(pd.DataFrame(var), 'q1_variance_split'); print(VV.round(3).to_string()); return dict(SH=SH, mean=mean, use=use, P=P, K=K, X=X, RC=RC, VV=VV, cv=cv)


def boost(W):
    """size of the 720-gene panel boost, on top of the off-panel footprint (hybrid Caris controls against type; older assay as the unboosted comparison)"""
    p, off, cv = W['panel'], ~W['panel'], W['gcov']; SH = shifts(W, off); lv = cv.mean_level.to_numpy() >= 1; rows = []
    for k in ['Caris hybrid assay, FFPE', 'Caris older assay (Agilent V7), FFPE', 'Agilent V7, FFPE (BostonGene)']:
        d = SH[k][1]; a, b = np.nanmean(d[:, p & lv], 0), np.nanmean(d[:, off & lv], 0); rows.append(dict(platform=k, panel_genes=len(a), median_fold=2 ** (np.nanmedian(a) - np.nanmedian(b)), q10=2 ** (np.nanquantile(a, .1) - np.nanmedian(b)), q90=2 ** (np.nanquantile(a, .9) - np.nanmedian(b))))
    d = SH['Caris hybrid assay, FFPE'][1]; i = p & lv; S['boost_agreement_between_two_hybrid_controls'] = dict(spearman_panel_genes=float(spearmanr(d[0, i], d[1, i])[0]), spearman_other_genes=float(spearmanr(d[0, off & lv], d[1, off & lv])[0])); print(S['boost_agreement_between_two_hybrid_controls']); print(save(pd.DataFrame(rows), 'q1_panel_boost').round(2).to_string())


# ================================================================ Q2  can the platform be recognised?
def platform_rows(W, keep):
    """one row per library: normal scores on off-panel genes, minus the TCGA mean of the tumour's own type"""
    xT = ns(W['T'][:, keep]); lab = W['labels']; cen = {t: xT[lab == t].mean(0) for t in set(lab)}; mu = np.mean(list(cen.values()), 0); M = lambda t: np.mean([cen[k] for k in t.split('/')], 0) if t else mu; X, I = [], []
    def add(v, types, vendor, cls, ids): x = ns(np.nan_to_num(v[:, keep])) - np.array([M(t) for t in types]); X.append(x); I.extend(dict(vendor=vendor, capture=cls, id=str(i), type=t) for i, t in zip(ids, types))
    b = W['BG']; ty = list(b['pairs'].type); ok = np.array([t != '' for t in ty]); tt = [t for t, k in zip(ty, ok) if k]; add(b['cap'][ok], tt, 'BostonGene', 1, b['pairs'].capture[ok]); add(b['pol'][ok], tt, 'BostonGene', 0, b['pairs'].polyA[ok])
    for n, c in W['C'].items():
        v = {'Tempus paired pancreas': 'Tempus', 'Tempus pancreas (GSE205154)': 'Tempus', 'SU2C paired prostate': 'SU2C', 'TCGA FFPE paired': 'TCGA-FFPE'}.get(n, n); add(c['v'], list(c['type']), v, 1, c['ids'])
        if n in W['P']: add(W['P'][n], list(c['type']), v, 0, c['ids'])
    i = rng(3).choice(len(xT), 330, replace=False); add(W['T'][i], list(lab[i]), 'TCGA', 0, i)
    for k in ['MESOMICS', 'GSE327166']: add(W['M'][k], ['MESO'] * len(W['M'][k]), k, 0, range(len(W['M'][k])))
    c = W['CARIS']; add(c['tpm'], c['type'], 'Caris', 1, c['names']); return np.vstack(X), pd.DataFrame(I)


def q2(W):
    absent = missing(W); out, coef = [], {}
    for nm, keep in [('all off-panel genes', ~W['panel'] & ~absent), ('assay-robust genes only', W['robust'] & ~absent)]:
        X, I = platform_rows(W, keep); y = I.capture.to_numpy(); X = np.clip(X, -4, 4)
        fit = lambda tr: LogisticRegression(C=1e-4, class_weight='balanced', max_iter=2000).fit(X[tr], y[tr])
        for v in ['BostonGene', 'Tempus', 'SU2C', 'TCGA-FFPE']:
            te = (I.vendor == v).to_numpy(); m = fit(~te & (I.vendor != 'Caris').to_numpy()); s = m.decision_function(X[te]); out.append(dict(genes=nm, tested_on=v, standard_libraries=int((y[te] == 0).sum()), capture_or_ffpe=int((y[te] == 1).sum()), auc=roc_auc_score(y[te], s), balanced_accuracy=np.mean([(s[y[te] == 1] > 0).mean(), (s[y[te] == 0] <= 0).mean()])))
        nc = (I.vendor != 'Caris').to_numpy(); m = fit(nc); ca = ~nc; s = m.predict_proba(X[ca])[:, 1]; sel = (y == 0) & nc
        for a in ['older', 'hybrid']: k = np.array(W['CARIS']['assay']) == a; out.append(dict(genes=nm, tested_on=f'Caris {a} assay', standard_libraries=0, capture_or_ffpe=int(k.sum()), auc=np.nan, balanced_accuracy=float((s[k] > .5).mean())))
        coef[nm] = pd.Series(m.coef_[0], index=W['genes'][keep]).sort_values()
        # whose footprint is it? nearest mean footprint, leaving the sample out
        cap = y == 1; V = I.vendor.where(I.vendor != 'Caris', 'Caris ' + pd.Series(np.r_[[''] * int(nc.sum()), W['CARIS']['assay']], index=I.index)); C = X - X[sel].mean(0); lab = V[cap].to_numpy(); Z = C[cap]; U = sorted(set(lab)); pred = []
        Zc = Z - Z.mean(1, keepdims=True); Zc /= np.linalg.norm(Zc, axis=1, keepdims=True)
        for j in range(len(Z)):
            r = []
            for u in U: k = (lab == u); k[j] = False; q = Z[k].mean(0); q = q - q.mean(); r.append(Zc[j] @ q / np.linalg.norm(q))
            pred.append(U[int(np.argmax(r))])
        pred = np.array(pred); cm = pd.crosstab(pd.Series(lab, name='made by'), pd.Series(pred, name='footprint most like')); save(cm.reset_index(), 'q2_vendor_recognition_' + ('all' if 'all' in nm else 'robust')); S.setdefault('Q2_vendor_recognised_share', {})[nm] = round(float((lab == pred).mean()), 3); print(cm.to_string())
    T = save(pd.DataFrame(out), 'q2_platform_classifier'); print(T.round(3).to_string()); c = coef['all off-panel genes']; cv = W['gcov'].reindex(c.index); cv['weight'] = c; rho = {k: round(float(spearmanr(cv[k].astype(float), c, nan_policy='omit')[0]), 2) for k in ['utr3_share', 'cds_share', 'tx_len', 'gc', 'exons', 'mean_level', 'caris_cov']}; S['Q2_weight_correlates'] = rho; print(rho)
    n = 150; q = pd.concat([cv.head(n).assign(direction='marks standard polyA'), cv.tail(n)[::-1].assign(direction='marks capture or FFPE')]); save(q.reset_index(names='gene')[['gene', 'direction', 'weight', 'tx_len', 'utr3_share', 'gc', 'exons', 'non_polyA', 'histone', 'caris_cov']], 'q2_signature_genes'); print(q.groupby('direction')[['tx_len', 'utr3_share', 'gc', 'exons', 'caris_cov', 'histone', 'non_polyA']].agg(lambda z: z.astype(float).mean()).round(2).to_string()); print(list(c.index[:30]), list(c.index[-30:]))
    return T, cv


# ================================================================ Q3-Q5  corrections
class Lab:
    """all paired and known-type libraries in normal-score space on one gene list, with the yardstick"""
    def __init__(self, W, sig, keep=None, key=0):
        absent = missing(W) | W['gcov'].tx_len.isna().to_numpy(); self.keep = np.flatnonzero((W['robust'] & ~absent) if keep is None else keep); k = self.keep; self.W = W
        self.Y = Yard(W, k, sig, key); self.cv = W['gcov'].iloc[k]; z = lambda v: ns(np.nan_to_num(v[:, k])); b = W['BG']; self.ty = b['pairs'].type.to_numpy(object); self.has = self.ty != ''
        self.P = {'BG': (z(b['cap']), z(b['pol'])), 'V7': (z(W['V7']['V7']), z(W['V7']['PolyA'])), 'TE': (z(W['C']['Tempus paired pancreas']['v']), z(W['P']['Tempus paired pancreas'])), 'SU': (z(W['C']['SU2C paired prostate']['v']), z(W['P']['SU2C paired prostate'])), 'TF': (z(W['C']['TCGA FFPE paired']['v']), z(W['P']['TCGA FFPE paired']))}
        self.T = {'BG': self.ty, 'TE': W['C']['Tempus paired pancreas']['type'], 'SU': W['C']['SU2C paired prostate']['type'], 'TF': W['C']['TCGA FFPE paired']['type']}
        c = W['CARIS']; self.C = z(c['tpm']); self.Ct = np.array(c['type'], object); self.Ca = np.array(c['assay']); self.Cn = c['names']
        x = np.log2(W['T'][:, k] + 1); lab = W['labels']; tm = np.array([x[lab == t].mean(0) for t in self.Y.types]); wv = np.mean([x[lab == t].var(0) for t in self.Y.types], 0); lv = x.mean(0); q = np.where(lv >= np.median(lv), np.sqrt(wv) + tm.std(0), np.inf); self.nc = np.argsort(q)[:1000]      # negative controls: steady in TCGA, no capture sample used
        self.sig2 = np.mean([self.Y.xT[lab == t].var(0, ddof=1).mean() for t in self.Y.types])
    def shift(self, src): return np.mean([(self.P[s][0] - self.P[s][1]).mean(0) for s in src], 0)
    def labterm(self, i=None): i = self.has if i is None else i; p = self.P['BG'][1][i]; return p.mean(0) - np.mean([self.Y.mean(t) for t in self.ty[i]], 0)
    def model(self, src, target):
        """covariate model of the per-gene shift, fitted on kits `src`, evaluated with the target kit's own probe map"""
        X = np.vstack([design(self.cv, KIT[s] or 'caris_cov') for s in src]); y = np.concatenate([np.clip((self.P[s][0] - self.P[s][1]).mean(0), -2, 2) for s in src]); m = Ridge(3.).fit(X, y); Z = design(self.cv, KIT.get(target) or 'caris_cov'); return m.predict(Z)


def folds(L):
    g = L.W['BG']['pairs'].Case_ID.astype(str).str.replace(r'(_\d+|[NT])$', '', regex=True); u = sorted(set(g)); f = dict(zip(u, rng(4).permutation(len(u)) % 5)); return g.map(f).to_numpy()


def corrections(L, tr, src='BG', mu0=None):
    """every correction, fitted on the training pairs `tr` of one source"""
    c, p = L.P[src][0][tr], L.P[src][1][tr]; P = (c - p).mean(0); out = {'M0 none': lambda x: x, 'M2 mean paired shift': lambda x: x - P}
    X = design(L.cv, KIT[src] or 'caris_cov'); m = Ridge(3.).fit(X, np.clip(P, -2, 2)).predict(X); out['M1 covariate model'] = lambda x: x - m
    for k in (1, 3, 5, 10): out[f'M3 shift + RUV-III, k={k}'] = ruv(c - p, L.nc, L.Y.mu0, P, k)
    for l in (.1, .5): out[f'M4 per-gene ridge, {l}'] = gene_ridge(c, p, l)
    return out


def q3(W, L):
    Y, f = L.Y, folds(L); c, p = L.P['BG']; ty, has = L.ty, L.has; res = {}
    for j in range(5):
        te = np.flatnonzero((f == j) & has); tr = np.flatnonzero(f != j); lt = L.labterm(np.flatnonzero((f != j) & has))
        for n, fn in corrections(L, tr).items():
            y = fn(c[te]); q = truth(Y, y, p[te], ty[te]) if len(te) > 2 else None; r = res.setdefault(n, dict(E=[], El=[], T=[], tead=[], own=[], y=[], i=[])); r['E'] += list(Y.extreme(y, ty[te])); r['El'] += list(Y.extreme(y - lt, ty[te])); r['y'].append(y); r['i'].append(te); r['own'] += [a in t.split('/') for a, t in zip(top(Y.near(y - lt)), ty[te])]
    rows = []; E0 = Y.extreme(p[has], ty[has]); lt = L.labterm(); own0 = np.mean([a in t.split('/') for a, t in zip(top(Y.near(p[has])), ty[has])]); S['E0'] = float(np.median(E0))
    for n, r in res.items(): i = np.concatenate(r['i']); y = np.vstack(r['y']); q = truth(Y, y, p[i], ty[i]); rows.append(dict(correction=n, tumours=len(i), extreme_platform_only=np.median(r['E']), extreme_with_lab_term=np.median(r['El']), truth_error=np.median(q['T']), hallmark_r=q['set_r'], tead_error=q['tead_gap'].mean(), tead_r=q['tead_r'], own_type=np.mean(r['own'])))
    rows.append(dict(correction='(polyA partner, uncorrected)', tumours=int(has.sum()), extreme_platform_only=np.median(E0), own_type=own0)); T = save(pd.DataFrame(rows), 'q3_same_kit_heldout'); print(T.round(3).to_string())
    t = T.set_index('correction'); b = t.loc['M0 none']; cand = [n for n in t.index if n[0] == 'M' and n != 'M0 none']; best = min(cand, key=lambda n: t.truth_error[n]); w = t.loc[best]
    S['Q3'] = dict(selected=best, truth_error=[float(b.truth_error), float(w.truth_error)], extreme=[float(b.extreme_platform_only), float(w.extreme_with_lab_term)], E0=S['E0'], passed=bool(w.truth_error <= 2 / 3 * b.truth_error and w.extreme_with_lab_term <= S['E0'] + .03)); print(S['Q3']); return T, best, E0


def q4(W, L, best):
    """train without the test vendor. BG and V7 come from one laboratory and are left out together"""
    Y = L.Y; rows = []; grp = {'BG': ['BG', 'V7'], 'TE': ['TE'], 'SU': ['SU'], 'TF': ['TF']}; k = int(best.split('=')[1]) if 'k=' in best else 3
    for te in ['TE', 'SU', 'TF', 'BG']:
        src = [s for s in L.P if s not in grp[te]]; c, p = L.P[te]; t = L.T[te]; h = np.array([q != '' for q in t]); c, p, t = c[h], p[h], t[h]; P = L.shift(src); fresh = [s for s in src if s in ('BG', 'V7', 'TF')]
        D_ = np.vstack([(L.P[s][0] - L.P[s][1] - (L.P[s][0] - L.P[s][1]).mean(0)) / np.sqrt(len(L.P[s][0])) for s in src]); _, _, vt = np.linalg.svd(D_, full_matrices=False); V = vt[:k]; A = np.linalg.pinv(V[:, L.nc]); q = lambda x: x - P
        def ru(x): y = x - P; z = y[:, L.nc] - Y.mu0[L.nc]; return y - (z - z.mean(1, keepdims=True)) @ A @ V
        F = {'M0 none': lambda x: x, 'M1 covariate model': lambda x, m=L.model(src, te): x - m, 'M2 mean paired shift, all other kits': q, 'M2 mean paired shift, unnormalised FFPE kits only': (lambda x, z=L.shift(fresh): x - z), f'M3 shift + RUV-III, k={k}': ru}
        if 'BG' in src: F['M4 per-gene ridge from BostonGene'] = gene_ridge(*L.P['BG'], .5)
        for n, fn in F.items(): y = fn(c); r = truth(Y, y, p, t); rows.append(dict(tested_on=te, trained_on='+'.join(src if 'FFPE kits' not in n else fresh), correction=n, tumours=len(c), truth_error=np.median(r['T']), hallmark_r=r['set_r'], tead_error=r['tead_gap'].mean(), tead_r=r['tead_r'], extreme=np.median(Y.extreme(y, t))))
    T = save(pd.DataFrame(rows), 'q4_transfer'); print(T.round(3).to_string()); v = {}
    for n in dict.fromkeys(T.correction):
        if n == 'M0 none': continue
        q = T[T.correction == n].set_index('tested_on').truth_error; b = T[T.correction == 'M0 none'].set_index('tested_on').truth_error; z = [s for s in ('TE', 'SU', 'TF') if s in q.index]; v[n] = dict(falls_by_quarter=[s for s in z if q[s] <= .75 * b[s]], rises_over_1_point=[s for s in z if q[s] > b[s] + 1]); v[n]['passed'] = len(v[n]['falls_by_quarter']) >= 2 and not v[n]['rises_over_1_point']
    S['Q4'] = v; print(json.dumps(v, indent=1)); return T


def caris_terms(L, ho, use_old=True, use_hyb=True, base='BG', old_x=None, old_t=None):
    """paired term + lab term + older-Caris term + the other hybrid control, each on what the previous ones leave, each shrunk by its own signal share"""
    Y = L.Y; tot = {'none': 0, 'BG': L.shift(['BG']), 'V7': L.shift(['V7']), 'BG+V7+TF': L.shift(['BG', 'V7', 'TF'])}[base]; tot = tot + (L.labterm() if base != 'none' else 0)
    def add(x, t, tot):
        r = np.array([(x[t == u] - Y.mean(u)).mean(0) for u in sorted(set(t))]) - tot; m = r.mean(0)
        if len(r) > 1: q = np.corrcoef(r)[np.triu_indices(len(r), 1)].mean(); w = max(0, len(r) * q / (1 + (len(r) - 1) * q))
        else: w = max(0, 1 - L.sig2 / (r ** 2).mean())      # one tumour type: remove the share that ordinary within-type variation would give
        return tot + w * m
    if use_old: x, t = (L.C[L.Ca == 'older'], L.Ct[L.Ca == 'older']) if old_x is None else (old_x, old_t); tot = add(x, t, tot)
    if use_hyb: i = (L.Ca == 'hybrid') & (np.arange(len(L.C)) != ho); tot = add(L.C[i], L.Ct[i], tot)
    return tot


def q5(W, L, E0):
    Y = L.Y; FAM = {'PAAD': {'PAAD', 'CHOL', 'STAD', 'ESCA', 'COAD', 'READ'}, 'COAD/READ': {'READ', 'COAD', 'STAD', 'ESCA'}, 'THCA': {'THCA'}, 'PRAD': {'PRAD'}}; rows = []; h = np.flatnonzero(L.Ca == 'hybrid')
    V = {'none': None, 'other hybrid control only': dict(base='none', use_old=False), 'older Caris only': dict(base='none', use_hyb=False), 'BostonGene pairs only': dict(use_old=False, use_hyb=False), 'V7 pairs only': dict(base='V7', use_old=False, use_hyb=False), 'three unnormalised FFPE pair sets': dict(base='BG+V7+TF', use_old=False, use_hyb=False),
         'pairs + older Caris': dict(use_hyb=False), 'pairs + other hybrid control': dict(use_old=False), 'pairs + older Caris + other hybrid control': dict(), 'three pair sets + older + other hybrid': dict(base='BG+V7+TF')}
    def score(x, t, tot): y = x - tot; e = Y.extreme(y, [t])[0]; n = Y.near(y)[0]; r0 = x[0] - Y.mean(t); r1 = y[0] - Y.mean(t); return e, sum(z in FAM[t] for z in n), 1 - ((r1 - r1.mean()) ** 2).sum() / ((r0 - r0.mean()) ** 2).sum(), pd.Series(n).value_counts().to_dict()
    for i in h:
        for n, k in V.items(): e, f, d, nb = score(L.C[[i]], L.Ct[i], 0 if k is None else caris_terms(L, i, **k)); rows.append(dict(control=L.Cn[i], correction=n, extreme=e, limit_outside_lab_polyA=np.median(E0), limit_own_cohort_q95=np.quantile(Y.ordinary(L.Ct[i]), .95), own_family_of_15=f, deviation_removed=d, neighbours=str(nb)))
    # older-assay samples, corrected with the pairs only
    for i in np.flatnonzero(L.Ca == 'older'):
        for n in ['none', 'BostonGene pairs only', 'V7 pairs only', 'three unnormalised FFPE pair sets']: e, f, d, nb = score(L.C[[i]], L.Ct[i], 0 if V[n] is None else caris_terms(L, i, **V[n])); rows.append(dict(control=L.Cn[i], correction=n, extreme=e, limit_outside_lab_polyA=np.median(E0), limit_own_cohort_q95=np.quantile(Y.ordinary(L.Ct[i]), .95), own_family_of_15=f, deviation_removed=d, neighbours=str(nb)))
    T = save(pd.DataFrame(rows), 'q5_caris_controls'); print(T[T.control.isin(['pancreatic', 'rectal'])].drop(columns='neighbours').round(3).to_string()); print(T[~T.control.isin(['pancreatic', 'rectal'])].groupby('correction')[['extreme', 'deviation_removed', 'own_family_of_15']].median().round(3).to_string())
    # is it Caris, or would any capture dataset do as well?
    pool = {n: (ns(np.nan_to_num(c['v'][:, L.keep])), np.asarray(c['type'], object)) for n, c in W['C'].items() if c['group'] not in ('TCGA-FFPE',)}; nm = sorted(pool); R_ = rng(5); draw = []
    for _ in range(60): n = nm[R_.integers(len(nm))]; x, t = pool[n]; j = R_.choice(len(x), 11, replace=False); draw.append([n] + [score(L.C[[i]], L.Ct[i], caris_terms(L, i, use_hyb=False, old_x=x[j], old_t=t[j]))[0] for i in h] + [score(L.C[[i]], L.Ct[i], caris_terms(L, i, use_hyb=False, old_x=x[j], old_t=t[j]))[2] for i in h])
    Dr = save(pd.DataFrame(draw, columns=['dataset', 'e_pancreatic', 'e_rectal', 'removed_pancreatic', 'removed_rectal']), 'q5_random_dataset_control'); t = T.set_index(['control', 'correction']); o = {}
    for c in ['pancreatic', 'rectal']: a, b = t.loc[(c, 'BostonGene pairs only')], t.loc[(c, 'pairs + older Caris')]; o[c] = dict(extreme=[float(a.extreme), float(b.extreme)], deviation_removed=[float(a.deviation_removed), float(b.deviation_removed)], random_datasets_doing_worse=float((Dr['e_' + c] > b.extreme).mean()))
    S['Q5'] = dict(**o, passed=all(v['extreme'][1] < v['extreme'][0] and v['deviation_removed'][1] > v['deviation_removed'][0] and v['random_datasets_doing_worse'] >= .9 for v in o.values())); print(json.dumps(S['Q5'], indent=1)); return T, Dr


# ================================================================ Q6  features that are stable by construction
def curve(cv, mu):
    """M9: each library's own covariate curve, removed from that library. Applied to reference tumours and samples alike"""
    X = design(cv, 'caris_cov', ['share of transcript under a probe']); X = np.column_stack([np.ones(len(X)), X]); P = np.eye(X.shape[1]) * 3; P[0, 0] = 0; H = np.linalg.solve(X.T @ X + P, X.T)
    return lambda x: (x - mu) - ((x - mu) @ H.T) @ X.T
def self_curve(L): return curve(L.cv, L.Y.mu0)
def anchor(L, k=10):
    """M7: gene minus the mean of the k genes whose shift was most alike in BG and TE"""
    d = np.column_stack([L.shift([s]) for s in ('BG', 'TE')]); d = d / d.std(0); from_ = np.empty((len(d), k), int)
    for a in range(0, len(d), 1000): q = ((d[a:a + 1000, None] - d[None]) ** 2).sum(2); q[np.arange(len(q)), np.arange(a, a + len(q))] = np.inf; from_[a:a + 1000] = np.argpartition(q, k, 1)[:, :k]
    A = csr_matrix((np.full(from_.size, 1 / k), from_.ravel(), np.arange(0, from_.size + 1, k)), shape=(len(d), len(d))); return lambda x: x - (A @ x.T).T
def reliable(L):
    ok = np.ones(len(L.keep), bool); per = {}
    for s in ('BG', 'TE'):
        c, p = L.P[s]; m = np.abs(L.shift([s])); a, b = c - c.mean(0), p - p.mean(0); r = (a * b).sum(0) / np.sqrt((a ** 2).sum(0) * (b ** 2).sum(0) + 1e-12); per[s] = r; ok &= (m < np.median(m)) & (r >= .5)
    return ok, per


class View:
    """the same libraries seen through a feature transform and an optional gene subset"""
    def __init__(self, L, f=None, sub=None, sig=None, key=0):
        f = f or (lambda x: x); self.L = L; s = np.ones(len(L.keep), bool) if sub is None else sub; g = lambda x: f(x)[:, s]; self.g = g; self.Y = Yard(L.W, L.keep[s], sig, key, tcga=g(L.Y.xT)); self.P = {k: (g(c), g(p)) for k, (c, p) in L.P.items()}; self.C = g(L.C); self.Ca, self.Ct, self.Cn, self.ty, self.has, self.T, self.W = L.Ca, L.Ct, L.Cn, L.ty, L.has, L.T, L.W
        self.sig2 = np.mean([self.Y.xT[self.Y.lab == t].var(0, ddof=1).mean() for t in self.Y.types])
    shift, labterm = Lab.shift, Lab.labterm


def meso_calls(W):
    c = pd.read_csv(R / 'assay-normalisation/tcga_meso_hippo_calls.tsv', sep='\t'); DATA.use(R / 'assay-normalisation/tcga_meso_hippo_calls.tsv'); mut = c[c.kind == 'mutation']; tr = mut[~mut.type.str.contains('Missense|In_Frame', na=False)]; dp = c[(c.kind == 'gistic') & (pd.to_numeric(c.value, errors='coerce') == -2)]
    hit = lambda g: set(tr[tr.gene.isin(g)]['sample']) | set(dp[dp.gene.isin(g)]['sample']); G = ['NF2', 'LATS1', 'LATS2']; any_ = hit(G) | set(mut[mut.gene.isin(G)]['sample']); seq = set(c[c.kind == 'sequenced']['sample']); s = np.array([str(i)[:15] for i in W['meta'].index[W['labels'] == 'MESO']]); inn = lambda q: np.isin(s, list(q)); return inn(hit(['NF2'])), inn(seq) & ~inn(any_)
def evaluate(V, name, lost, wt, choose=False):
    Y = V.Y; r = dict(features=name, genes=len(Y.g)); E0 = np.median(Y.extreme(V.P['BG'][1][V.has], V.ty[V.has])); r['E0_outside_polyA'] = E0
    for s in ['BG', 'TE', 'SU', 'TF']:
        t = np.asarray(V.T[s], object); h = t != ''; c, p, t = V.P[s][0][h], V.P[s][1][h], t[h]; q = truth(Y, c, p, t); r.update({f'T_{s}': np.median(q['T']), f'E_{s}': np.median(Y.extreme(c, t)), f'set_r_{s}': q['set_r'], f'tead_error_{s}': q['tead_gap'].mean(), f'tead_r_{s}': q['tead_r'], f'N_{s}': np.mean([a in u.split('/') for a, u in zip(top(Y.near(c)), t)])})
    e = Y.extreme(V.C, V.Ct); n = Y.near(V.C); r['E_older'] = np.median(e[V.Ca == 'older']); r['N_older'] = np.mean([a == t for a, t in zip(top(n[V.Ca == 'older']), V.Ct[V.Ca == 'older'])]); FAM = {'PAAD': {'PAAD', 'CHOL', 'STAD', 'ESCA', 'COAD', 'READ'}, 'COAD/READ': {'READ', 'COAD', 'STAD', 'ESCA'}}
    for i in np.flatnonzero(V.Ca == 'hybrid'):
        k = V.Cn[i]; r[f'E_{k}'] = e[i]
        for lab_, a in [('hybrid', dict(use_old=False, base='none')), ('older+hybrid', dict(base='none')), ('pairs+older+hybrid', dict(base='BG'))]: y = V.C[[i]] - caris_terms(V, i, **a); r[f'E_{k}_{lab_}'] = Y.extreme(y, [V.Ct[i]])[0]; r[f'fam_{k}_{lab_}'] = sum(z in FAM[V.Ct[i]] for z in Y.near(y)[0])
    s = Y.hT[Y.lab == 'MESO'][:, -1]; r['NF2_auc'] = roc_auc_score(np.r_[np.ones(lost.sum()), np.zeros(wt.sum())], np.r_[s[lost], s[wt]]); return r


def q6(W, L, sig):
    lost, wt = meso_calls(W); ok, _ = reliable(L); sc, an = self_curve(L), anchor(L); S['Q6_reliable_genes'] = int(ok.sum()); rows = []; VW = {}
    for n, f, s in [('M0 all robust genes', None, None), ('M5 reliable genes', None, ok), ('M7 anchor pairs', an, None), ('M9 self-fitted curve', sc, None), ('M5+M9', sc, ok)]: VW[n] = View(L, f, s, sig, 6); rows.append(evaluate(VW[n], n, lost, wt)); say(n)
    T = save(pd.DataFrame(rows), 'q6_robust_features'); print(T.set_index('features').T.round(3).to_string()); t = T.set_index('features'); b = t.loc['M0 all robust genes']; v = {}
    for n in t.index[1:]:
        w = t.loc[n]; T_ = {s: bool(w[f'T_{s}'] < b[f'T_{s}']) for s in ('SU', 'TF')}; E_ = {s: bool(w[f'E_{s}'] < b[f'E_{s}']) for s in ('SU', 'TF', 'older', 'pancreatic', 'rectal')}; dn = {s: float(b[f'N_{s}'] - w[f'N_{s}']) for s in ('SU', 'TF', 'older')}
        v[n] = dict(T_better=T_, E_better=E_, own_type_loss=dn, nf2_auc=[float(b.NF2_auc), float(w.NF2_auc)], passed=bool((all(T_.values()) or all(E_.values())) and max(dn.values()) <= .03 and w.NF2_auc >= b.NF2_auc - .03))
    S['Q6'] = v; print(json.dumps(v, indent=1)); return T, VW


# ================================================================ Q7  change the reference
def q7(W, L, E0):
    """the extreme rate of a sample against tumours made with a similar capture assay, instead of TCGA"""
    Y = L.Y; z = lambda v: ns(np.nan_to_num(v[:, L.keep])); rows = []; ref = {'Tempus pancreatic capture': ('pancreatic', 'Tempus pancreas (GSE205154)'), 'Tempus paired pancreatic capture': ('pancreatic', 'Tempus paired pancreas'), 'SU2C prostate capture': ('prostate_SRR30758321', 'SU2C paired prostate'), 'CMI prostate capture': ('prostate_SRR30758321', 'CMI prostate')}
    def rate(q, s, loo=False): p = 100 * (rankdata(s, axis=0) - 1) / (len(s) - 1) if loo else place(q, s); return ((p >= 95) | (p <= 5)).mean(1)
    for n, (smp, d) in ref.items():
        r = z(W['C'][d]['v']); sr = (Y.Q @ rk(r).T).T; i = L.Cn.index(smp); q = (Y.Q @ rk(L.C[[i]]).T).T; e = rate(q, sr)[0]; own = rate(None, sr, True); rows.append(dict(sample=smp, reference=n, tumours=len(r), extreme=e, ordinary_member_median=np.median(own), ordinary_member_q95=np.quantile(own, .95), extreme_against_tcga=Y.extreme(L.C[[i]], [L.Ct[i]])[0], E0=float(np.median(E0))))
    # does capture reference beat TCGA for other vendors' capture libraries of the same type?
    for a, b, ty in [('Tempus paired pancreas', 'Tempus pancreas (GSE205154)', 'PAAD'), ('CMI prostate', 'SU2C paired prostate', 'PRAD'), ('SU2C paired prostate', 'CMI prostate', 'PRAD'), ('CMI breast', 'GSE345865 breast', 'BRCA'), ('Vareslija breast', 'GSE345865 breast', 'BRCA')]:
        x, r = z(W['C'][a]['v']), z(W['C'][b]['v']); e = rate((Y.Q @ rk(x).T).T, (Y.Q @ rk(r).T).T); rows.append(dict(sample=f'{a} (median of {len(x)})', reference=b, tumours=len(r), extreme=np.median(e), extreme_against_tcga=np.median(Y.extreme(x, [ty] * len(x))), E0=float(np.median(E0))))
    T = save(pd.DataFrame(rows), 'q7_swap_reference'); print(T.round(3).to_string()); t = T.set_index(['sample', 'reference']).extreme; p = max(t[('pancreatic', 'Tempus pancreatic capture')], 0); q = t[('prostate_SRR30758321', 'SU2C prostate capture')]; S['Q7'] = dict(pancreatic=float(p), prostate=float(q), E0=float(np.median(E0)), passed=bool(p <= np.median(E0) and q <= np.median(E0))); print(S['Q7']); return T


# ================================================================ M8  count everything over the same exons
def territory(W, sig):
    z = np.load(DATA.use(D / 'spark/tcga_territory.npz')); al = W['alias']; E = pd.read_csv(DATA.use(D / 'spark/exonset.tsv'), sep='\t'); L_ = (E.end - E.start).to_numpy(); use = (E.in_g026 == 1).to_numpy(); com = use & (E.cds == 1).to_numpy() & (E.caris >= .95).to_numpy()
    G = z['genes']; s = pd.Series([al.get(g, g) for g in G]); first = ~s.duplicated().to_numpy(); ix = dict(zip(s[first], np.flatnonzero(first))); genes = W['genes']; c = np.array([ix.get(g, -1) for g in genes]); ok = (c >= 0) & W['robust'] & (np.where(c >= 0, z['len_common'][c], 0) >= 200); j = c[ok]; keep = np.flatnonzero(ok)
    row = {b: i for i, b in enumerate(z['samples'])}; m = np.array([row.get(str(b)[:15], -1) for b in W['meta'].index]); have = m >= 0; lab = W['labels'][have]
    def lib(n):
        v = np.load(DATA.use(D / f'spark/read/{n}.exons.npz'))['cov'].astype(float); g = E.gene.to_numpy(); d = lambda q: pd.Series(np.where(q, v, 0)).groupby(g).sum().reindex(G).fillna(0).to_numpy()[j]; return d(use) / z['len_whole'][j], d(com) / z['len_common'][j]
    w = dict(W); w['labels'] = lab; w['T'] = W['T'][have]; out = {}; T3 = {'transcript TPM (as before)': ns(W['T'][have][:, keep]), 'whole gene, recount3': ns(z['whole'][m[have]][:, j].astype(np.float32)), 'common territory': ns(z['common'][m[have]][:, j].astype(np.float32))}; full = np.isfinite(W['gcov'].tx_len.iloc[keep]).all(); assert full
    p = W['BG']['pairs']; p = p[[all((D / f'spark/read/{r}.exons.npz').exists() for r in q) for q in zip(p.capture, p.polyA)]].reset_index(drop=True); bg = W['BG']['pairs']; C = W['CARIS']; cv = W['gcov'].iloc[keep]; rows, det = [], []; LB = {n: lib(n) for n in C['names'] + list(p.capture) + list(p.polyA)}; tpm = {**dict(zip(C['names'], C['tpm'])), **dict(zip(bg.capture, W['BG']['cap'])), **dict(zip(bg.polyA, W['BG']['pol']))}
    KP = {}
    for n, xT in [(k + s_, v) for s_ in ('', ' + self-fitted curve') for k, v in T3.items()]:
        raw = lambda ids, n=n: ns(np.array([tpm[i][keep] if 'TPM' in n else LB[i][0] if 'whole' in n else LB[i][1] for i in ids])); f = lambda x: x
        if 'curve' in n: f = curve(cv, np.mean([xT[lab == t].mean(0) for t in sorted(set(lab))], 0))
        Y = Yard(w, keep, sig, 8, tcga=f(xT)); X = lambda ids, f=f, raw=raw: f(raw(ids)); x = X(C['names']); e = Y.extreme(x, C['type']); ne = Y.near(x)
        for i, a in enumerate(C['names']): det.append(dict(counted_over=n, sample=a, assay=C['assay'][i], type=C['type'][i], extreme=e[i], own_type_of_15=sum(q in C['type'][i].split('/') for q in ne[i])))
        r = dict(counted_over=n, genes=len(keep), older_median=np.median(e[[a == 'older' for a in C['assay']]]), pancreatic=e[C['names'].index('pancreatic')], rectal=e[C['names'].index('rectal')])
        if len(p): a, b = X(p.capture), X(p.polyA); d = a - b; r.update(pairs=len(p), shared_shift_sd=(d - d.mean(1, keepdims=True)).mean(0).std(), pair_rms=np.sqrt((d ** 2).mean())); t = p.type.fillna('').to_numpy(object); h = t != ''; q = truth(Y, a[h], b[h], t[h]); r.update(T=np.median(q['T']), tead_error=q['tead_gap'].mean(), tead_r=q['tead_r'], E_capture=np.median(Y.extreme(a[h], t[h])), E0_polyA=np.median(Y.extreme(b[h], t[h])))
        KP[n] = (Y, X); rows.append(r)
    T = save(pd.DataFrame(rows), 'm8_common_territory'); save(pd.DataFrame(det), 'm8_common_territory_samples'); print(T.round(3).to_string()); t = T.set_index('counted_over'); a, b = t.loc['whole gene, recount3'], t.loc['common territory']; S['M8'] = {k: [float(t.loc['transcript TPM (as before)'][k]), float(a[k]), float(b[k])] for k in ['pancreatic', 'rectal', 'older_median']}; S['M8']['helps'] = bool(all(b[k] < t.loc['transcript TPM (as before)'][k] for k in ['pancreatic', 'rectal', 'older_median'])); S['M8']['helps_with_curve'] = bool(all(t.loc['common territory + self-fitted curve'][k] < t.loc['transcript TPM (as before) + self-fitted curve'][k] for k in ['pancreatic', 'rectal', 'older_median'])); print(S['M8'])
    def patient(): LB['case'] = lib('case'); tpm['case'] = W['case'][0]
    return T, KP, keep, patient


# ================================================================ M10  the vendor's own conversion, recovered from its published benchmark
def m10(W, sig):
    c10, off, pn, C = W['M10'], ~W['panel'], W['panel'], W['CARIS']; has = ~np.isnan(c10); a = np.array(C['assay']); SH = shifts(W, off); lv = W['gcov'].mean_level.to_numpy() >= 1; ck = {}
    for k in ['Caris older assay (Agilent V7), FFPE', 'Caris hybrid assay, FFPE', 'Agilent V7, FFPE (BostonGene)', 'Agilent V7+UTR, FFPE (BostonGene)', 'IDT exome, FFPE (Tempus)', 'Ribo-depleted FFPE (TCGA)']:
        m = np.nanmean(SH[k][1], 0); i = has & lv & ~np.isnan(m); f = lambda q: float(spearmanr(c10[q], m[q])[0]); ck[k] = dict(off_panel=f(i & off), panel=f(i & pn), panel_boost_fold=float(2 ** (np.median(m[i & pn]) - np.median(m[i & off]))))
    ck['published model'] = dict(genes=int(has.sum()), off_panel_genes=int((has & off).sum()), panel_boost_fold=float(2 ** (np.nanmedian(c10[lv & pn]) - np.nanmedian(c10[lv & off]))), off_panel_spread_sd_log2=float(np.nanstd(c10[lv & off]))); print(json.dumps(ck, indent=1)); S['M10_checks'] = ck
    hy, ol = ck['Caris hybrid assay, FFPE']['off_panel'], ck['Caris older assay (Agilent V7), FFPE']['off_panel']; S['M10_usable'] = bool(max(hy, ol) >= .5)
    i = has & lv; save(pd.DataFrame(dict(gene=W['genes'][i], published=c10[i], older=np.nanmean(SH['Caris older assay (Agilent V7), FFPE'][1], 0)[i], hybrid=np.nanmean(SH['Caris hybrid assay, FFPE'][1], 0)[i], panel=pn[i].astype(int))), 'm10_scatter')
    keep = has & W['robust'] & W['gcov'].tx_len.notna().to_numpy() & ~missing(W); L = Lab(W, sig, keep, 10); cv, mu = L.cv, L.Y.mu0; rows = []; k = L.keep; lib = lambda v: np.log2(np.maximum(v[:, k], 0) + 2 ** -3)
    fix = lambda v: ns(lib(np.nan_to_num(v)) - c10[k]); f = curve(cv, mu); X0, X1 = ns(C['tpm'][:, k]), fix(C['tpm']); bg = W['BG']; pol = ns(bg['pol'][:, k])[L.has]; Yc = Yard(W, k, sig, 10, tcga=f(L.Y.xT)); V0 = View(L, None, None, sig, 10); V1 = View(L, f, None, sig, 10); out = {}
    for n, Y, x, p in [('none', L.Y, X0, pol), ('M10 published Caris shift', L.Y, X1, pol), ('M9 self-fitted curve', Yc, f(X0), f(pol)), ('M10 then M9', Yc, f(X1), f(pol))]:
        e = Y.extreme(x, C['type']); ne = Y.near(x); E0 = float(np.median(Y.extreme(p, L.ty[L.has]))); r = dict(correction=n, genes=len(k), E0=E0)
        for i, s in enumerate(C['names']): r[s] = e[i]; r['own_' + s] = sum(q in C['type'][i].split('/') for q in ne[i])
        r['older_median'] = np.median(e[a == 'older']); rows.append(r); out[n] = (Y, E0)
    # the distance to type removed, and the same with the published shift scrambled among genes of similar level (a negative control)
    r_ = rng(10); q = pd.qcut(W['gcov'].mean_level.iloc[k], 20, labels=False).to_numpy(); nul = []
    for _ in range(50):
        z = c10[k].copy()
        for b in range(20): j = np.flatnonzero(q == b); z[j] = r_.permutation(z[j])
        e = L.Y.extreme(ns(lib(C['tpm']) - z), C['type']); nul.append([np.median(e[a == 'older']), *e[a == 'hybrid']])
    S['M10_scrambled_median'] = dict(zip(['older', 'pancreatic', 'rectal'], map(float, np.median(nul, 0)))); T = save(pd.DataFrame(rows), 'm10_published_caris_shift'); print(T.drop(columns=[c for c in T if c.startswith('own_')]).set_index('correction').T.round(3).to_string()); print(T[['correction'] + [c for c in T if c.startswith('own_')]].set_index('correction').T.to_string()); print(S['M10_scrambled_median']); return T, out, fix, f, k


# ================================================================ Q8  the gate, then (only if it opens) the patient
def q8(W, L, t3, t5, t6, VW, m10_, m8_):
    """rows = methods, columns = the three conditions of R-Q8. Patient values are computed after the table is fixed, and only where the rule allows"""
    H = ['pancreatic', 'rectal']; rows = []; g = lambda n, a, b, c, note, best: rows.append(dict(method=n, own_rule_a=bool(a), controls_b=bool(b), tead_c=bool(c), detail=note, best_control_rates=best)); E0 = S['E0']
    q = t5.set_index(['control', 'correction']); b5 = t5[t5.control.isin(H)].groupby('correction').agg(x=('extreme', 'max'), f=('own_family_of_15', 'min')).sort_values('x').iloc[0]; b3 = t3.set_index('correction').loc[S['Q3']['selected']]
    c = lambda er, r: er <= 12 and r >= .8
    g('same-kit pairs, then Caris terms (Q3 to Q5)', S['Q3']['passed'] and S['Q5']['passed'], b5.x <= E0 and b5.f >= 8, c(b3.tead_error, b3.tead_r), f"TEAD error {b3.tead_error:.1f} points, r {b3.tead_r:.2f}; limit {E0:.1%}", ' / '.join(f"{t5[(t5.control == h)].extreme.min():.1%}" for h in H))
    t = t6.set_index('features')
    for n in t.index[1:]:
        w = t.loc[n]; vs = ['', '_hybrid', '_older+hybrid', '_pairs+older+hybrid']; ok = [max(w[f'E_{h}{v}'] for h in H) <= w.E0_outside_polyA and (v == '' or min(w[f'fam_{h}{v}'] for h in H) >= 8) for v in vs]; cc = c(w.tead_error_BG, w.tead_r_BG) or c(w.tead_error_TE, w.tead_r_TE)
        g(n, S['Q6'][n]['passed'], any(ok), cc, f"TEAD error BG {w.tead_error_BG:.1f} (r {w.tead_r_BG:.2f}), TE {w.tead_error_TE:.1f} (r {w.tead_r_TE:.2f}); limit {w.E0_outside_polyA:.1%}", ' / '.join(f"{min(w[f'E_{h}{v}'] for v in vs):.1%}" for h in H))
    if m10_:
        T, out, *_ = m10_; t = T.set_index('correction'); b = t.loc['none']
        for n in ['M10 published Caris shift', 'M10 then M9']: w = t.loc[n]; g(n, S['M10_usable'] and w.older_median < b.older_median and all(w[h] < b[h] for h in H), max(w[h] for h in H) <= w.E0, False, f'TEAD error cannot be measured for Caris; limit {w.E0:.1%}', ' / '.join(f'{w[h]:.1%}' for h in H))
    if m8_:
        t = m8_[0].set_index('counted_over')
        for n in ['common territory', 'common territory + self-fitted curve']: w = t.loc[n]; g('M8 ' + n, S['M8']['helps'] if 'curve' not in n else S['M8']['helps_with_curve'], max(w[h] for h in H) <= w.get('E0_polyA', np.nan), c(w.get('tead_error', 99), w.get('tead_r', 0)), f"TEAD error {w.get('tead_error', np.nan):.1f} points, r {w.get('tead_r', np.nan):.2f}; limit {w.get('E0_polyA', np.nan):.1%}", ' / '.join(f'{w[h]:.1%}' for h in H))
    G = pd.DataFrame(rows); G['earns'] = np.where(G.own_rule_a & G.controls_b & G.tead_c, 'full read-out', np.where(G.own_rule_a & (G.tead_c | G.method.str.startswith('M10')), 'extreme rate only', 'nothing')); save(G, 'q8_gate'); print(G.to_string()); S['Q8'] = G.set_index('method').earns.to_dict()
    # ---- nothing above this line has seen the patient
    P = []
    for n in G[G.earns != 'nothing'].method:
        if n.startswith('M10'): Y, e0 = m10_[1][n]; x = m10_[2](W['case']); x = m10_[3](x) if 'M9' in n else x; raw = Yard(W, m10_[4], SIG, 10).extreme(ns(W['case'][:, m10_[4]]), ['MESO'])[0]
        elif n in VW: V = VW[n]; Y, e0 = V.Y, t6.set_index('features').loc[n].E0_outside_polyA; x = V.g(ns(W['case'][:, L.keep])); raw = L.Y.extreme(ns(W['case'][:, L.keep]), ['MESO'])[0]
        elif n.startswith('M8'): Y, X = m8_[1][n[3:]]; e0 = m8_[0].set_index('counted_over').loc[n[3:]].get('E0_polyA', np.nan); m8_[3](); x = X(['case']); raw = m8_[1]['transcript TPM (as before)'][0].extreme(m8_[1]['transcript TPM (as before)'][1](['case']), ['MESO'])[0]
        else: continue
        P.append(dict(method=n, patient_extreme_rate_uncorrected=raw, patient_extreme_rate=Y.extreme(x, ['MESO'])[0], limit=e0, ordinary_mesothelioma_median=np.median(Y.ordinary('MESO')), ordinary_mesothelioma_q95=np.quantile(Y.ordinary('MESO'), .95)))
    P = save(pd.DataFrame(P), 'q8_patient_extreme_rate') if P else None; print(P.round(3).to_string() if P is not None else 'patient not scored'); return G, P


def read_level(W):
    """what the reads themselves look like, library by library"""
    rows, prof = [], {}; al_ = pd.read_csv(D / 'procrustes_pairs.tsv', sep='\t').set_index('capture'); pol = set(al_.polyA)
    for f in sorted((D / 'spark/read').glob('*.json')):
        j = json.loads(DATA.use(f).read_text()); n = f.stem; k = 'patient' if n == 'case' else 'Caris hybrid' if n in ('pancreatic', 'rectal') else 'Caris older' if n.startswith(('thyroid', 'prostate')) else 'polyA, frozen (BostonGene)' if n in pol else 'V7+UTR capture, FFPE (BostonGene)'; prof[n] = (k, np.array(j['profile'])); b = j['bases']
        rows.append(dict(library=n, group=k, coding=b.get('CDS'), utr3=b.get('UTR3'), utr5=b.get('UTR5'), intron=b['intron'], intergenic=b['intergenic'], ncRNA=b['ncRNA_exon'], mito=j['mito_share'], duplicates=j['duplicate_rate'], spliced_pairs=j['spliced_pairs'], on_caris_probe=j['on_caris'], on_v7utr_probe=j['on_v7utr'], coverage_cv=j['median_cv'], bases_never_covered=j['median_zero_share'], last_tenth_vs_middle=j['last_vs_middle'], sense=j['sense_exonic'], sense_intronic=j['sense_intronic'], pairs=j['pairs']))
    T = save(pd.DataFrame(rows), 'q1_read_level'); G = T.groupby('group').median(numeric_only=True); save(G, 'q1_read_level_groups', True); print(G.T.round(3).to_string()); return T, prof


SIG = None
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    global SIG
    O.mkdir(exist_ok=True); W = DATA.load(); W['gcov']['panel'] = W['panel']; SIG = json.loads(DATA.use(R / 'signatures.json').read_text()); say('loaded; BostonGene pairs', len(W['BG']['pairs']), 'of a TCGA type', int((W['BG']['pairs'].type != '').sum()))
    S['data'] = dict(BG_pairs=len(W['BG']['pairs']), BG_of_tcga_type=int((W['BG']['pairs'].type != '').sum()), TE=len(W['P']['Tempus paired pancreas']), SU=len(W['P']['SU2C paired prostate']), TF=len(W['P']['TCGA FFPE paired']), V7=len(W['V7']['cases']), triplets=len(W['TRI']['polyA_FF']))
    q1(W); boost(W); _, prof = read_level(W); say('Q1'); q2(W); say('Q2'); L = Lab(W, SIG); t3, best, E0 = q3(W, L); say('Q3'); q4(W, L, best); say('Q4'); t5, _ = q5(W, L, E0); say('Q5'); t6, VW = q6(W, L, SIG); q7(W, L, E0); say('Q7'); m = m10(W, SIG); say('M10'); c = territory(W, SIG); say('M8'); q8(W, L, t3, t5, t6, VW, m, c)
    (O / 'summary.json').write_text(json.dumps(S, indent=1, default=float)); import platform_footprint_figures as FG; FG.draw(O, prof); here = Path(__file__).parent
    man = dict(run='2026-12-29', seed=SEED, inputs={str(Path(p).relative_to(ROOT)): sha(p) for p in dict.fromkeys(map(Path, W['used'] + DATA.USED)) if Path(p).is_file()}, code={p.name: sha(p) for p in sorted(here.glob('platform_footprint*.py')) + [here / 'assay_normalisation.py']}, outputs={p.name: sha(p) for p in sorted(O.glob('*')) if p.name != 'manifest.json' and p.is_file()}); (O / 'manifest.json').write_text(json.dumps(man, indent=1)); say('done')
if __name__ == '__main__': warnings.filterwarnings('ignore'); main()
