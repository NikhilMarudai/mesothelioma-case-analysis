"""Report figures: pan-cancer map, nearest neighbours, mesothelioma subtype axis.

Offline. Reuses the loader, rank transform and neighbour search of outlier_decomposition.py and the assay-robust
("level 5") gene list written by capture_robust_map.py. Nothing is fitted on the tumour: UMAP sees TCGA only and the
tumour is placed afterwards. Every recomputed number is checked against the recorded tables before anything is drawn.
    .venv/bin/python analysis/report_figures.py
"""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import json, re
sys.path.insert(0, str(Path(__file__).resolve().parent))
import outlier_decomposition as OD
import numpy as np, pandas as pd, scipy, sklearn, umap
from scipy.stats import rankdata, ttest_ind, gaussian_kde
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

ROOT, R = OD.ROOT, OD.R
O = ROOT / 'results/report-figures'; CR = ROOT / 'results/capture-robust-map'; AN = ROOT / 'results/assay-normalisation'
SEED, K, L5 = OD.SEED, OD.K, 'level 5 minus capture-shifted'
UMAP_KW = dict(n_components=2, n_neighbors=K, min_dist=.9, spread=2., metric='euclidean', n_jobs=1)
# min_dist and spread set how loosely groups are drawn; chosen so that 33 labels can be read, after which the seed was left at the project default.
EXTRA = []                                     # inputs read here, on top of those tracked by the shared loader

NAMES = {'ACC': 'Adrenocortical carcinoma', 'BLCA': 'Bladder urothelial carcinoma', 'BRCA': 'Breast carcinoma', 'CESC': 'Cervical cancer', 'CHOL': 'Cholangiocarcinoma (bile duct)',
         'COAD': 'Colon adenocarcinoma', 'DLBC': 'Diffuse large B-cell lymphoma', 'ESCA': 'Oesophageal carcinoma', 'GBM': 'Glioblastoma', 'HNSC': 'Head and neck squamous carcinoma',
         'KICH': 'Kidney chromophobe', 'KIRC': 'Kidney clear cell carcinoma', 'KIRP': 'Kidney papillary carcinoma', 'LAML': 'Acute myeloid leukaemia', 'LGG': 'Lower-grade glioma',
         'LIHC': 'Liver hepatocellular carcinoma', 'LUAD': 'Lung adenocarcinoma', 'LUSC': 'Lung squamous carcinoma', 'MESO': 'Mesothelioma', 'OV': 'Ovarian serous carcinoma',
         'PAAD': 'Pancreatic adenocarcinoma', 'PCPG': 'Phaeochromocytoma / paraganglioma', 'PRAD': 'Prostate adenocarcinoma', 'READ': 'Rectal adenocarcinoma', 'SARC': 'Sarcoma',
         'SKCM': 'Cutaneous melanoma', 'STAD': 'Stomach adenocarcinoma', 'TGCT': 'Testicular germ cell tumour', 'THCA': 'Thyroid carcinoma', 'THYM': 'Thymoma',
         'UCEC': 'Uterine endometrial carcinoma', 'UCS': 'Uterine carcinosarcoma', 'UVM': 'Uveal melanoma'}
INK, MUT, GRID, RED, BLUE, AMB, GRN = '#1a1a1a', '#5a5a5a', '#e9e9e9', '#D1342B', '#2A78D6', '#E0A000', '#0F9D78'
# Ten hues cannot be told apart by colour-blind readers; three validated hues x three shapes can. Red is mesothelioma only.
MARK = {'LUAD': (BLUE, 'o'), 'LUSC': (BLUE, '^'), 'BLCA': (BLUE, 's'), 'PAAD': (AMB, 'o'), 'CHOL': (AMB, '^'), 'SARC': (AMB, 's'), 'KIRC': (GRN, 'o'), 'THYM': (GRN, '^'), 'UVM': (GRN, 's'), 'MESO': (RED, 'o')}
GREYS = ['#c3c7cd', '#d9d3c9', '#aab0b8']      # neighbouring field groups take different tints; identity is by label
TINT = {'COAD': 0, 'READ': 1, 'STAD': 2, 'ESCA': 0, 'HNSC': 1, 'CESC': 2, 'UCEC': 0, 'UCS': 2, 'OV': 1, 'KIRP': 1, 'KICH': 2, 'GBM': 0, 'LGG': 1, 'LAML': 1, 'DLBC': 0, 'SKCM': 0, 'BRCA': 1, 'PRAD': 0, 'THCA': 2, 'LIHC': 1, 'PCPG': 2, 'ACC': 0, 'TGCT': 1}
STAR = dict(marker='*', s=430, color='#111111', edgecolor='white', linewidth=1.4, zorder=12)
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 10.5, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': '#9a9a9a', 'axes.linewidth': .8, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK, 'figure.facecolor': 'white',
                     'legend.frameon': False, 'svg.hashsalt': 'report-figures', 'axes.titlelocation': 'left', 'axes.titleweight': 'bold'})


def table(p):
    EXTRA.append(Path(p)); return pd.read_csv(p, sep='\t')


def parse(s): return {t.split()[1]: int(t.split()[0]) for t in s.split(', ')}


# ---------------------------------------------------------------- compute
def compute_map():
    meta, labels, genes, T, V, _, _, _, _, _, al, _ = OD.load()
    f = table(CR / 'gene_filters.tsv.gz').set_index('gene').retained_level5
    keep = f.index[f]; ix = pd.Series(range(len(genes)), index=genes).loc[keep].to_numpy(); T, V = T[:, ix], V[:, ix]
    sal = table(ROOT / 'results/requant/salmon_gencode_v23_gene_tpm.tsv').set_index('sym').salmon_v23_TPM
    P = sal.groupby([al(g) for g in sal.index]).sum().reindex(keep).to_numpy()[None]; assert np.isfinite(P).all()
    sp = OD.Space(T, np.ones(len(keep), bool), labels); rec = table(CR / 'patient_by_filter_level.tsv'); check = {}
    for tn, v in [('salmon', P), ('vendor', V)]:
        for k, z in sp.query(v).items():
            r = rec[(rec.level == '5 minus capture-shifted') & (rec.table == tn) & (rec.space == k)].iloc[0]
            check[f'{tn}, {k}'] = dict(neighbours=OD.counts(z['lab'][0]), recorded=r.neighbours, d15=float(z['d15'][0]), recorded_d15=float(r.d15))
            assert parse(check[f'{tn}, {k}']['neighbours']) == parse(r.neighbours) and abs(z['d15'][0] - r.d15) < .01, ('DISCREPANCY with recorded neighbours', tn, k, check)
    other = table(ROOT / 'results/cup-meningioma-controls/patient_neighbours.tsv').iloc[0]; assert other.neighbours == '15 MESO' and other.space == 'all'
    ref, q = sp.ref['all'], OD.ranks(P); nn = np.argsort(sp.dist(q, 'all')[0])[:K]; assert (labels[nn] == 'MESO').all()
    runs = {}
    for s in (SEED, 7, 123):
        m = umap.UMAP(random_state=s, transform_seed=s, **UMAP_KW); xy = m.fit_transform(ref); p = m.transform(q)[0]; near = np.argsort(((xy - p) ** 2).sum(1))[:K]
        spread = np.sqrt(((xy[labels == 'MESO'] - np.median(xy[labels == 'MESO'], 0)) ** 2).sum(1))
        runs[s] = dict(xy=xy, p=p, mean15=xy[nn].mean(0), near2d=OD.counts(labels[near]), shared=len(set(near) & set(nn)), gap=float(np.linalg.norm(p - xy[nn].mean(0))), meso_radius=float(np.median(spread)))
        print('UMAP seed', s, {k: v for k, v in runs[s].items() if k != 'xy'}, flush=True)
    return dict(labels=labels, genes=len(keep), n_loader=len(genes), nn=nn, runs=runs, check=check)


def compute_subtype():
    """Section D of capture_robust_map.py for the level-5 genes and the Salmon table, per tumour (that script saves group medians only)."""
    h = pd.read_csv(R / 'hgnc_complete_set.txt', sep='\t', low_memory=False).dropna(subset=['ensembl_gene_id']); e2s = dict(zip(h.ensembl_gene_id, h.symbol))
    def tosym(df): s = pd.Series([e2s.get(g.split('.')[0]) for g in df.index], index=df.index); return df[s.notna().values].groupby(s.dropna().values).sum().T
    meta = pd.read_csv(R / 'tcga-umap/sample_selection.tsv', sep='\t').set_index('th_dataset_id')
    TT = pd.read_csv(R / 'tcga-umap/reference_log2tpm1.tsv.gz', sep='\t', index_col=0).loc[meta.index[meta.project.eq('TCGA-MESO')]]
    H = ['Epithelioid', 'Biphasic', 'Sarcomatoid']
    tl = table(R / 'TCGA_MESO_clinical.tsv').set_index('sampleID').histological_type.reindex(TT.index).map({f'{x} mesothelioma': x for x in H}).fillna('Not specified')
    m = pd.concat([pd.read_csv(R / f'MESOMICS_gene_FPKM_matrix_{q}.csv', index_col=0) for q in ['1_50', '51_100', '101_129']], axis=1); m.columns = m.columns.str.replace('FPKM.', '', regex=False)
    cl = pd.read_excel(R / 'MESOMICS_TableS2-3_SamplesOverview.xlsx', header=2).set_index('Sample'); ids = [v for v in cl.index if v in m and v != 'MESO_054_T']
    MM, ml = tosym(m[ids] / m[ids].sum() * 1e6), cl.loc[ids, 'Type'].map({'MME': H[0], 'MMB': H[1], 'MMS': H[2]})
    GG = tosym(pd.read_csv(R / 'meso-extra/GSE327166_bulkRNA_TPM_matrix.tsv.gz', sep='\t', index_col=0)); gm = pd.read_csv(R / 'meso-extra/GSE327166_bulkRNA_sample_metadata.tsv.gz', sep='\t').set_index('dbgap_id').reindex(GG.index)
    k = gm.index[gm.case_diagnosis.str.startswith('Mesothelioma', na=False) & gm.prox_slide_histology.isin(H)]; GG, gl = GG.loc[k], gm.loc[k].prox_slide_histology
    vendor_genes = set(pd.read_csv(next((ROOT / 'inputs').glob('RNA_*.geneTPM_nodup.csv')), usecols=['Gene']).Gene)
    raws = pd.read_csv(ROOT / 'results/requant/salmon_gencode_v23_gene_tpm.tsv', sep='\t').set_index('sym').salmon_v23_TPM
    aliases = json.loads((ROOT / 'results/hippo/provenance.json').read_text())['aliases']; f = pd.read_csv(CR / 'gene_filters.tsv.gz', sep='\t').set_index('gene').retained_level5; ok = set(f.index[f])
    g = [x for x in sorted(set(MM) & set(TT) & set(GG) & vendor_genes) if aliases.get(x, x) in ok and x in raws.index]
    rk = lambda a: rankdata(a, axis=1) / a.shape[1]; Z = {n: (rk(v[g].to_numpy()), l.to_numpy()) for n, (v, l) in {'TCGA': (TT, tl), 'MESOMICS': (MM, ml), 'GSE327166': (GG, gl)}.items()}
    t = [ttest_ind(x[l == H[0]], x[np.isin(l, H[1:])]).statistic for x, l in (Z['TCGA'], Z['MESOMICS'])]
    o = np.argsort(np.where(np.sign(t[0]) == np.sign(t[1]), np.sign(t[0]) * np.minimum(abs(t[0]), abs(t[1])), 0)); u, d = o[-100:], o[:100]
    sc = lambda x: x[:, u].mean(1) - x[:, d].mean(1); ps = float(sc(rk(raws[g].to_numpy()[None]))[0]); Q = {n: (sc(x), l) for n, (x, l) in Z.items()}
    rec = table(CR / 'subtype_percentiles.tsv'); rec = rec[(rec.universe == L5) & rec.score_genes.str.startswith('genes') & (rec.table == 'salmon')].set_index(['cohort', 'subtype'])
    for (c, s), r in rec.iterrows():
        v = Q[c][0][Q[c][1] == s]; assert len(v) == r.n and abs(np.median(v) - r.median_score) < 1e-4 and abs(ps - r.patient_score) < 1e-4 and int((v < ps).sum()) == r.n_below_patient, ('DISCREPANCY with recorded subtype scores', c, s)
    nl = table(CR / 'subtype_null_patient.tsv'); nl = nl[(nl.universe == L5) & (nl.score == 'full score')]; one = nl[(nl.null == 'A size') & nl.cohort.isin(list(Q))]
    per = {s: '{:.0f}%, {:.0f}% and {:.0f}%'.format(*[z.set_index('cohort').observed_percentile[c] for c in Q]) for s, z in one.groupby('sample')}
    nl = nl[nl.cohort.str.startswith('joint')].set_index(['sample', 'null'])
    info = table(CR / 'subtype_score_info.tsv'); info = info[(info.universe == L5) & info.score_genes.str.startswith('genes')].iloc[0]; assert info.genes == len(g)
    oth = table(CR / 'subtype_axis_other_tumours.tsv').set_index(['source', 'type'])
    return dict(Q=Q, ps=ps, per_cohort=per, genes=len(g), rec=rec, null=nl, auc=float(info.heldout_AUC_E_vs_BS), other=oth, H=H)


# ---------------------------------------------------------------- draw
def peak(q):
    """Densest point of a group: a label there never falls in the gap of a split cluster."""
    return q[np.argmax(gaussian_kde(q.T, .35)(q.T))]


def groups(xy, lab, c):
    """Separate islands of one type holding at least 15% of it, so that a split type is labelled on each island."""
    from sklearn.cluster import DBSCAN
    q = xy[lab == c]; k = DBSCAN(eps=2., min_samples=4).fit_predict(q); big = [q[k == j] for j in sorted(set(k) - {-1}) if (k == j).sum() >= .15 * len(q)]
    return big or [q]


def points(ax, xy, lab, s, alpha=.85):
    for c in sorted(set(lab), key=lambda c: (c in MARK, c == 'MESO')):
        q = xy[lab == c]; col, mk = MARK.get(c, (GREYS[TINT.get(c, 0)], 'o')); ax.scatter(q[:, 0], q[:, 1], s=s * (1.25 if c in MARK else 1), color=col, marker=mk, alpha=alpha, linewidths=.25, edgecolors='white', zorder=3 if c in MARK else 2, rasterized=True)


def fig_map(M):
    from adjustText import adjust_text
    lab, nn, r = M['labels'], M['nn'], M['runs'][SEED]; xy, p = r['xy'], r['p']; n = pd.Series(lab).value_counts()
    f = plt.figure(figsize=(13, 13.4)); ax = f.add_axes([.045, .335, .60, .575]); az = f.add_axes([.69, .624, .295, .286]); ak = f.add_axes([.02, .035, .96, .245]); ak.axis('off')
    f.text(.02, .975, 'Where this tumour falls among 33 cancer types', fontsize=18, weight='bold', va='top')
    f.text(.02, .948, f'RNA expression map of {len(lab):,} TCGA tumours, one point each, built from {M["genes"]:,} assay-robust genes. The map was drawn without this tumour, which was placed on it afterwards.', fontsize=11, color=MUT, va='top')
    points(ax, xy, lab, 17); ax.scatter(*p, **STAR); wh = dict(facecolor='white', alpha=.8, pad=.8, edgecolor='none'); tx, anchor = [], []
    me = xy[lab == 'MESO']; c0 = np.median(me, 0); core = me[((me - c0) ** 2).sum(1) < (5 * r['meso_radius']) ** 2]; near = xy[nn]; box = np.vstack([near, p, core]); lo, hi = box.min(0), box.max(0); w = (hi - lo).max() + 1.6; x0, y0 = (lo + hi) / 2 - w / 2
    ax.set_aspect('equal', 'datalim'); ax.autoscale_view(); f.canvas.draw()
    for c in sorted(NAMES):
        if c == 'MESO': continue
        for q in groups(xy, lab, c): z = peak(q); anchor.append(z); tx.append(ax.text(*z, c, fontsize=10.5, weight='bold' if c in MARK else 'normal', ha='center', va='center', bbox=wh, zorder=8))
    block = np.array([[x0 + i * w / 8, y0 + j * w / 8] for i in range(9) for j in range(9)]); pts = np.vstack([xy[::2], block, block]); np.random.seed(SEED)
    adjust_text(tx, ax=ax, x=pts[:, 0], y=pts[:, 1], target_x=[z[0] for z in anchor], target_y=[z[1] for z in anchor], expand=(1.05, 1.1), force_text=(.25, .35), force_static=(.09, .12), force_pull=(.03, .03), max_move=(12, 12), iter_lim=600, ensure_inside_axes=True, min_arrow_len=14, arrowprops=dict(arrowstyle='-', color='#666666', lw=.7))
    ax.add_patch(Rectangle((x0, y0), w, w, fill=False, ec=INK, lw=1, zorder=9)); ax.set_xlabel('UMAP 1 (arbitrary units)'); ax.set_ylabel('UMAP 2 (arbitrary units)'); ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect('equal', 'datalim')
    ax.set_title('A. All 33 cancer types', fontsize=12.5, pad=8)
    points(az, xy, lab, 42)
    for q in near: az.plot([p[0], q[0]], [p[1], q[1]], color='#444444', lw=.8, alpha=.7, zorder=5)
    az.scatter(near[:, 0], near[:, 1], s=105, facecolor='none', edgecolor=INK, linewidth=1.4, zorder=6); az.scatter(*p, **STAR); az.set_xlim(x0, x0 + w); az.set_ylim(y0, y0 + w); az.set_xticks([]); az.set_yticks([]); az.set_aspect('equal')
    for s in az.spines.values(): s.set_visible(True); s.set_color(INK)
    az.set_title('B. Boxed area, enlarged', fontsize=12.5, pad=8)
    M['zoom'] = dict(x0=x0, y0=y0, w=w, inside=OD.counts(lab[((xy > [x0, y0]) & (xy < [x0 + w, y0 + w])).all(1)]))
    hs = [Line2D([], [], marker='*', ls='', ms=17, color='#111111', mec='white', label='This tumour'), Line2D([], [], marker='o', ls='-', color='#444444', lw=.8, ms=10, mfc='none', mec=INK, mew=1.4, label=f'One of its 15 nearest neighbours,\nmeasured on all {M["genes"]:,} genes, not on\nthe map. All 15 are mesotheliomas.'), Line2D([], [], marker='o', ls='', ms=7.5, color=RED, label='TCGA mesothelioma')]
    az.legend(handles=hs, loc='upper left', bbox_to_anchor=(-.02, -.03), fontsize=10.5, labelspacing=.8, handletextpad=.8, borderpad=0)
    ax.annotate('This tumour', p, xytext=(x0 - 1.2, y0 + w + .6), fontsize=12, weight='bold', bbox=wh, zorder=13, ha='right', va='bottom', arrowprops=dict(arrowstyle='-', color=INK, lw=.9))
    ax.annotate('MESO (mesothelioma)', core[np.argmin(core[:, 1])], xytext=(x0 - .6, y0 - 1.2), fontsize=12, weight='bold', ha='right', va='top', bbox=wh, zorder=11, arrowprops=dict(arrowstyle='-', color=INK, lw=.9))
    ak.set_xlim(0, 4.12); ak.set_ylim(-9.3, 1.2); ak.text(0, 1, 'Key: TCGA abbreviation, cancer type, number of tumours', fontsize=11.5, weight='bold', va='center')
    first = ['MESO', 'LUAD', 'LUSC', 'BLCA', 'PAAD', 'CHOL', 'SARC', 'KIRC', 'THYM', 'UVM']; order = first + [c for c in sorted(NAMES) if c not in first]
    for i, c in enumerate(order):
        x, y = divmod(i, 9); x = [0, .97, 2.11, 3.22][x]; y = -y - .1; col, mk = MARK.get(c, (GREYS[TINT.get(c, 0)], 'o')); ak.scatter(x + .025, y, s=62, color=col, marker=mk, linewidths=0); ak.text(x + .07, y, c, fontsize=10, weight='bold', va='center'); ak.text(x + .26, y, f'{NAMES[c]} ({n[c]})', fontsize=9.6, va='center')
    for t, c in [('SARC', (.80, .80)), ('MESO', (.62, .27))]: az.text(*c, {'SARC': 'Sarcoma', 'MESO': 'Mesothelioma'}[t], transform=az.transAxes, fontsize=11, weight='bold', bbox=wh, ha='center' if t == 'SARC' else 'left', zorder=11)
    f.text(.69, .475, 'How to read this map', fontsize=11.5, weight='bold', va='top'); f.text(.69, .455, 'Tumours with similar gene activity are drawn close\ntogether. Colour and shape mark mesothelioma and\nnine types relevant to this case; the rest are grey\nand named on the map.\n\nDistances and gaps on a two-dimensional map are\nillustrative. The evidence is the neighbour count,\nmeasured on all genes. TCGA has no meningiomas,\nso this map cannot compare against them.', fontsize=10.5, va='top', linespacing=1.4)
    f.savefig(O / 'fig_map_pancancer.png', dpi=300); f.savefig(O / 'fig_map_pancancer.svg', dpi=300, metadata={'Date': None, 'Creator': None}); plt.close(f)


def neighbour_rows():
    d = table(AN / 'same_assay_neighbour_control.tsv'); d = d[d.space == 'all']; s = table(AN / 'sensitivity_neighbours.tsv'); out = {}
    for u, k in [('level 5 (assay-robust, as patient)', 'robust'), ('all genes', 'all')]:
        q = d[d.universe == u]
        for pat, lab in [('patient, Salmon', 'This tumour'), ('Caris hybrid: pancreatic', 'pancreatic'), ('Caris hybrid: rectal', 'rectal')]:
            r = q[q['sample'].str.startswith(pat)]; assert len(r) == 1; r = r.iloc[0]; out[k, lab] = dict(n=parse(r.neighbours_15), genes=int(r.genes), ratio=float(r.ratio_to_TCGA_max))
    old = d[(d.universe == 'level 5 (assay-robust, as patient)') & d['sample'].str.contains('older assay')]
    s = s[(s['map'] == 'M1 TCGA, assay-robust genes') & (s['sample'] == 'patient, Salmon')].set_index('correction').neighbours
    return out, old, s


def fig_neighbours(N):
    COL = {'MESO': RED, 'PAAD': AMB, 'CHOL': '#F0CF7A', 'STAD': '#8f979f', 'COAD': '#b4bac1', 'READ': '#d3d7db', 'ESCA': '#e4ddd0', 'UCEC': '#efefef'}
    f, ax = plt.subplots(2, 1, figsize=(12, 7.6)); f.subplots_adjust(left=.235, right=.985, top=.835, bottom=.10, hspace=.62)
    f.text(.015, .975, 'Cancer types of the 15 most similar TCGA tumours', fontsize=17, weight='bold', va='top'); f.text(.015, .925, 'One square per neighbour. The two control tumours were run on the same assay as this tumour and have a known origin.', fontsize=11, color=MUT, va='top')
    sub = {'This tumour': 'This tumour\nbrain metastasis', 'pancreatic': 'Control: pancreatic\ncancer, same assay', 'rectal': 'Control: rectal\ncancer, same assay'}
    for a, (k, t) in zip(ax, [('robust', 'A. Assay-robust genes (main analysis)'), ('all', 'B. All genes, with no assay filter')]):
        for y, s in enumerate(['This tumour', 'pancreatic', 'rectal']):
            x = 0; r = N[0][k, s]
            for c, v in sorted(r['n'].items(), key=lambda z: (-z[1], z[0])):
                for j in range(v): a.add_patch(Rectangle((x + j + .04, -1.28 * y - .30), .92, .60, fc=COL[c], ec='#8a8a8a', lw=.5))
                nm = {'MESO': 'mesothelioma', 'PAAD': 'pancreas', 'CHOL': 'bile duct', 'STAD': 'stomach', 'COAD': 'colon', 'READ': 'rectum', 'ESCA': 'oesophagus', 'UCEC': 'uterus'}[c]
                a.text(x + v / 2 if v > 1 else x + .5, -1.28 * y + .35, f'{v} {nm}', fontsize=10.3, ha='center', va='bottom'); x += v
        a.set_xlim(0, 15); a.set_ylim(-3.0, .75); a.set_yticks([0, -1.28, -2.56], [sub[s] for s in sub], fontsize=11); a.get_yticklabels()[0].set_weight('bold'); a.set_xticks([0, 5, 10, 15]); a.tick_params(length=0); a.spines['left'].set_visible(False)
        a.set_title(f"{t}: {N[0][k, 'This tumour']['genes']:,} genes", fontsize=12.5, pad=10)
    ax[1].set_xlabel('Number of nearest neighbours (of 15)')
    f.savefig(O / 'fig_neighbours.png', dpi=300); plt.close(f)


def fig_subtype(S):
    H, col = S['H'], dict(zip(S['H'], [BLUE, AMB, GRN])); f, ax = plt.subplots(1, 3, figsize=(12, 7.2), sharey=True); f.subplots_adjust(left=.085, right=.985, top=.80, bottom=.235, wspace=.07); rg = np.random.default_rng(SEED)
    f.text(.015, .975, 'Position on the epithelioid–sarcomatoid axis of mesothelioma', fontsize=17, weight='bold', va='top'); f.text(.015, .925, 'Each point is one mesothelioma, grouped by its recorded histology. Bars are medians. The dashed line is this tumour.', fontsize=11, color=MUT, va='top')
    for a, (c, t) in zip(ax, [('TCGA', 'TCGA\n(used to choose the genes)'), ('MESOMICS', 'MESOMICS\n(used to choose the genes)'), ('GSE327166', 'GSE327166\n(not used to choose the genes)')]):
        v, l = S['Q'][c]; tk = []
        for i, s in enumerate(H):
            z = v[l == s]; b = int((z < S['ps']).sum()); a.scatter(i + rg.uniform(-.24, .24, len(z)), z, s=26, color=col[s], alpha=.75, lw=.3, edgecolor='white', zorder=3); a.plot([i - .34, i + .34], [np.median(z)] * 2, color=INK, lw=2.2, zorder=4); tk.append(f'{s}\nn = {len(z)}'); a.text(i, -.375, f'{b} of {len(z)}', ha='center', fontsize=10.5)
        a.axhline(S['ps'], color=INK, ls=(0, (5, 3)), lw=1.4, zorder=2); a.scatter(2.62, S['ps'], **{**STAR, 's': 330}, clip_on=False); a.set_xlim(-.5, 2.75); a.set_ylim(-.41, .47); a.set_yticks(np.arange(-.3, .41, .1)); a.set_xticks(range(3), tk, fontsize=10.5); a.tick_params(length=0); a.grid(axis='y', color=GRID); a.set_axisbelow(True); a.set_title(t, fontsize=11.5)
        a.text(-.45, -.335, 'Scoring below this tumour:', fontsize=9.5, color=MUT)
    ax[0].text(-.45, S['ps'] - .012, 'This tumour', fontsize=10.5, weight='bold', va='top'); ax[0].set_ylabel('Subtype score\n(sarcomatoid-like  ←      →  epithelioid-like)')
    p = S['null'].loc['patient, Salmon']; g = lambda k: f'{p.empirical_p[k]:.2f}'
    f.text(.015, .115, 'Would an arbitrary gene set place this tumour as low?', fontsize=11.5, weight='bold', va='top')
    f.text(.015, .085, f"In 5,000 random gene sets of the same size, p = {g('A size')} across the three cohorts together; matched for expression, p = {g('B1 expression')}; matched for expression and assay shift,\np = {g('B2 expression+shift')}. "
           f"The smallest p this test could return here is {p.lowest_attainable_p[NULL3].min():.2f} to {p.lowest_attainable_p[NULL3].max():.2f}. The position is not distinguishable from that of random gene sets at p ≤ 0.05.", fontsize=10.5, va='top', linespacing=1.4)
    f.savefig(O / 'fig_subtype.png', dpi=300); plt.close(f)


NULL3 = ['A size', 'B1 expression', 'B2 expression+shift']


# ---------------------------------------------------------------- captions and manifest
def captions(M, N, S):
    n = pd.Series(M['labels']).value_counts(); r0 = M['runs'][SEED]; f3 = lambda x: f'{x:.2f}'; rec = table(CR / 'patient_by_filter_level.tsv'); L5M = '5 minus capture-shifted'
    q = rec[(rec.level == L5M) & (rec.table == 'salmon')].set_index('space'); tc = table(CR / 'tcga_label_control.tsv'); tc = tc[(tc.level == L5M) & (tc.space == 'all')].iloc[0]
    cal = table(CR / 'calibration_summary.tsv'); men = cal[(cal.level == L5M) & (cal.space == 'all') & (cal.subset == 'all') & cal.cohort.str.contains('meningioma')]; assert len(men) == 2
    cup = table(ROOT / 'results/cup-meningioma-controls/patient_neighbours.tsv'); cup = cup[(cup.reference == 'TCGA + meningioma + CUP') & (cup.table == 'salmon') & (cup.space == 'all')].iloc[0]
    rows, old, sens = N; g = lambda k, s: rows[k, s]; P = S['null']; pp = S['per_cohort']; me, pc = 'patient, Salmon', 'other Caris patient (pancreatic), Salmon'; o = S['other']; b = S['rec'].iloc[0]
    say = lambda t: ', '.join(f'{v} {NAMES[c].split(" (")[0].lower()}' for c, v in sorted(parse(t).items(), key=lambda z: -z[1])); own = old[old.neighbours_15.str.fullmatch('15 (THCA|PRAD)')]; assert (old.n_MESO == 0).all() and len(own) == 10 and len(old) == 12
    nm = int((M['labels'] == 'MESO').sum()); epi = [f"{int(S['rec'].n_below_patient[c, h])} of {int(S['rec'].n[c, h])}" for h in S['H'] for c in S['Q']]
    t = f"""# Figure captions

## Figure 1. Where this tumour falls among 33 cancer types (`fig_map_pancancer`)

**What is plotted.** Each point is one of {len(M['labels']):,} tumours from The Cancer Genome Atlas (TCGA), covering 33 cancer types, {n.min()} to {n.max()} tumours per type (counts in the key; large types were capped at 100). Mesothelioma (n = {nm}) is red. Nine other types relevant to this case have their own colour and shape. The remaining 23 are grey and named on the map; a type that forms two islands is named on both. The star is this tumour. Panel B enlarges the boxed area.

**How the map was made.** Expression values were converted to ranks within each tumour, using {M['genes']:,} genes left after removing those most affected by the sequencing assay. The gene filter came from external gene lists and reference cohorts, not from this tumour. The map (UMAP, {K} neighbours) was fitted to the TCGA tumours only. This tumour was then placed with the fitted map's own projection step, which starts from its {K} nearest TCGA tumours and leaves every other point where it was.

**What the rings mean.** Rings and lines mark the {K} TCGA tumours nearest to this one, measured across all {M['genes']:,} genes and not on the map. All {K} are mesotheliomas. Using the 2,000 most variable genes gives {q.neighbours['var2000'].replace(' MESO', '')} of 15; using 50 principal components gives {q.n_MESO['pca50']} of 15 (the other is a chromophobe kidney tumour). The sequencing vendor's own expression table gives the same three counts.

**Controls.** Run through the same method, each leaving itself out, {tc.top_label_correct:.0%} of TCGA tumours have their own type as the commonest neighbour ({tc.MESO_top_label_correct:.0%} of mesotheliomas). Of {len(M['labels']) - nm:,} TCGA tumours of other types, {int(tc.nonMESO_with_MESO_majority)} have mostly mesothelioma neighbours (8 or more of 15).

**Limits.**

- A two-dimensional map is an illustration. Distances, gaps and island shapes change with settings: across three random seeds, {'{}, {} and {}'.format(*[parse(v['near2d'])['MESO'] for v in M['runs'].values()])} of the {K} points closest to the star on the map are mesotheliomas. The evidence is the neighbour count across all genes.
- This tumour is preserved in formalin and was sequenced by exome capture with extra depth on about 720 panel genes. TCGA tumours were fresh-frozen and sequenced by a different method. Even on the filtered genes, its distance to its 15th neighbour is {f3(q.ratio_to_TCGA_max['all'])} times the largest seen for any TCGA tumour.
- TCGA contains no meningiomas. On this reference, {' and '.join(f'{int(x.n_MESO_majority)} of {int(x.n)}' for x in men.itertuples())} meningiomas in two separate cohorts also have mostly mesothelioma neighbours. When meningiomas and cancers of unknown primary are added to the reference ({int(cup.reference_n):,} tumours), this tumour's 15 nearest remain {int(cup.n_MESO)} of 15 mesothelioma, and the first meningioma is at rank {int(cup.first_meningioma_rank)}.
- Nearest neighbours show resemblance. They are not a probability of diagnosis.

## Figure 2. Cancer types of the 15 most similar TCGA tumours (`fig_neighbours`)

**What is plotted.** Each square is one of the {K} TCGA tumours nearest to the sample named on the left, from the same {len(M['labels']):,}-tumour reference. Colours group the squares; the labels give the type and count. The two controls are public tumours of known origin, one pancreatic and one rectal, run on the same hybrid assay as this tumour. Panel A uses the {g('robust', 'This tumour')['genes']:,} assay-robust genes of the recorded control comparison ({M['genes'] - g('robust', 'This tumour')['genes']} fewer than Figure 1). Panel B uses {g('all', 'This tumour')['genes']:,} genes with no assay filter.

**Result.** On assay-robust genes this tumour has 15 mesothelioma neighbours of 15, and neither control has any. The rectal control has only rectal and colon neighbours. The pancreatic control has {g('robust', 'pancreatic')['n']['PAAD']} pancreatic and {g('robust', 'pancreatic')['n']['CHOL']} bile duct neighbours; the other {15 - g('robust', 'pancreatic')['n']['PAAD'] - g('robust', 'pancreatic')['n']['CHOL']} are stomach and colon. With no filter, this tumour has {g('all', 'This tumour')['n']['MESO']} of 15, and the pancreatic control has {g('all', 'pancreatic')['n']['PAAD']} pancreatic neighbour of 15.

**Limits.**

- Two same-assay controls, both digestive-tract cancers, cannot show how often the assay misplaces other tumour types.
- Twelve further samples from an older assay of the same vendor also have no mesothelioma neighbours. Ten of them (eight thyroid, two prostate) have 15 of 15 neighbours of their own type. The other two, a neuroendocrine prostate brain metastasis and a lung tumour, have mixed neighbours.
- The count depends on how the assay is handled. Trial corrections were learned from the two controls; none passed its accuracy test, and they pull samples towards the tumour they were learned from. Applied to this tumour, the two-control correction gives {say(sens['b Caris hybrid'])}. The pancreatic control alone gives {say(sens['d1 pancreatic alone'])}. Over-applying the two-control correction twofold gives {say(sens['b x2'])}. A generic capture correction leaves 15 mesothelioma.
- Distance to the 15th neighbour, relative to the largest for any TCGA tumour: this tumour {f3(g('robust', 'This tumour')['ratio'])}, pancreatic control {f3(g('robust', 'pancreatic')['ratio'])}, rectal control {f3(g('robust', 'rectal')['ratio'])} (panel A).

## Figure 3. Position on the epithelioid–sarcomatoid axis of mesothelioma (`fig_subtype`)

**What is plotted.** Each point is one mesothelioma from TCGA, MESOMICS or GSE327166, grouped by its recorded histology (n under each group). Five TCGA mesotheliomas with no specified subtype are not shown. Black bars are medians. The star and dashed line mark this tumour (score {f3(S['ps'])}). The counts at the bottom give how many tumours in each group score below it.

**The score.** Mean expression rank of 100 genes higher in epithelioid tumours, minus the mean rank of 100 genes lower in them, within {S['genes']:,} assay-robust genes. High means epithelioid-like. The genes were chosen in TCGA and MESOMICS. GSE327166 played no part in choosing them, and there the score separates epithelioid from biphasic plus sarcomatoid tumours with an AUC of {f3(S['auc'])} (0.5 is chance, 1 is perfect).

**Result.** Tumours scoring below this one, in the order TCGA, MESOMICS, GSE327166: epithelioid {', '.join(epi[:3])}; biphasic {', '.join(epi[3:6])}; sarcomatoid {', '.join(epi[6:])}. This tumour lies between the biphasic and sarcomatoid medians in all three cohorts. Resampling the score genes gives a 95% interval of {f3(b.score_boot_lo)} to {f3(b.score_boot_hi)}.

**Would an arbitrary gene set do the same?** Each test drew 5,000 random gene sets of the same size and compared this tumour's weakest cohort with each set's weakest cohort. The p-values are {f3(P.empirical_p[me, 'A size'])} (size only), {f3(P.empirical_p[me, 'B1 expression'])} (also matched for expression), {f3(P.empirical_p[me, 'B2 expression+shift'])} (also matched for assay shift) and {f3(P.empirical_p[me, 'C poles shuffled'])} (the real genes with their two groups shuffled). The rule set beforehand was p ≤ 0.05 in the first three, and it was not met. The test could not have met it: the smallest p it could return for this tumour is {f3(P.lowest_attainable_p[me].min())} to {f3(P.lowest_attainable_p[me].max())}.

**Limits.**

- The score does not identify mesothelioma. {o.share_at_or_below_patient['TCGA', 'all non-MESO']:.0%} of {int(o.n['TCGA', 'all non-MESO']):,} TCGA tumours of other types score as low or lower, including {o.share_at_or_below_patient['TCGA', 'SARC']:.0%} of sarcomas and {o.share_at_or_below_patient['TCGA', 'LUAD']:.0%} of lung adenocarcinomas.
- In the three cohorts, {pp[pc]} of epithelioid tumours score below the same-assay pancreatic control, against {pp[me]} for this tumour. This is one control of a different cancer.
- The axis was learned from mesotheliomas sequenced by other methods, and this is a brain metastasis. The figure does not assign a pathology subtype.

## Data sources

TCGA expression: UCSC Treehouse/Toil RSEM values, log2(TPM + 1). MESOMICS: published gene FPKM matrix, rescaled to TPM. GSE327166: GEO bulk RNA TPM matrix. This tumour: RNA reads quantified with Salmon (GENCODE v23). Neighbour distance is Euclidean on within-sample ranks. Figures and captions are produced by `analysis/report_figures.py`, which stops if its neighbour counts or subtype scores differ from the recorded result tables.
"""
    assert not re.search(r'TN\d\d', t); (O / 'captions.md').write_text(t)


def manifest(M, N, S):
    seen, inputs = set(), []
    for p in [*OD.INPUTS, *EXTRA]:
        rel = str(Path(p).relative_to(ROOT)); rel = "inputs/ (this tumour's vendor gene table; file name withheld)" if rel.startswith('inputs/') else rel
        if rel not in seen: seen.add(rel); inputs.append(rel)
    j = dict(script='analysis/report_figures.py', command='.venv/bin/python analysis/report_figures.py', network=False, inputs=inputs,
             gene_sets=dict(map_and_neighbours=M['genes'], neighbour_controls_table=N[0]['robust', 'This tumour']['genes'], subtype_axis_universe=S['genes'], subtype_axis_score=[100, 100]), neighbours=K, seeds=dict(umap_shown=SEED, umap_checked=[s for s in M['runs'] if s != SEED], label_layout_and_jitter=SEED), umap=UMAP_KW,
             placement='umap transform() on a map fitted to TCGA only; same rank space, metric and 15 neighbours as the neighbour count',
             placement_check={str(s): dict(tumour_xy=[round(float(v), 3) for v in r['p']], mean_of_15_neighbours_xy=[round(float(v), 3) for v in r['mean15']], distance_between_the_two=round(r['gap'], 3), median_distance_of_mesotheliomas_from_their_centre=round(r['meso_radius'], 3), nearest_15_points_in_2D=r['near2d']) for s, r in M['runs'].items()},
             neighbour_check_against_recorded_tables=M['check'], versions=dict(python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__, sklearn=sklearn.__version__, umap=umap.__version__, matplotlib=matplotlib.__version__),
             outputs=['fig_map_pancancer.png', 'fig_map_pancancer.svg', 'fig_neighbours.png', 'fig_subtype.png', 'captions.md'])
    t = json.dumps(j, indent=2); assert not re.search(r'TN\d\d', t) and str(ROOT) not in t; (O / 'manifest.json').write_text(t)


if __name__ == '__main__':
    O.mkdir(parents=True, exist_ok=True); M = compute_map(); N = neighbour_rows(); S = compute_subtype()
    fig_map(M); fig_neighbours(N); fig_subtype(S); captions(M, N, S); manifest(M, N, S)
