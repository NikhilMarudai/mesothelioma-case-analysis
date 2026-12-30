"""Genome-wide LOH / copy-number pattern of the patient tumour versus TCGA, by tumour type.

Run from the project root:  .venv/bin/python analysis/loh_lineage.py
Public references are cached in references/loh/; every output goes to results/loh-lineage/.
Only public identifiers and gene IDs are sent over the network. The patient table is embedded below.
Resemblance, not diagnosis. No threshold or feature here was chosen from the patient's values.
"""
import gzip, hashlib, io, json, platform, tarfile, time
from pathlib import Path
import numpy as np, pandas as pd, requests, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.spatial.distance import cdist
from scipy.stats import hypergeom

SEED = 41
REF, OUT = Path('references/loh'), Path('results/loh-lineage')
MIN_EVENT = 3_000_000      # OncoScan report resolution; applied to TCGA too
HIGH = 0.70                # "most of the genome" cut given in the brief; 0.5/0.6/0.8 also tabulated
ARM_MAJ = 0.80             # an arm takes a state's name if that state covers >=80% of it, else "mixed"
REL_LO, REL_HI = 0.75, 1.25  # copy relative to sample ploidy: below = loss, above = gain
KS, K = (15, 50, 100), 15  # 15 = the neighbourhood size already used in notes/tcga-umap.md
CHROMS = [str(c) for c in range(1, 23)]
ACRO = {'13', '14', '15', '21', '22'}
ASCAT_SHA = '23bfcc2e076213b5cfe786f6a9e59542e11d1535'
ASCAT = f'https://raw.githubusercontent.com/VanLoo-lab/ascat/{ASCAT_SHA}/ReleasedData/TCGA_SNP6_hg19/'
FILES = {
    'ascat_segments.tar.gz': ASCAT + 'segments.tar.gz',
    'ascat_summary.hg19.tsv': ASCAT + 'summary.ascatv3TCGA.penalty70.hg19.tsv',
    'ascat_README.md': ASCAT + 'README.md',
    'TCGA_mastercalls.abs_segtabs.fixed.txt': 'https://api.gdc.cancer.gov/data/0f4f5701-7b61-41ae-bda9-2805d1ca9781',
    'TCGA_mastercalls.abs_tables_JSedit.fixed.txt': 'https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5',
    'cytoBand.hg19.txt.gz': 'https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cytoBand.txt.gz',
}
CBIO = 'https://www.cbioportal.org/api'
GENES = {'BAP1': 8314, 'TP53': 7157, 'NF2': 4771, 'SETDB1': 9869}
STUDIES = ['acc','blca','brca','cesc','chol','coadread','dlbc','esca','gbm','hnsc','kich','kirc','kirp','laml','lgg',
           'lihc','luad','lusc','meso','ov','paad','pcpg','prad','sarc','skcm','stad','tgct','thca','thym','ucec','ucs','uvm']
# hg19 gene bodies
LOCI = {'CDKN2A': ('9', 21967751, 21994490), 'BAP1': ('3', 52435024, 52444009), 'NF2': ('22', 29999545, 30094589)}
FOCUS = ['MESO', 'LUSC', 'LUAD', 'BLCA', 'KIRC', 'KICH', 'ACC', 'SARC', 'THYM', 'CHOL', 'UCS']

# ---- Patient: OncoScan report, hg19, Mb. (chrom, start, end, major, minor). None = arm/chromosome limit.
# hmz -> 2+0; x1-2 (loss) -> 1+0; gain -> 2+1 unless the report gives x3-4 (then midpoint 2.5+1).
# Gains are reported without "hmz", so they are taken as retaining heterozygosity (tested in a bound below).
# Everything unlisted is taken as 1+1. Overlaps in the report (7p 52.0-52.4) go to the earlier-listed event.
PATIENT = [
    ('1','p',None,None,1,0), ('2','w',None,None,2,0), ('3','p',None,None,1,0), ('3','q',None,None,2,0), ('4','w',None,None,1,0),
    ('5','x',0,46.4,2,1), ('5','x',49.5,110.6,1,0), ('5','x',110.8,127.3,2,1), ('5','x',127.3,156.9,1,0), ('5','x',156.9,180.915,2,1),
    ('6','p',None,None,2,1), ('6','q',None,None,1,0), ('7','x',52.0,62.2,2,1), ('7','x',0,52.0,2,0), ('7','x',62.5,109.1,2,0),
    ('7','x',109.3,159.138,1,0), ('8','x',0.2,41.3,1,0), ('8','x',41.4,146.364,2,0), ('9','x',0.2,14.4,1,0), ('9','x',14.5,21.1,2,1),
    ('9','x',21.1,29.5,1,0), ('9','x',29.8,141.213,2,0), ('10','p',None,None,1,0), ('10','q',None,None,2,0), ('11','w',None,None,2,0),
    ('12','w',None,None,2,0), ('13','w',None,None,1,0), ('14','w',None,None,2,1), ('15','w',None,None,2,0), ('16','w',None,None,2,0),
    ('17','x',0.4,22.2,1,0), ('17','q',None,None,2,0), ('19','x',0.2,16.0,2,0), ('19','x',16.0,21.1,2,1), ('19','x',21.1,28.1,2.5,1),
    ('19','x',28.1,54.4,2,1), ('20','w',None,None,2,0), ('21','w',None,None,2,0), ('22','x',33.7,46.9,2,0)]


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''): h.update(b)
    return h.hexdigest()

def fetch():
    """Download once; keep the first download date and hash, and fail if a cached file no longer matches."""
    REF.mkdir(parents=True, exist_ok=True)
    mp = REF / 'download_manifest.json'
    man = json.loads(mp.read_text()) if mp.exists() else {}
    def record(name, url):
        p = REF / name
        man[name] = dict(url=url, bytes=p.stat().st_size, sha256=sha(p), downloaded=time.strftime('%Y-%m-%d'))
        mp.write_text(json.dumps(man, indent=1))
    for name, url in FILES.items():
        if not (REF / name).exists() or name not in man:
            print('download', name, flush=True)
            with requests.get(url, stream=True, timeout=600) as r:
                r.raise_for_status()
                with open(REF / (name + '.part'), 'wb') as f:
                    for b in r.iter_content(1 << 20): f.write(b)
            (REF / (name + '.part')).rename(REF / name); record(name, url)
    S = requests.Session()
    def get(u, **kw):
        for i in range(4):
            r = S.get(CBIO + u, params=kw, timeout=120)
            if r.ok: return r.json()
            time.sleep(3 * (i + 1))
        r.raise_for_status()
    if not (REF / 'cbioportal_mutations.tsv').exists():
        rows, seq = [], []
        for s in STUDIES:
            sid = f'{s}_tcga_pan_can_atlas_2018'
            seq += [(s, i) for i in get(f'/sample-lists/{sid}_sequenced')['sampleIds']]
            for g, e in GENES.items():
                rows += [(s, m['sampleId'], g, m.get('proteinChange'), m.get('mutationType')) for m in
                         get(f'/molecular-profiles/{sid}_mutations/mutations', sampleListId=f'{sid}_sequenced', entrezGeneId=e, projection='SUMMARY')]
        pd.DataFrame(seq, columns=['study', 'sample']).sort_values(['study', 'sample']).to_csv(REF / 'cbioportal_sequenced.tsv', sep='\t', index=False)
        pd.DataFrame(rows, columns=['study', 'sample', 'gene', 'protein', 'type']).sort_values(['study', 'sample', 'gene', 'protein']).to_csv(REF / 'cbioportal_mutations.tsv', sep='\t', index=False)
        for n in ('cbioportal_sequenced.tsv', 'cbioportal_mutations.tsv'): record(n, CBIO + ' (PanCanAtlas 2018 studies; BAP1, TP53, NF2, SETDB1)')
    if not (REF / 'cbioportal_histology.tsv').exists():
        rows = []
        for s in STUDIES:
            rows += [(s, d['sampleId'], d['value']) for d in get(f'/studies/{s}_tcga_pan_can_atlas_2018/clinical-data', clinicalDataType='SAMPLE',
                                                                attributeId='CANCER_TYPE_DETAILED', projection='SUMMARY', pageSize=100000)]
        pd.DataFrame(rows, columns=['study', 'sample', 'histology']).sort_values(['study', 'sample']).to_csv(REF / 'cbioportal_histology.tsv', sep='\t', index=False)
        record('cbioportal_histology.tsv', CBIO + ' (attribute CANCER_TYPE_DETAILED)')
    for n, m in man.items():
        assert sha(REF / n) == m['sha256'], f'{n} changed since download'
    return man


# ---- Genome geometry and segment handling
def arm_table():
    """Callable arms: cytobands excluding centromere (acen), heterochromatin (gvar), stalks and acrocentric p arms."""
    b = pd.read_csv(REF / 'cytoBand.hg19.txt.gz', sep='\t', header=None, names=['c', 's', 'e', 'band', 'stain'])
    b['c'] = b.c.str[3:]
    b = b[b.c.isin(CHROMS)]
    rows = []
    for c in CHROMS:
        for a in 'pq':
            if a == 'p' and c in ACRO: continue
            x = b[(b.c == c) & b.band.str.startswith(a) & ~b.stain.isin(['acen', 'gvar', 'stalk'])]
            rows.append((c + a, c, a, x.s.min(), x.e.max()))
    A = pd.DataFrame(rows, columns=['arm', 'chrom', 'side', 'start', 'end'])
    A['length'] = A.end - A.start
    return A

def smooth(d):
    """Join touching segments of equal state, drop those under 3 Mb, join again. Dropped bases leave the denominator."""
    def join(d):
        k = (d[['sample', 'chrom', 'major', 'minor']] != d[['sample', 'chrom', 'major', 'minor']].shift()).any(axis=1).cumsum()
        return d.groupby(k, sort=False).agg(sample=('sample', 'first'), chrom=('chrom', 'first'), start=('start', 'min'),
                                            end=('end', 'max'), major=('major', 'first'), minor=('minor', 'first')).reset_index(drop=True)
    d = join(d.sort_values(['sample', 'chrom', 'start'], kind='stable'))
    return join(d[d.end - d.start >= MIN_EVENT])

def load_ascat():
    parts = []
    with tarfile.open(REF / 'ascat_segments.tar.gz') as t:
        for m in t:
            if m.isfile() and m.name.endswith('.segments.txt'):
                parts.append(t.extractfile(m).read().split(b'\n', 1)[1])
    d = pd.read_csv(io.BytesIO(b'\n'.join(p.strip() for p in parts if p.strip())), sep='\t', header=None, dtype={1: str},
                    names=['sample', 'chrom', 'start', 'end', 'nA', 'nB'])
    d['major'], d['minor'] = d[['nA', 'nB']].max(axis=1).astype(float), d[['nA', 'nB']].min(axis=1).astype(float)
    return d[d.chrom.isin(CHROMS)]

def load_absolute():
    d = pd.read_csv(REF / 'TCGA_mastercalls.abs_segtabs.fixed.txt', sep='\t',
                    usecols=['Sample', 'Chromosome', 'Start', 'End', 'Modal_HSCN_1', 'Modal_HSCN_2']).dropna()
    d.columns = ['sample', 'chrom', 'start', 'end', 'nA', 'nB']
    d['chrom'] = d.chrom.astype(int).astype(str)
    d['major'], d['minor'] = d[['nA', 'nB']].max(axis=1), d[['nA', 'nB']].min(axis=1)
    return d[d.chrom.isin(CHROMS)]

def patient_segments(A, gains_loh=False):
    lim = A.groupby('chrom').agg(s=('start', 'min'), e=('end', 'max'))
    rows = []
    for c, side, s, e, M, m in PATIENT:
        if side == 'w': s, e = lim.loc[c]
        elif side in 'pq':
            r = A[A.arm == c + side].iloc[0]; s, e = r.start, r.end
        else: s, e = s * 1e6, e * 1e6
        if gains_loh and M + m > 2: M, m = M + m, 0
        rows.append((c, float(s), float(e), float(M), float(m)))
    full = []
    for c in CHROMS:                      # fill everything unlisted with 1+1
        pos, end = lim.loc[c]
        for _, s, e, M, m in sorted(r for r in rows if r[0] == c):
            if s > pos: full.append((c, pos, s, 1., 1.))
            full.append((c, s, e, M, m)); pos = max(pos, e)
        if pos < end: full.append((c, pos, end, 1., 1.))
    d = pd.DataFrame(full, columns=['chrom', 'start', 'end', 'major', 'minor'])
    d.insert(0, 'sample', 'PATIENT')
    return d

def on_arms(d, A):
    x = d.merge(A[['arm', 'chrom', 'start', 'end']], on='chrom', suffixes=('', '_a'))
    x['bp'] = np.minimum(x.end, x.end_a) - np.maximum(x.start, x.start_a)
    return x[x.bp > 0]

STATES = ['het_neutral', 'loss_LOH', 'cn_neutral_LOH', 'gain_LOH', 'gain_noLOH', 'loss_noLOH', 'homdel']
def featurise(d, A):
    """Per-sample genome summaries, and per-arm matrices (LOH fraction, log2 copy/ploidy, state fractions)."""
    x = on_arms(d, A).copy()
    x['cn'], x['loh'] = x.major + x.minor, (x.minor == 0) & (x.major > 0)
    g = x.groupby('sample')
    S = pd.DataFrame({'covered_bp': g.bp.sum()})
    w = lambda c: (x.bp * c).groupby(x['sample']).sum() / S.covered_bp
    S['ploidy'], S['loh'] = w(x.cn), w(x.loh)
    S['cnloh_abs2'], S['loh_cn1'] = w(x.loh & (x.cn == 2)), w(x.loh & (x.cn == 1))
    rel = x.cn / x['sample'].map(S.ploidy)
    cls = np.select([x.cn == 0, x.loh & (rel < REL_LO), x.loh & (rel > REL_HI), x.loh, rel > REL_HI, rel < REL_LO],
                    ['homdel', 'loss_LOH', 'gain_LOH', 'cn_neutral_LOH', 'gain_noLOH', 'loss_noLOH'], 'het_neutral')
    for s in STATES: S['rel_' + s] = w(cls == s)
    het = x.minor > 0
    S['het22_share'] = (x.bp * (het & (x.minor >= 2))).groupby(x['sample']).sum() / (x.bp * het).groupby(x['sample']).sum()
    x['lb'], x['cb'], x['cls'] = x.bp * x.loh, x.bp * np.log2(np.maximum(rel, 0.25)).clip(-1, 1), cls
    x['ab'] = x.bp * np.sign(x.cn - 2)
    p = x.pivot_table(index='sample', columns='arm', values=['bp', 'lb', 'cb', 'ab'], aggfunc='sum')
    arms = list(A.arm)
    bp = p['bp'].reindex(columns=arms)
    # An arm with no surviving segment (rare) takes the sample's genome-wide value for LOH and 0 for copy.
    L = (p['lb'].reindex(columns=arms) / bp).apply(lambda c: c.fillna(S.loh.reindex(c.index)))
    C = (p['cb'].reindex(columns=arms) / bp).fillna(0)
    B = (p['ab'].reindex(columns=arms) / bp).fillna(0)
    F = x.groupby(['sample', 'arm', 'cls']).bp.sum().unstack(fill_value=0).reindex(columns=STATES, fill_value=0)
    F = F.div(F.sum(axis=1), axis=0)
    return S, L, C, B, F

def arm_state(F):
    return F.idxmax(axis=1).where(F.max(axis=1) >= ARM_MAJ, 'mixed')

def views(L, C, B, A):
    """Primary: mean over arms of 0.5*|dLOH| + 0.5*|dlog2(copy/ploidy)|/2, so LOH and copy number count equally and separately.
    log2(copy/ploidy) is what an array measures and does not change if every copy count is doubled."""
    ln = (A.length / A.length.sum()).values * len(A)
    LOH, CP, AB = L.values, C.values / 2, B.values / 2
    return {'primary': np.hstack([LOH, CP]) / 2, 'LOH_only': LOH, 'copy_only': CP,
            'length_weighted': np.hstack([LOH * ln, CP * ln]) / 2, 'absolute_sign_copy': np.hstack([LOH, AB]) / 2}

def neighbours(X, k):
    out, dk = np.empty((len(X), k), int), np.empty(len(X))
    for i in range(0, len(X), 500):
        D = cdist(X[i:i + 500], X, 'cityblock')
        D[np.arange(len(D)), np.arange(i, i + len(D))] = np.inf
        o = np.argsort(D, axis=1, kind='stable')[:, :k]
        out[i:i + 500] = o; dk[i:i + 500] = D[np.arange(len(D)), o[:, -1]]
    return out, dk

def vote(lab_nb, types, n):
    """Neighbour counts divided by class size, so common tumour types do not win by abundance."""
    return np.stack([(lab_nb == t).sum(axis=1) / n[t] for t in types], axis=1)

def recovery(X, lab, types, loh, rng, tag, perms=200):
    n = {t: int((lab == t).sum()) for t in types}
    nb, dk = neighbours(X, K)
    V = vote(lab[nb], types, n)
    order = np.argsort(-V, axis=1, kind='stable'); T = np.array(types)
    true = np.array([types.index(t) for t in lab])
    rank = (order == true[:, None]).argmax(axis=1) + 1
    share = (lab[nb] == lab[:, None]).mean(axis=1)
    pred = T[order[:, 0]]
    rows = []
    def summarise(name, m):
        if m.sum(): rows.append(dict(view=tag, group=name, n=int(m.sum()), same_type_neighbour_share=share[m].mean(), top1_vote=(rank[m] == 1).mean(),
                                     top3_vote=(rank[m] <= 3).mean(), nearest_single=(lab[nb[m, 0]] == lab[m]).mean()))
    allm = np.ones(len(lab), bool)
    summarise('ALL', allm)
    for lo, hi in ((0, .1), (.1, .3), (.3, .5), (.5, .7), (.7, 1.01)): summarise(f'LOH {lo:.1f}-{min(hi, 1):.1f}', (loh >= lo) & (loh < hi))
    for t in types: summarise(t, lab == t)
    R = pd.DataFrame(rows)
    # Permutation baseline: shuffle labels over the fixed neighbour graph.
    ps, pt, ph = [], [], []
    hm = loh >= HIGH
    for _ in range(perms):
        q = rng.permutation(lab); vq = vote(q[nb], types, n)
        r1 = T[np.argmax(vq, axis=1)] == q
        ps.append((q[nb] == q[:, None]).mean()); pt.append(r1.mean()); ph.append(r1[hm].mean())
    R['perm_mean_same_type_share'], R['perm_mean_top1'] = np.nan, np.nan
    R.loc[R.group == 'ALL', ['perm_mean_same_type_share', 'perm_mean_top1']] = np.mean(ps), np.mean(pt)
    R.loc[R.group == 'LOH 0.7-1.0', 'perm_mean_top1'] = np.mean(ph)
    for t in types: R.loc[R.group == t, 'perm_mean_same_type_share'] = (n[t] - 1) / (len(lab) - 1)
    bal = R[R.group.isin(types)].top1_vote.mean()
    R['balanced_top1'] = np.where(R.group == 'ALL', bal, np.nan)
    return R, nb, dk, pred, rank


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    save = lambda d, n, **k: d.to_csv(OUT / n, sep='\t', index=k.pop('index', False), float_format='%.5g')
    man = fetch()
    rng = np.random.default_rng(SEED)
    A = arm_table(); arms = list(A.arm); save(A, 'arm_definitions.tsv')
    info = pd.read_csv(REF / 'ascat_summary.hg19.tsv', sep='\t').set_index('name')
    hist = pd.read_csv(REF / 'cbioportal_histology.tsv', sep='\t'); hist['pt'] = hist['sample'].str[:12]
    hist = hist.drop_duplicates('pt').set_index('pt').histology

    # ---- 1. Patient encoding
    P0 = patient_segments(A)
    pS, pL, pC, pB, pF = featurise(P0, A)
    pub = patient_segments(A, True); uS = featurise(pub, A)[0]
    pt = pS.iloc[0]; ploh = pt.loh
    F1 = pF.loc['PATIENT'].reindex(arms)
    # Absolute-coded arm states for the patient (relative and absolute coding agree unless noted in the table)
    tab = A.set_index('arm')[['start', 'end', 'length']].join(F1).join(pL.T['PATIENT'].rename('loh_fraction')).join(pC.T['PATIENT'].rename('mean_log2_copy_over_ploidy'))
    tab.insert(0, 'state', arm_state(F1))
    save(tab.reset_index(), 'patient_arm_states.tsv'); save(P0, 'patient_segments.tsv')
    qpt = pd.DataFrame([dict(coding='as reported (gains keep heterozygosity)', **pt.to_dict()),
                        dict(coding='upper bound (every gain is LOH)', **uS.iloc[0].to_dict())]); save(qpt, 'patient_genome_summary.tsv')

    # ---- Reference features
    raw = load_ascat(); print('ASCAT', raw['sample'].nunique(), 'tumours', len(raw), 'segments', flush=True)
    seg = smooth(raw)
    S, L, C, B, F = featurise(seg, A)
    S = S.join(info[['cancer_type', 'QC', 'purity', 'WGD', 'barcodeTumour', 'sex']]); S['sample_code'] = S.barcodeTumour.str[13:15]
    S['histology'] = hist.reindex(S.index.str[:12]).values
    types = sorted(S.cancer_type.unique())
    S['kept_share_after_3Mb_filter'] = S.covered_bp / A.length.sum()   # low = heavily fragmented profile
    rx = on_arms(raw, A); S['loh_no_size_filter'] = (rx.bp * ((rx.minor == 0) & (rx.major > 0))).groupby(rx['sample']).sum() / rx.groupby('sample').bp.sum()
    def at(d, locus):
        c, s, e = LOCI[locus]; return d[(d.chrom == c) & (d.start < e) & (d.end > s)]
    x = at(raw, 'CDKN2A'); S['cdkn2a_homdel'] = S.index.isin(x[(x.major + x.minor) == 0]['sample'])
    for l in ('BAP1', 'NF2'):
        x = at(raw, l); S[f'{l.lower()}_locus_loh'] = S.index.isin(x[x.minor == 0]['sample'])
    S['arm3p_loh'], S['arm22q_loh'] = L['3p'] >= .5, L['22q'] >= .5
    seqd = set(pd.read_csv(REF / 'cbioportal_sequenced.tsv', sep='\t')['sample'].str[:12])
    mut = pd.read_csv(REF / 'cbioportal_mutations.tsv', sep='\t')
    S['sequenced'] = S.index.str[:12].isin(seqd)
    for g in GENES: S['mut_' + g] = S.index.str[:12].isin(set(mut[mut.gene == g]['sample'].str[:12]))
    # LOH make-up. doubled: LOH bases mostly >=2 copies and retained-het bases mostly 2+2; undoubled: LOH bases mostly 1 copy.
    def makeup(r):
        if r.loh <= HIGH: return 'n/a (LOH <=70%)'
        one = r.loh_cn1 / r.loh
        return 'undoubled near-haploid' if one >= .8 else 'doubled near-haploid' if one <= .2 and r.het22_share >= .5 else 'mixed'
    S['loh_makeup'] = [makeup(r) for r in S.itertuples()]
    S.index.name = 'sample'
    (OUT / 'tcga_sample_summary.tsv.gz').write_bytes(gzip.compress(S.reset_index().to_csv(sep='\t', index=False, float_format='%.5g').encode(), mtime=0))

    # ---- 2. LOH burden by type
    def burden(S, col='cancer_type'):
        rows = []
        for t, d in [('PAN-CANCER', S)] + list(S.groupby(col)):
            q = d.loh.quantile([.05, .25, .5, .75, .95]).values
            rows.append(dict(type=t, n=len(d), loh_p5=q[0], loh_p25=q[1], loh_median=q[2], loh_p75=q[3], loh_p95=q[4], loh_max=d.loh.max(),
                             cnloh_abs2_median=d.cnloh_abs2.median(), cnloh_abs2_p95=d.cnloh_abs2.quantile(.95),
                             cnloh_rel_median=d.rel_cn_neutral_LOH.median(), cnloh_rel_p95=d.rel_cn_neutral_LOH.quantile(.95),
                             patient_loh_percentile=100 * (d.loh < ploh).mean(), n_loh_ge_patient=int((d.loh >= ploh).sum()),
                             patient_cnloh_abs2_percentile=100 * (d.cnloh_abs2 < pt.cnloh_abs2).mean(), n_cnloh_abs2_ge_patient=int((d.cnloh_abs2 >= pt.cnloh_abs2).sum()),
                             patient_cnloh_rel_percentile=100 * (d.rel_cn_neutral_LOH < pt.rel_cn_neutral_LOH).mean(),
                             **{f'n_loh_gt_{int(h*100)}': int((d.loh > h).sum()) for h in (.5, .6, .7, .8)}, pct_loh_gt_70=100 * (d.loh > HIGH).mean()))
        return pd.DataFrame(rows)
    b = burden(S); save(b, 'loh_burden_by_type.tsv')
    hi = S[S.loh > HIGH]
    mk = pd.crosstab(hi.cancer_type, hi.loh_makeup).reindex(columns=['undoubled near-haploid', 'doubled near-haploid', 'mixed'], fill_value=0)
    mk.insert(0, 'n_type', S.cancer_type.value_counts().reindex(mk.index)); mk.insert(1, 'n_high_loh', hi.cancer_type.value_counts().reindex(mk.index))
    mk['n_high_loh_no_size_filter'] = S[S.loh_no_size_filter > HIGH].cancer_type.value_counts().reindex(mk.index, fill_value=0)
    mk['pct_high_loh'] = 100 * mk.n_high_loh / mk.n_type
    mk = mk.sort_values(['n_high_loh', 'pct_high_loh'], ascending=False); save(mk.reset_index(), 'near_haploid_by_type.tsv')
    cols = ['cancer_type', 'histology', 'sample_code', 'loh', 'loh_no_size_filter', 'kept_share_after_3Mb_filter', 'cnloh_abs2', 'loh_cn1', 'het22_share', 'ploidy', 'purity', 'loh_makeup', 'cdkn2a_homdel',
            'bap1_locus_loh', 'nf2_locus_loh', 'sequenced'] + ['mut_' + g for g in GENES]
    save(hi.sort_values(['cancer_type', 'loh'], ascending=[True, False])[cols].reset_index(), 'high_loh_cases.tsv')

    # ---- 3. Arm-pattern similarity (QC "Pass" tumours; the "Likely normal" flat profiles carry no pattern)
    keep = S.index[S.QC == 'Pass']; lab = np.array(list(S.cancer_type[keep])); loh = S.loh[keep].values
    RV = views(L.loc[keep], C.loc[keep], B.loc[keep], A); PV = views(pL, pC, pB, A); UV = views(*featurise(pub, A)[1:4], A)
    n = {t: int((lab == t).sum()) for t in types}
    rec, comp, near, store = [], [], [], {}
    binof = lambda v: np.minimum((v * 10).astype(int), 9)
    for tag, X in RV.items():
        R, nb, dk, pred, rank = recovery(X, lab, types, loh, rng, tag); rec.append(R)
        store[tag] = (nb, dk, pred, rank)
        for who, PX in (('patient', PV), ('patient, gains as LOH', UV)):
            if who != 'patient' and tag != 'primary': continue
            d = cdist(PX[tag], X, 'cityblock')[0]; o = np.argsort(d, kind='stable')
            for k in KS:
                top = lab[o[:k]]; v = vote(top[None], types, n)[0]; vr = pd.Series(v, types).rank(ascending=False, method='min')
                # burden-matched null: draw tumours at random with the same LOH decile as each neighbour
                nbins = binof(loh[o[:k]]); draws = np.stack([rng.choice(np.flatnonzero(binof(loh) == q), 5000) for q in nbins])
                null = lab[draws]
                for t in types:
                    c = int((top == t).sum())
                    if c or t in FOCUS:
                        nl = (null == t).sum(axis=0)
                        comp.append(dict(view=tag, query=who, k=k, type=t, n_type=n[t], neighbours=c, share=c / k, expected_by_abundance=k * n[t] / len(lab),
                                         p_vs_abundance=hypergeom.sf(c - 1, len(lab), n[t], k), expected_given_LOH_burden=nl.mean(),
                                         p_vs_LOH_burden=(1 + (nl >= c).sum()) / 5001, class_balanced_vote=v[types.index(t)] / v.sum(), vote_rank=int(vr[t])))
            if who == 'patient':
                for r, i in enumerate(o[:50], 1):
                    s = keep[i]; near.append(dict(view=tag, rank=r, sample=s, distance=d[i], **S.loc[s, ['cancer_type', 'histology', 'sample_code', 'loh', 'ploidy', 'purity', 'loh_makeup']]))
                if tag == 'primary':
                    first = {t: int(np.flatnonzero(lab[o] == t)[0]) + 1 for t in types}
                    d15 = d[o[K - 1]]
                    outl = dict(patient_d15=d15, pct_of_reference_d15_below=100 * (dk < d15).mean(), pct_of_highLOH_d15_below=100 * (dk[loh > HIGH] < d15).mean())
                    top15 = keep[o[:K]]
    rec, comp, near = pd.concat(rec), pd.DataFrame(comp), pd.DataFrame(near)
    save(rec, 'recovery_leave_one_out.tsv'); save(comp, 'patient_neighbour_composition.tsv'); save(near, 'patient_nearest_tumours.tsv')
    save(pd.DataFrame([dict(type=t, n=n[t], rank_of_first_member=r) for t, r in first.items()]).sort_values('rank_of_first_member'), 'first_neighbour_rank_by_type.tsv')
    nb, dk, pred, rank = store['primary']
    hm = loh > HIGH
    conf = pd.crosstab(pd.Series(lab[hm], name='true'), pd.Series(pred[hm], name='called')); save(conf.reset_index(), 'high_loh_confusion.tsv')
    # Is the patient's neighbour count for a type unusual among tumours that are themselves >70% LOH?
    hidx = np.flatnonzero(loh > HIGH); D = cdist(RV['primary'][hidx], RV['primary'], 'cityblock'); D[np.arange(len(hidx)), hidx] = np.inf
    ho = np.argsort(D, axis=1, kind='stable'); po = np.argsort(cdist(PV['primary'], RV['primary'], 'cityblock')[0], kind='stable'); rows = []
    for k in KS[:2]:
        for t in types:
            pc = int((lab[po[:k]] == t).sum()); hc = (lab[ho[:, :k]] == t).sum(axis=1); other = lab[hidx] != t
            if pc: rows.append(dict(k=k, type=t, patient_count=pc, n_highLOH_other_type=int(other.sum()), other_type_with_count_ge_patient=int((hc[other] >= pc).sum()),
                                    n_highLOH_own_type=int((~other).sum()), own_type_with_count_ge_patient=int((hc[~other] >= pc).sum())))
    save(pd.DataFrame(rows), 'patient_count_vs_high_loh_references.tsv')
    # How often a high-LOH tumour's neighbourhood names each type, by whether it truly is that type
    fp = pd.DataFrame([dict(type=t, called_all=int((pred == t).sum()), correct_all=int(((pred == t) & (lab == t)).sum()), called_in_highLOH=int((pred[hm] == t).sum()), correct=int(((pred == t) & (lab == t))[hm].sum()), true_highLOH=int((lab[hm] == t).sum())) for t in types])
    save(fp[(fp.called_in_highLOH > 0) | (fp.true_highLOH > 0)], 'high_loh_calls_by_type.tsv')

    # ---- 4. Which chromosomes stay heterozygous in high-LOH tumours
    clen = A.groupby('chrom').length.sum()
    def bychrom(L):
        return pd.DataFrame({c: (1 - L[[a for a in arms if a[:-1] == c]]).mul(A.set_index('arm').length[[a for a in arms if a[:-1] == c]]).sum(axis=1) / clen[c] for c in CHROMS})
    H, Hp = bychrom(L.loc[hi.index]), bychrom(pL).iloc[0].values
    grp = [t for t, c in hi.cancer_type.value_counts().items() if c >= 3]
    perm = np.array([rng.permutation(22) for _ in range(10000)])
    rr, prof = [], {}
    z = lambda v: (v - v.mean(-1, keepdims=True)) / v.std(-1, keepdims=True)
    for t in ['ALL high-LOH'] + grp:
        M = H if t.startswith('ALL') else H[hi.cancer_type == t]
        prof[t] = M.mean(); m = z(M.mean().values); r = (z(Hp) * m).mean(); null = (z(Hp[perm]) * m).mean(axis=1)
        topc = M.mean().sort_values(ascending=False, kind='stable')
        rr.append(dict(type=t, n_high_loh=len(M), pearson_r=r, p_permuting_chromosomes=(1 + (null >= r).sum()) / 10001,
                       most_retained='; '.join(f'chr{c} {v:.2f}' for c, v in topc.head(6).items()),
                       **{f'chr{c}_retained': M.mean()[c] for c in ('1', '5', '6', '7', '14', '18', '19', '22')}))
    rr.append(dict(type='PATIENT', n_high_loh=1, most_retained='; '.join(f'chr{c} {v:.2f}' for c, v in pd.Series(Hp, CHROMS).sort_values(ascending=False, kind='stable').head(8).items()),
                   **{f'chr{c}_retained': Hp[int(c) - 1] for c in ('1', '5', '6', '7', '14', '18', '19', '22')}))
    save(pd.DataFrame(rr), 'retained_set_match.tsv')
    cal = []
    for s in H.index[hi.cancer_type.isin(grp)]:           # does a tumour's retained set find its own type? (own profile excludes it)
        sc = {t: np.corrcoef(H.loc[s], H[(hi.cancer_type == t) & (H.index != s)].mean())[0, 1] for t in grp}
        cal.append(dict(sample=s, type=hi.cancer_type[s], best=max(sc, key=sc.get), best_r=max(sc.values()), own_r=sc[hi.cancer_type[s]], own_rank=1 + sum(v > sc[hi.cancer_type[s]] for v in sc.values())))
    cal = pd.DataFrame(cal); save(cal, 'retained_set_calibration.tsv')
    HH = H.copy(); HH.insert(0, 'cancer_type', hi.cancer_type); save(HH.reset_index(), 'high_loh_retained_by_chromosome.tsv')

    # ---- 5. Focal context
    rows = []
    for scope, d in (('all', S), ('high_LOH', hi)):
        for t, e in [('PAN-CANCER', d)] + list(d.groupby('cancer_type')):
            q = e[e.sequenced]
            rows.append(dict(scope=scope, type=t, n=len(e), cdkn2a_homdel=int(e.cdkn2a_homdel.sum()), arm3p_loh=int(e.arm3p_loh.sum()), bap1_locus_loh=int(e.bap1_locus_loh.sum()),
                             arm22q_loh=int(e.arm22q_loh.sum()), nf2_locus_loh=int(e.nf2_locus_loh.sum()), n_sequenced=len(q), **{'mut_' + g: int(q['mut_' + g].sum()) for g in GENES},
                             bap1mut_and_bap1loh_and_cdkn2a_homdel=int((q.mut_BAP1 & q.bap1_locus_loh & q.cdkn2a_homdel).sum())))
    foc = pd.DataFrame(rows)
    for c in ('cdkn2a_homdel', 'arm3p_loh', 'bap1_locus_loh', 'arm22q_loh', 'nf2_locus_loh'): foc['pct_' + c] = 100 * foc[c] / foc.n
    for g in GENES: foc['pct_mut_' + g] = 100 * foc['mut_' + g] / foc.n_sequenced
    save(foc, 'focal_events_by_type.tsv')

    # ---- Sensitivity: ABSOLUTE calls instead of ASCAT
    ab = load_absolute(); aS, aL, aC, aB, _ = featurise(smooth(ab), A)
    pat = pd.Series(aS.index.str[:12], aS.index); tss = info.groupby(info.patient.str[5:7]).cancer_type.agg(lambda v: v.iloc[0] if v.nunique() == 1 else None)
    aS['cancer_type'] = pat.map(info.drop_duplicates('patient').set_index('patient').cancer_type).fillna(pat.str[5:7].map(tss))
    n_abs, n_unl = len(aS), int(aS.cancer_type.isna().sum())
    aS = aS.dropna(subset=['cancer_type']); ba = burden(aS); save(ba, 'sensitivity_absolute_burden.tsv')
    ks = aS.index; alab = np.array(list(aS.cancer_type)); an = {t: int((alab == t).sum()) for t in types}
    XA = views(aL.loc[ks], aC.loc[ks], aB.loc[ks], A)['primary']; d = cdist(PV['primary'], XA, 'cityblock')[0]; o = np.argsort(d, kind='stable')
    rowsA = []
    for k in KS:
        v = vote(alab[o[:k]][None], types, an)[0]
        for t in types:
            c = int((alab[o[:k]] == t).sum())
            if c or t in FOCUS: rowsA.append(dict(k=k, type=t, n_type=an[t], neighbours=c, expected_by_abundance=k * an[t] / len(alab), class_balanced_vote=v[types.index(t)] / v.sum()))
    save(pd.DataFrame(rowsA), 'sensitivity_absolute_neighbours.tsv')
    j = S[['loh', 'cancer_type']].assign(p=S.index.str[:12]).merge(aS[['loh']].assign(p=aS.index.str[:12]).drop_duplicates('p'), on='p', suffixes=('_ascat', '_absolute'))
    # One-copy versus duplicated LOH is not identifiable from relative array signal alone: do the two algorithms agree?
    aS['loh_makeup'] = [makeup(r) for r in aS.itertuples()]
    mj = hi[['cancer_type', 'loh', 'ploidy', 'loh_makeup']].assign(p=hi.index.str[:12]).reset_index().merge(
        aS[['loh', 'ploidy', 'loh_makeup']].assign(p=aS.index.str[:12]).drop_duplicates('p'), on='p', suffixes=('_ascat', '_absolute'))
    save(mj.drop(columns='p'), 'high_loh_ascat_vs_absolute.tsv')
    conc = dict(n_shared=len(j), spearman=j.loh_ascat.corr(j.loh_absolute, method='spearman'), both_gt70=int(((j.loh_ascat > HIGH) & (j.loh_absolute > HIGH)).sum()),
                ascat_only_gt70=int(((j.loh_ascat > HIGH) & (j.loh_absolute <= HIGH)).sum()), absolute_only_gt70=int(((j.loh_ascat <= HIGH) & (j.loh_absolute > HIGH)).sum()))

    figures(S, b, ploh, pt, A, seg, P0, pS, top15, hi, near, rec, comp, prof, Hp, types, n)
    # ---- Manifest
    summ = dict(patient=pt.to_dict(), patient_upper_bound_loh=float(uS.loh.iloc[0]), outlier=outl, absolute=dict(n=n_abs, unlabelled=n_unl, concordance=conc),
                retained_set_calibration=dict(n=len(cal), own_type_ranked_first=int((cal.own_rank == 1).sum()), chance=1 / len(grp), types=grp,
                                             patient_best_type_r=max(r['pearson_r'] for r in rr[1:-1]), pct_reference_best_r_below_patient=100 * (cal.best_r < max(r['pearson_r'] for r in rr[1:-1])).mean()),
                n_ascat=len(S), n_pass=len(keep), n_high_loh=len(hi), sample_codes=S.sample_code.value_counts().to_dict())
    (OUT / 'summary.json').write_text(json.dumps(summ, indent=1, default=float))
    json.dump(dict(script='analysis/loh_lineage.py', script_sha256=sha('analysis/loh_lineage.py'), seed=SEED, min_event_bp=MIN_EVENT, high_loh=HIGH, arm_majority=ARM_MAJ,
                   relative_copy_cuts=[REL_LO, REL_HI], k=KS, python=platform.python_version(), packages={m.__name__: m.__version__ for m in (np, pd, matplotlib, requests)},
                   references=man, patient_source='BWH OncoScan report table, transcribed in script; see notes/copy-number-loh-2026-12-28.md',
                   outputs={p.name: sha(p) for p in sorted(OUT.iterdir()) if p.name != 'manifest.json'}), open(OUT / 'manifest.json', 'w'), indent=1)
    print(json.dumps(summ, indent=1, default=float))


COL = {'het_neutral': '#e4e4e4', 'loss_LOH': '#257de0', 'cn_neutral_LOH': '#6a4ce2', 'gain_LOH': '#ec4647', 'gain_noLOH': '#f2a600', 'loss_noLOH': '#00b894', 'homdel': '#191919'}
NAME = {'het_neutral': 'Both parental copies kept', 'loss_LOH': 'LOH with loss', 'cn_neutral_LOH': 'LOH, copy-neutral', 'gain_LOH': 'LOH with gain',
        'gain_noLOH': 'Gain, no LOH', 'loss_noLOH': 'Relative loss, no LOH', 'homdel': 'Homozygous deletion'}
def figures(S, b, ploh, pt, A, seg, P0, pS, top15, hi, near, rec, comp, prof, Hp, types, n):
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#999', 'text.color': '#191919', 'font.family': 'DejaVu Sans'})
    png = dict(dpi=170, facecolor='white', metadata={'Software': None})
    # Fig 1
    o = b[b.type != 'PAN-CANCER'].sort_values('loh_median'); rng = np.random.default_rng(SEED)
    fig, ax = plt.subplots(figsize=(10, 11))
    for y, r in enumerate(o.itertuples()):
        v = S.loh[S.cancer_type == r.type].values; m = v > HIGH
        ax.scatter(v[~m], y + rng.uniform(-.28, .28, (~m).sum()), s=4, c='#b9b9b9', lw=0, rasterized=True)
        ax.scatter(v[m], y + rng.uniform(-.2, .2, m.sum()), s=26, c='#257de0', edgecolor='white', lw=.6, zorder=3)
        ax.plot([r.loh_p25, r.loh_p75], [y, y], c='#191919', lw=2.2, zorder=4); ax.plot([r.loh_median] * 2, [y - .3, y + .3], c='#191919', lw=2.2, zorder=4)
        ax.text(1.03, y, f'{r.n_loh_gt_70}/{r.n}', va='center', fontsize=9, color='#666' if not r.n_loh_gt_70 else '#191919')
    ax.axvline(ploh, c='#f47230', lw=2); ax.text(ploh, len(o) - .1, f'Patient {ploh:.0%}', color='#191919', ha='center', va='bottom', fontweight='bold', bbox=dict(fc='white', ec='none', pad=2))
    ax.axvline(HIGH, c='#999', lw=1, ls=':'); ax.text(1.03, len(o) - .1, 'above 70%', fontsize=9, va='bottom', color='#666')
    ax.set_yticks(range(len(o)), o.type); ax.set_ylim(-.7, len(o) + .6); ax.set_xlim(-.01, 1.0); ax.set_xticks(np.arange(0, 1.01, .2), [f'{int(round(q*100))}%' for q in np.arange(0, 1.01, .2)])
    ax.set_xlabel('Share of the autosomal genome with loss of heterozygosity (events of 3 Mb or more)')
    ax.set_title(f'LOH over most of the genome is rare in every tumour type\nEach dot is one TCGA tumour (n = {len(S):,}); blue = above 70%; black bar = median and middle half', loc='left', fontsize=11.5, pad=16)
    fig.tight_layout(); fig.savefig(OUT / 'fig1_loh_fraction_by_type.png', **png); plt.close(fig)
    # Fig 2
    meso = [s for s in hi[hi.cancer_type == 'MESO'].sort_values('loh', ascending=False).index if s not in set(top15)]
    rows = [('PATIENT', 'Patient')] + [None] + [(s, f'{i}. {S.cancer_type[s]}  {s}') for i, s in enumerate(top15, 1)] + [None] + [(s, f'MESO  {s}') for s in meso]
    off, pos = {}, 0
    for c in CHROMS:
        a = A[A.chrom == c]; off[c] = pos - a.start.min(); pos += a.end.max() - a.start.min() + 6e6
    fig, ax = plt.subplots(figsize=(15, 8.6))
    for y, r in enumerate(rows):
        if r is None: continue
        d = on_arms(P0 if r[0] == 'PATIENT' else seg[seg['sample'] == r[0]], A); pl = pS.ploidy.iloc[0] if r[0] == 'PATIENT' else S.ploidy[r[0]]
        for q in d.itertuples():
            cn = q.major + q.minor; rel = cn / pl; l = q.minor == 0
            st = 'homdel' if cn == 0 else ('loss_LOH' if rel < REL_LO else 'gain_LOH' if rel > REL_HI else 'cn_neutral_LOH') if l else ('gain_noLOH' if rel > REL_HI else 'loss_noLOH' if rel < REL_LO else 'het_neutral')
            s0 = max(q.start, q.start_a); ax.barh(y, q.bp, left=off[q.chrom] + s0, height=.82, color=COL[st], lw=0)
        ax.text(pos + 1e7, y, f"{pS.loh.iloc[0] if r[0]=='PATIENT' else S.loh[r[0]]:.0%}", va='center', fontsize=9)
    ax.text(pos + 1e7, -1, 'LOH', fontsize=9, va='center', color='#666')
    ax.set_yticks([i for i, r in enumerate(rows) if r], [r[1] for r in rows if r], fontsize=9); ax.get_yticklabels()[0].set_fontweight('bold')
    mids = [off[c] + (A[A.chrom == c].start.min() + A[A.chrom == c].end.max()) / 2 for c in CHROMS]
    ax.set_xticks(mids, CHROMS, fontsize=9); ax.set_xlabel('Chromosome'); ax.set_ylim(len(rows) - .4, -1.5); ax.set_xlim(0, pos + 1.2e8)
    for s in ('left', 'bottom'): ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    ax.legend(handles=[Patch(color=COL[s], label=NAME[s]) for s in COL], ncol=4, loc='upper center', bbox_to_anchor=(.45, -.07), frameon=False, fontsize=9)
    ax.set_title('Patient, the 15 TCGA tumours with the closest arm pattern' + (', and the remaining high-LOH mesotheliomas' if meso else '') +
                 '\nLoss and gain are relative to each tumour\'s own average copy number', loc='left', fontsize=11.5)
    fig.tight_layout(); fig.savefig(OUT / 'fig2_arm_pattern_nearest.png', **png); plt.close(fig)
    # Fig 3
    R = rec[(rec.view == 'primary') & rec.group.isin(types)].sort_values('top1_vote'); al = rec[(rec.view == 'primary') & (rec.group == 'ALL')].iloc[0]
    fig, ax = plt.subplots(1, 2, figsize=(13, 8.8), gridspec_kw={'width_ratios': [1.15, 1]})
    y = np.arange(len(R)); ax[0].hlines(y, 0, R.top1_vote, color='#d5d5d5', lw=2); ax[0].scatter(R.top1_vote, y, s=46, c='#257de0', zorder=3)
    ax[0].axvline(al.perm_mean_top1, c='#666', ls=':', lw=1.4); ax[0].text(al.perm_mean_top1 + .008, -.95, f'shuffled labels {al.perm_mean_top1:.1%}', fontsize=9, color='#666', va='center')
    ax[0].set_yticks(y, [f'{g}  (n={q})' for g, q in zip(R.group, R.n)], fontsize=9); ax[0].set_ylim(-1.5, len(R) - .4); ax[0].set_xlim(0, 1); ax[0].set_xticks(np.arange(0, 1.01, .25), ['0', '25%', '50%', '75%', '100%'])
    ax[0].set_xlabel('Tumours whose true type wins the 15-neighbour vote'); ax[0].set_title(f'A. Recovery of known types, leave-one-out\n(all types: {al.top1_vote:.0%} of {al.n:,.0f})', loc='left', fontsize=11)
    c = comp[(comp.view == 'primary') & (comp['query'] == 'patient') & (comp.k == 50)]; c = c[(c.neighbours > 0) | (c.type == 'MESO')].sort_values(['neighbours', 'type'], ascending=[True, False]); y = np.arange(len(c))
    ax[1].barh(y, c.neighbours, height=.62, color='#257de0'); ax[1].scatter(c.expected_given_LOH_burden, y, marker='D', s=34, c='#f47230', edgecolor='white', zorder=3)
    for i, q in enumerate(c.neighbours): ax[1].text(max(q, c.expected_given_LOH_burden.iloc[i]) + .3, i, str(q), va='center', fontsize=9)
    ax[1].set_yticks(y, c.type, fontsize=9); ax[1].set_xlabel('Tumours among the patient\'s 50 nearest')
    ax[1].legend(handles=[Patch(color='#257de0', label='Observed'), plt.Line2D([], [], marker='D', ls='', c='#f47230', label='Expected from LOH burden alone')], frameon=False, loc='lower right', fontsize=9)
    ax[1].set_title('B. Tumour types near the patient', loc='left', fontsize=11)
    fig.tight_layout(); fig.savefig(OUT / 'fig3_recovery_and_neighbours.png', **png); plt.close(fig)
    # Fig 4
    names = list(prof); M = np.vstack([Hp] + [prof[t].values for t in names]); cnt = hi.cancer_type.value_counts()
    fig, ax = plt.subplots(figsize=(12, 1.6 + .5 * len(M))); im = ax.imshow(M, cmap=matplotlib.colors.LinearSegmentedColormap.from_list('b', ['#f4f7fc', '#257de0', '#0a2d5c']), vmin=0, vmax=1, aspect='auto')
    ax.set_xticks(range(22), CHROMS); ax.set_yticks(range(len(M)), ['Patient'] + [f'{t} (n={len(hi) if t.startswith("ALL") else cnt[t]})' for t in names]); ax.get_yticklabels()[0].set_fontweight('bold')
    for i in range(M.shape[0]):
        for j in range(22): ax.text(j, i, f'{M[i, j]*100:.0f}', ha='center', va='center', fontsize=8, color='white' if M[i, j] > .45 else '#444')
    ax.axhline(.5, c='white', lw=5); ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_xlabel('Chromosome'); ax.set_title('Which chromosomes keep both parental copies when LOH covers more than 70% of the genome\nPercent of the chromosome without LOH, averaged over each group\'s tumours', loc='left', fontsize=11.5)
    fig.tight_layout(); fig.savefig(OUT / 'fig4_retained_chromosomes.png', **png); plt.close(fig)


if __name__ == '__main__':
    main()
