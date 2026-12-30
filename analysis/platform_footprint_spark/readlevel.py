"""Read-level footprint of one library from a STAR BAM (name-grouped, unsorted). Usage: readlevel.py ref|run <bam> <out.json> [maxpairs]"""
import sys, json, gzip, re, os, collections
import numpy as np, pysam
R = os.path.expanduser('~/data/platform-footprint/ref/'); CH = [f'chr{i}' for i in list(range(1, 23)) + ['X', 'Y', 'M']]
LAB = ['intergenic', 'intron', 'ncRNA_exon', 'UTR3', 'UTR5', 'CDS', 'rRNA']
def gtf():
    for l in open(R + 'v23.gtf'):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t')
        if f[0] in CH: yield f, dict(re.findall(r'(\w+) "([^"]+)"', f[8]))
def build():
    import pickle
    L = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(R + 'hg38.fa.fai')}
    lab = {c: np.zeros(L[c], np.uint8) for c in CH}; st = {c: np.zeros(L[c], np.uint8) for c in CH}   # strand bits: 1 plus, 2 minus
    ex, cds, utr, info = collections.defaultdict(list), {}, [], {}
    G = []
    for f, a in gtf():
        c, s, e, b = f[0], int(f[3]) - 1, int(f[4]), 1 if f[6] == '+' else 2
        if f[2] == 'gene': G.append((c, s, e, b))
        elif f[2] == 'exon': ex[a['transcript_id']].append((c, s, e, b)); info[a['transcript_id']] = (a['gene_name'], a['transcript_type'], f[6], a.get('gene_type'))
        elif f[2] == 'CDS': cds.setdefault(a['transcript_id'], []).append((c, s, e))
    for c, s, e, b in G: lab[c][s:e] = 1
    for t, x in ex.items():
        if t not in cds:
            k = 6 if info[t][1] in ('rRNA', 'Mt_rRNA', 'rRNA_pseudogene') else 2
            for c, s, e, b in x: lab[c][s:e] = np.maximum(lab[c][s:e], 2) if k == 2 else 6; st[c][s:e] |= b
    for order in (3, 4):
        for t, x in cds.items():
            lo, hi = min(s for _, s, _ in x), max(e for _, _, e in x); plus = info[t][2] == '+'
            for c, s, e, b in ex[t]:
                st[c][s:e] |= b
                for a0, a1, five in ((s, min(e, lo), plus), (max(s, hi), e, not plus)):
                    if a1 > a0 and (4 if five else 3) == order: v = lab[c][a0:a1]; v[v < order] = order
    for t, x in cds.items():
        for c, s, e in x: lab[c][s:e] = 5
    cat = lambda d: np.concatenate([d[c] for c in CH]); off = np.r_[0, np.cumsum([L[c] for c in CH])]
    np.save(R + 'lab.npy', cat(lab)); np.save(R + 'st.npy', cat(st))
    for n, p in [('v7utr', R + 'v7utr.bed.gz'), ('caris', os.path.expanduser('~/data/mesothelioma/caris-update/bed/KAPA_WES_720G_30padded.bed'))]:
        m = np.zeros(off[-1], bool)
        for l in (gzip.open(p, 'rt') if p.endswith('gz') else open(p)):
            f = l.split('\t')
            if f[0] in CH: o = off[CH.index(f[0])]; m[o + int(f[1]):o + int(f[2])] = 1
        np.save(R + n + '.npy', m)
    # one transcript per protein-coding gene (longest CDS) for coverage shape, plus gene covariates
    best = {}
    for t, x in cds.items():
        n = sum(e - s for _, s, e in x); g = info[t][0]
        if info[t][3] == 'protein_coding' and n > best.get(g, (0,))[0]: best[g] = (n, t)
    T = []
    for g, (n, t) in best.items():
        e = sorted(ex[t], key=lambda q: q[1]); o = off[CH.index(e[0][0])]; iv = [(o + s, o + z) for _, s, z, _ in e]; T.append((g, t, info[t][2], n, iv))
    V = {n: np.load(R + n + '.npy') for n in ('v7utr', 'caris')}; W = open(R + 'gene_covariates.tsv', 'w'); W.write('gene\ttranscript\ttx_len\tcds_len\tutr3_len\texons\tv7utr_cov\tcaris_cov\tcaris_last500_cov\tv7utr_last500_cov\n'); lb = np.load(R + 'lab.npy')
    for g, t, s, n, iv in T:
        p = np.concatenate([np.arange(a, b) for a, b in iv]); p = p if s == '+' else p[::-1]; W.write('\t'.join(map(str, [g, t, len(p), n, int((lb[p] == 3).sum()), len(iv), V['v7utr'][p].mean(), V['caris'][p].mean(), V['caris'][p[-500:]].mean(), V['v7utr'][p[-500:]].mean()])) + '\n')
    pickle.dump((off, T), open(R + 'tx.pkl', 'wb'))
def run(bam, out, mx=4000000):
    import pickle
    off, T = pickle.load(open(R + 'tx.pkl', 'rb')); O = {c: off[i] for i, c in enumerate(CH)}
    lab, st = np.load(R + 'lab.npy', mmap_mode='r'), np.load(R + 'st.npy', mmap_mode='r'); lab = np.asarray(lab); st = np.asarray(st)
    V = {n: np.load(R + n + '.npy') for n in ('v7utr', 'caris')}; cov = np.zeros(off[-1], np.uint32); cov2 = np.zeros(off[-1], np.uint32); late = 0
    base = np.zeros(8, np.int64); on = collections.Counter(); keys = set(); n = spl = dup = 0; strand = np.zeros((2, 7), np.int64); mito = nuc = 0; ndup_cds = 0
    b = pysam.AlignmentFile(bam, 'rb', threads=2); it = b.fetch(until_eof=True); prev = None
    for r in it:
        if r.is_secondary or r.is_supplementary or r.is_unmapped or not r.is_proper_pair or r.get_tag('NH') != 1: continue
        if prev is None or prev.query_name != r.query_name: prev = r; continue
        a, z = (prev, r) if prev.is_read1 else (r, prev); prev = None; c = a.reference_name
        if c not in O: continue
        n += 1
        if c == 'chrM': mito += 1
        else:
            nuc += 1; o = O[c]; B = a.get_blocks() + z.get_blocks(); s0, e1 = min(a.reference_start, z.reference_start), max(a.reference_end, z.reference_end)
            k = (o + s0, o + e1, a.is_reverse); d = k in keys; dup += d; keys.add(k)
            spl += ('N' in a.cigarstring) or ('N' in z.cigarstring)
            for s, e in B:
                q = lab[o + s:o + e]; m = q[len(q) >> 1]; base[:7] += np.bincount(q, minlength=7); cov[o + s:o + e] += 1
                on['v7utr'] += int(V['v7utr'][o + s:o + e].any()); on['caris'] += int(V['caris'][o + s:o + e].any()); on['blocks'] += 1
            mid = o + (a.reference_start + a.reference_end) // 2 if 'N' not in a.cigarstring else o + a.get_blocks()[0][0]
            w = st[mid]
            if w in (1, 2): sense = (w == 1) == a.is_reverse; strand[int(sense), lab[mid]] += 1        # dUTP libraries: read 1 is antisense to the transcript
        if n >= mx: break
    for r in it:                            # the rest of the library counts towards per-exon coverage only
        if r.is_secondary or r.is_supplementary or r.is_unmapped or not r.is_proper_pair or r.reference_name not in O or r.get_tag('NH') != 1: continue
        o = O[r.reference_name]; late += 1
        for s, e in r.get_blocks(): cov2[o + s:o + e] += 1
    cov2 += cov
    E = [l.rstrip('\n').split('\t') for l in open(R + 'exonset.tsv')][1:]; np.savez_compressed(out.replace('.json', '.exons.npz'), cov=np.array([cov2[O[e[1]] + int(e[2]):O[e[1]] + int(e[3])].sum(dtype=np.int64) for e in E]))
    prof, cv, frac = [], [], []; reg = np.zeros((3, 2))
    for g, t, s, cl, iv in T:
        L = sum(e - a for a, e in iv)
        if not 1000 <= L <= 8000: continue
        x = np.concatenate([cov[a:e] for a, e in iv]).astype(float); x = x if s == '+' else x[::-1]
        if x.mean() < 5: continue
        h = np.add.reduceat(x, np.linspace(0, L, 101).astype(int)[:-1]) / np.diff(np.linspace(0, L, 101).astype(int)); prof.append(h / h.sum()); cv.append(x.std() / x.mean()); frac.append((x == 0).mean())
    P = np.median(prof, 0); P = P / P.sum()
    J = dict(pairs=n, later_reads=late, mito_share=mito / n, spliced_pairs=spl / nuc, duplicate_rate=dup / nuc, bases={LAB[i]: base[i] / base[:7].sum() for i in range(7)}, on_v7utr=on['v7utr'] / on['blocks'], on_caris=on['caris'] / on['blocks'],
             sense_exonic=float(strand[1, 2:6].sum() / strand[:, 2:6].sum()), sense_intronic=float(strand[1, 1] / max(strand[:, 1].sum(), 1)), genes_profiled=len(prof), median_cv=float(np.median(cv)), median_zero_share=float(np.median(frac)), last_vs_middle=float(P[90:100].sum() / P[45:55].sum()), first_vs_middle=float(P[:10].sum() / P[45:55].sum()), profile=[float(q) for q in P])
    json.dump(J, open(out, 'w')); print(out, {k: v for k, v in J.items() if k != 'profile'}, flush=True)
if __name__ == '__main__':
    build() if sys.argv[1] == 'ref' else run(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 4000000)
