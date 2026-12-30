"""Common territory: whole coding exons of each gene's chosen transcript, covered at least 95% by the Caris baits and present in recount3's GENCODE 26 exon list."""
import sys, os, pickle, gzip, re; sys.path.insert(0, os.path.expanduser('~/code/platform-footprint')); import readlevel as r, numpy as np
off, T = pickle.load(open(r.R + 'tx.pkl', 'rb')); lab = np.load(r.R + 'lab.npy', mmap_mode='r'); C = np.load(r.R + 'caris.npy'); V = np.load(r.R + 'v7utr.npy')
G = set()
for l in gzip.open(r.R + 'human.exon_sums.G026.gtf.gz', 'rt'):
    f = l.split('\t')
    if len(f) > 6 and f[0] in r.CH: G.add((f[0], int(f[3]) - 1, int(f[4]), f[6]))
out = open(r.R + 'exonset.tsv', 'w'); out.write('gene\tchrom\tstart\tend\tstrand\tcds\tcaris\tv7\tin_g026\n'); n = 0
for g, t, s, cl, iv in T:
    for a, b in iv:
        i = int(np.searchsorted(off, a, 'right') - 1); c = r.CH[i]; k = (c, int(a - off[i]), int(b - off[i]), s); q = lab[a:b]
        out.write('\t'.join(map(str, [g, *k, round(float((q == 5).mean()), 4), round(float(C[a:b].mean()), 4), round(float(V[a:b].mean()), 4), int(k in G)])) + '\n'); n += 1
out.close(); print(n, len(G))
