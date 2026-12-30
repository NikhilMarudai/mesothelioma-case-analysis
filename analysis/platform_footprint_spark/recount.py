"""TCGA coverage over the common territory, from recount3's open per-exon sums. One gene x tumour table per project, for whole genes and for the common territory."""
import os, sys, gzip, subprocess, numpy as np, pandas as pd
R = os.path.expanduser('~/data/platform-footprint/ref/'); O = os.path.expanduser('~/data/platform-footprint/out/recount/'); os.makedirs(O, exist_ok=True); B = 'https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/tcga/'
P = 'ACC BLCA BRCA CESC CHOL COAD DLBC ESCA GBM HNSC KICH KIRC KIRP LAML LGG LIHC LUAD LUSC MESO OV PAAD PCPG PRAD READ SARC SKCM STAD TGCT THCA THYM UCEC UCS UVM'.split()
E = pd.read_csv(R + 'exonset.tsv', sep='\t'); E = E[E.in_g026 == 1]; E['id'] = E.chrom + '|' + (E.start + 1).astype(str) + '|' + E.end.astype(str) + '|' + E.strand; E['len'] = E.end - E.start
want = {}
for i, g, c, k in zip(E.id, E.gene, E.cds, E.caris): want.setdefault(i, []).append((g, c == 1 and k >= .95))
def one(p):
    f = O + p + '.npz'
    if os.path.exists(f): return
    u = B + f'exon_sums/{p[-2:]}/{p}/tcga.exon_sums.{p}.G026.gz'; w = subprocess.Popen(f'curl -sSfL --retry 5 {u} | gzip -dc', shell=True, stdout=subprocess.PIPE, text=True, bufsize=1 << 22); head = None; W, C, S = {}, {}, 0
    for l in w.stdout:
        if l[0] == '#': continue
        if head is None: head = l.rstrip('\n').split('\t')[1:]; continue
        k = l[:l.index('\t')]
        if k in want:
            v = np.array(l.rstrip('\n').split('\t')[1:], np.float64)
            for g, ok in want[k]:
                W[g] = W.get(g, 0) + v
                if ok: C[g] = C.get(g, 0) + v
    assert w.wait() == 0, p; g = sorted(W); np.savez_compressed(f, samples=np.array(head), genes=np.array(g), whole=np.array([W[x] for x in g], np.float32), common=np.array([C.get(x, np.zeros(len(head))) for x in g], np.float32)); print('OK', p, len(head), flush=True)
from multiprocessing import Pool
with Pool(5) as q: q.map(one, sys.argv[1:] or P, chunksize=1)
for p in P: subprocess.run(['curl', '-sSfL', '-o', O + p + '.MD.gz', B + f'metadata/{p[-2:]}/{p}/tcga.tcga.{p}.MD.gz'])
print('RECOUNTDONE')
