"""Compact table for the common-territory test: log2 mean depth per gene for the 3,041 TCGA reference tumours, over whole genes and over the exons the Caris baits cover.
Input: the per-project files written by platform_footprint_spark/recount.py (argument 1), from recount3's open exon sums."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np, pandas as pd
D = Path(__file__).resolve().parents[1] / 'references/platform-footprint/spark'; S = Path(sys.argv[1])
want = pd.read_csv(sys.argv[2], sep='\t')['sample'].astype(str).tolist() if len(sys.argv) > 2 else None
E = pd.read_csv(D / 'exonset.tsv', sep='\t'); E['len'] = E.end - E.start; E = E[E.in_g026 == 1]; ok = (E.cds == 1) & (E.caris >= .95); LW, LC = E.groupby('gene').len.sum(), E[ok].groupby('gene').len.sum()
N, A, B, G, P = [], [], [], None, []
for f in sorted(S.glob('*.npz')):
    z = np.load(f); m = pd.read_csv(S / f'{f.stem}.MD.gz', sep='\t', low_memory=False).set_index('external_id').tcga_barcode.str[:15]; b = m.reindex(z['samples']).to_numpy(object); s = z['whole'].sum(0); G = z['genes'] if G is None else G; assert (G == z['genes']).all()
    o = pd.DataFrame(dict(b=b, i=range(len(b)), s=s)).dropna().sort_values('s', ascending=False).drop_duplicates('b'); o = o[o.b.isin(want)] if want else o; i = o.i.to_numpy(); N += list(o.b); A.append(z['whole'][:, i].T); B.append(z['common'][:, i].T); P += [f.stem] * len(i)
A, B = np.vstack(A), np.vstack(B); lw, lc = LW.reindex(G).to_numpy(float), LC.reindex(G).fillna(0).to_numpy(float); lib = A.sum(1, keepdims=True); d = lambda v, l: np.log2(v / np.maximum(l, 1) / lib * 1e9 + 1).astype(np.float16)
np.savez_compressed(D / 'tcga_territory.npz', samples=np.array(N), project=np.array(P), genes=G, whole=d(A, lw), common=d(B, lc), len_whole=lw, len_common=lc); print(A.shape, 'genes with at least 200 common bases:', int((lc >= 200).sum()))
