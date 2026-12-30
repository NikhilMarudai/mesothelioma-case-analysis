"""Sum Salmon transcript estimates to gene symbols for every library; writes TPM and count tables and the per-run QC fields."""
import json, glob, os, sys, pandas as pd, numpy as np
H = os.path.expanduser('~/data/'); D = H + 'platform-footprint/'
t = pd.read_csv(H + 'mesothelioma/ref/tx2gene_v23.tsv', sep='\t', header=None, names=['tx', 'gid', 'sym', 'type']).set_index('tx')
S = {r.split('/')[-1]: r for r in sorted(glob.glob(D + 'quant/*'))}
S.update({'pancreatic': H + 'open-patients/popvax-yash-TN25-112103/salmon_v23', 'rectal': H + 'open-patients/youngcrc-caris-primary/salmon_v23_bias', 'case': H + 'mesothelioma/requant/v23'})
for p, k in [('PRJNA692614-thyroid', 'thyroid'), ('PRJNA1163704-prostate', 'prostate')]:
    for r in sorted(glob.glob(H + f'open-patients/{p}/salmon_v23_bias_*')): S[f'{k}_' + r.split('_')[-1]] = r
T, C, Q = {}, {}, []
for n, p in S.items():
    if not os.path.exists(p + '/quant.sf'): continue
    q = pd.read_csv(p + '/quant.sf', sep='\t'); q['Name'] = q.Name.str.split('|').str[0]; q = q.set_index('Name'); s = t.sym.reindex(q.index)
    T[n] = q.TPM.groupby(s.values).sum(); C[n] = q.NumReads.groupby(s.values).sum(); m = json.load(open(p + '/aux_info/meta_info.json')); l = json.load(open(p + '/lib_format_counts.json')); f = np.fromstring(open(p + '/libParams/flenDist.txt').read(), sep='\t'); f = f / f.sum(); cdf = f.cumsum()
    Q.append(dict(sample=n, processed=m.get('num_processed'), mapped=m.get('num_mapped'), pct=m.get('percent_mapped'), lib=l.get('expected_format'), compatible=l.get('compatible_fragment_ratio'), strand_bias=l.get('strand_mapping_bias'), frag_median=int((cdf < .5).sum()), frag_q10=int((cdf < .1).sum()), frag_q90=int((cdf < .9).sum())))
pd.DataFrame(T).round(4).to_csv(D + 'out/tpm.tsv.gz', sep='\t'); pd.DataFrame(C).round(2).to_csv(D + 'out/counts.tsv.gz', sep='\t'); Q = pd.DataFrame(Q); Q.to_csv(D + 'out/salmon_qc.tsv', sep='\t', index=False); print(Q.tail(16).to_string()); print(len(Q), Q.processed.describe())
