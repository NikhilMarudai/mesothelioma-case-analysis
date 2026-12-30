import json,gzip,re
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
R=Path('references');O=Path('results/hippo')
alias=json.load(open(O/'provenance.json'))['aliases'];sigs=json.load(open(R/'signatures.json'));sigs={k:[alias.get(g,g) for g in gs] for k,gs in sigs.items()}
h=pd.read_csv(R/'hgnc_complete_set.txt',sep='\t',low_memory=False).dropna(subset=['ensembl_gene_id']);mapping=dict(zip(h.ensembl_gene_id,h.symbol))
# Resolve renamed symbols using HGNC stable Ensembl IDs and previous-symbol records.
for gene in sorted(set(sum(sigs.values(),[]))):
 matches=h[h.symbol.eq(gene)|h.prev_symbol.fillna('').str.split('|').apply(lambda ss:gene in ss)]
 if len(matches)==1:
  mapping[matches.iloc[0].ensembl_gene_id]=gene
mat=pd.concat([pd.read_csv(R/('MESOMICS_gene_FPKM_matrix_'+x+'.csv'),index_col=0) for x in ['1_50','51_100','101_129']],axis=1)
assert mat.index.is_unique and mat.columns.is_unique and mat.notna().all().all() and (mat>=0).all().all()
mat.columns=mat.columns.str.replace('FPKM.','',regex=False)
clin=pd.read_excel(R/'MESOMICS_TableS2-3_SamplesOverview.xlsx',header=2).set_index('Sample')
ids=[v for v in clin.index if v in mat and v!='MESO_054_T'];assert clin.loc[ids,'ID_MESOMICS'].is_unique
# Use all quantified genes to convert FPKM to TPM, before restricting to mapped signature genes.
tpm=(mat[ids].div(mat[ids].sum(axis=0),axis=1)*1e6).copy()
names=[mapping.get(g.split('.')[0]) for g in tpm.index];tpm['symbol']=[alias.get(g,g) for g in names];tpm=tpm.dropna(subset=['symbol']).groupby('symbol').sum()
ref=np.log2(tpm.T+1)
raw=pd.read_csv('inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM;raw.index=[alias.get(g,g) for g in raw.index];raw=raw.groupby(level=0).sum();pat=np.log2(raw+1)
coverage=[]
for k,gs in sigs.items():
 used=[g for g in gs if g in ref and g in pat];coverage.append(dict(signature=k,expected=len(gs),used=len(used),missing=','.join(set(gs)-set(used))));sigs[k]=used
pd.DataFrame(coverage).to_csv(O/'mesomics_coverage.tsv',sep='\t',index=False)
allx=pd.concat([ref,pd.DataFrame([pat.reindex(ref.columns)],index=['CASE'])]);z=(allx-ref.mean())/ref.std().replace(0,np.nan)
p=sigs['Calvet_positive'];n=sigs['Calvet_negative'];rank=allx[p+n].rank(axis=1,pct=True)
s=pd.DataFrame(index=allx.index);s['TEAD482']=rank[p].mean(axis=1)-rank[n].mean(axis=1);s['Wang22_z']=z[sigs['Wang22']].mean(axis=1)
for k in ['core_targets','fibro_ECM','immune','astroglial','neuronal','epithelial','proliferation']:s[k+'_z']=z[sigs[k]].mean(axis=1)
rows=[]
for label,ix in [('all',ids)]+[(typ,list(ii)) for typ,ii in clin.loc[ids].groupby('Type').groups.items()]:
 for col in s:
  v=s.loc['CASE',col];vals=s.loc[ix,col];rows.append(dict(cohort=label,metric=col,n=len(ix),case=v,median=vals.median(),q95=vals.quantile(.95),percentile=100*((vals<v).sum()+.5*(vals==v).sum())/len(vals)))
s.join(clin[['Type','Purity.Patho','Purity.RNA']]).to_csv(O/'mesomics_sample_scores.tsv',sep='\t');pd.DataFrame(rows).to_csv(O/'mesomics_summary.tsv',sep='\t',index=False)
c=[]
for col in ['TEAD482','Wang22_z']:
 for pcol in ['Purity.Patho','Purity.RNA']:
  vv=s.loc[ids,[col]].join(clin[pcol]).dropna();rho,pv=spearmanr(vv[col],vv[pcol]);c.append(dict(score=col,purity_measure=pcol,n=len(vv),rho=rho,p=pv))
pd.DataFrame(c).to_csv(O/'mesomics_purity_correlations.tsv',sep='\t',index=False)
print(pd.DataFrame(coverage).head(3).to_string(index=False));print(pd.DataFrame(rows).query("cohort=='all' or metric=='TEAD482'").to_string(index=False));print(pd.DataFrame(c).to_string(index=False))
ref.reindex(columns=sorted(set(sum(sigs.values(),[])))).to_csv(R/'mesomics_panel_log2tpm.tsv.gz',sep='\t')
