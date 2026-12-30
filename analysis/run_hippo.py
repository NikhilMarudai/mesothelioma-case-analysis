from pathlib import Path
import os,json,re,hashlib
import certifi
os.environ['SSL_CERT_FILE']=certifi.where()
import numpy as np,pandas as pd,requests,xenaPython as x
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path('references'); O=Path('results/hippo'); O.mkdir(exist_ok=True)
text=(R/'Calvet2022-supplement.txt').read_text()
plus=re.search(r'List of\s+249 positive.*?genes\. (.*?)List of 233 negative',text).group(1)
minus=re.search(r'List of 233 negative.*?genes (.*?)List of the 85',text).group(1)
parse=lambda s:re.findall(r'\b[A-Z][A-Z0-9-]*\b',s)
plus,minus=parse(plus),parse(minus)
assert len(plus)==249 and len(minus)==233,(len(plus),len(minus))
alias={'CCN1':'CYR61','CCN2':'CTGF','CCN3':'NOV','CCN4':'WISP1','CCN5':'WISP2','CCN6':'WISP3','CAVIN1':'PTRF','TENT5B':'FAM46B','GRAMD2B':'GRAMD3','HASPIN':'GSG2','LHFPL6':'LHFP','PIP4P2':'TMEM55A'}
# Published lists retained verbatim; aliases harmonized only when resolving expression.
wang='MYOF AMOTL2 LATS2 CTGF CYR61 ANKRD1 ASAP1 AXL F3 IGFBP3 CRIM1 FJX1 FOXF2 GADD45A CCDC80 NT5E DOCK5 PTPN14 ARHGEF17 NUAK2 TGFB2 RBMS3'.split()
panels={
 'core_targets':'CTGF CYR61 ANKRD1 AMOTL2',
 'fibro_ECM':'COL1A1 COL1A2 COL3A1 DCN LUM FAP PDGFRA',
 'immune':'PTPRC CD3D CD3E CD68 LST1 TYROBP',
 'astroglial':'GFAP AQP4 ALDH1L1 SLC1A3',
 'neuronal':'RBFOX3 SNAP25 SYT1',
 'epithelial':'KRT8 KRT18 KRT19 EPCAM',
 'proliferation':'MKI67 TOP2A PCNA MCM2 MCM4 MCM6',
 'hippo_components':'NF2 LATS1 LATS2 STK3 STK4 SAV1 MOB1A MOB1B YAP1 WWTR1 TEAD1 TEAD2 TEAD3 TEAD4 VGLL4 AMOT AMOTL1 AMOTL2 PTPN14 WWC1 WWC2 FAT1 FAT4 DCHS1 AJUBA LIMD1 WTIP TAOK1 TAOK2 TAOK3 RASSF1 RASSF2 RASSF5 BAP1 CDKN2A CDKN2B MTAP',
 'related_outputs':'AXL CCND1 MYC BIRC5 BCL2L1 AREG EREG FGF2 FSTL1 FSTL3 SERPINE1 THBS1 TGFB1 TGFB2 ITGA6 ITGB1 SOX9 SNAI1 SNAI2 ZEB1 ZEB2 MSLN CALB2 WT1 D2HGDH PDPN UPK3B'}
panels={k:v.split() for k,v in panels.items()}
sigs={'Calvet_positive':plus,'Calvet_negative':minus,'Wang22':wang,**panels}
(R/'signatures.json').write_text(json.dumps(sigs,indent=2))
meta=pd.read_csv(R/'clinical_Treehouse-Tumor-Compendium-25.01-PolyA_20250131v1.tsv',sep='\t')
meta=meta[meta.study_id.eq('TCGA')].copy()
assert meta.th_dataset_id.is_unique
print('TCGA samples',len(meta), 'MESO',sum(meta.disease.str.contains('mesothelioma',case=False)),flush=True)
sigs={k:[alias.get(g,g) for g in gs] for k,gs in sigs.items()}
genes=sorted(set(sum(sigs.values(),[])))
avail=set(json.loads((R/'treehouse_genes.json').read_text()))
genes=[g for g in genes if g in avail]
host='https://xena.treehouse.gi.ucsc.edu'; ds='Tumor-25.01-Polya_hugo_log2tpm_58581genes_2025-02-27.tsv'
cache=R/'treehouse_tcga_panel.tsv.gz'
if cache.exists():
 ref=pd.read_csv(cache,sep='\t',index_col=0)
 missing=[g for g in genes if g not in ref]
 if missing:
  _,a=x.dataset_probe_values(host,ds,meta.th_dataset_id.tolist(),missing)
  ref=pd.concat([ref,pd.DataFrame(a,index=missing,columns=meta.th_dataset_id).T.apply(pd.to_numeric,errors='coerce')],axis=1)
  ref.to_csv(cache,sep='\t')
else:
 parts=[]
 for start in range(0,len(genes),80):
  gs=genes[start:start+80];_,a=x.dataset_probe_values(host,ds,meta.th_dataset_id.tolist(),gs)
  parts.append(pd.DataFrame(a,index=gs,columns=meta.th_dataset_id).T.apply(pd.to_numeric,errors='coerce'))
  print('Retrieved',start+len(gs),'/',len(genes),flush=True)
 ref=pd.concat(parts,axis=1); ref.to_csv(cache,sep='\t')
assert ref.index.tolist()==meta.th_dataset_id.tolist()
raw=pd.read_csv('inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM
raw.index=[alias.get(g,g) for g in raw.index];raw=raw.groupby(level=0).sum()
patient=np.log2(raw.reindex(ref.columns)+1)
coverage=[]
for k,gs in sigs.items():
 used=[g for g in gs if g in ref and pd.notna(patient[g]) and ref[g].notna().all()]
 coverage.append({'signature':k,'expected':len(gs),'used':len(used),'missing':','.join(set(gs)-set(used))});sigs[k]=used
pd.DataFrame(coverage).to_csv(O/'signature_coverage.tsv',sep='\t',index=False)
allx=pd.concat([ref,pd.DataFrame([patient],index=['CASE'])])
meso=meta.loc[meta.disease.str.contains('mesothelioma',case=False),'th_dataset_id'].tolist()
assert len(meso)==87
mu=ref.loc[meso].mean();sd=ref.loc[meso].std(ddof=1).replace(0,np.nan)
z=(allx-mu)/sd
scores=pd.DataFrame(index=allx.index)
p=sigs['Calvet_positive'];n=sigs['Calvet_negative'];u=sorted(set(p+n))
ranks=allx[u].rank(axis=1,method='average',pct=True)
scores['TEAD482']=ranks[p].mean(axis=1)-ranks[n].mean(axis=1)
scores['Wang22_z']=z[sigs['Wang22']].mean(axis=1)
for k in panels:
 if k not in ['hippo_components','related_outputs']:scores[k+'_z']=z[sigs[k]].mean(axis=1)
# Simple robustness analyses: remove proliferation genes and published-score overlap with mixture markers.
excluded=set(sum([panels[k] for k in ['fibro_ECM','immune','astroglial','neuronal','epithelial','proliferation']],[]))
p2=[g for g in p if g not in excluded];n2=[g for g in n if g not in excluded]
r2=allx[p2+n2].rank(axis=1,pct=True)
scores['TEAD_marker_excluded']=r2[p2].mean(axis=1)-r2[n2].mean(axis=1)
# Exploratory compositional adjustment: reference fit; leave-one-out predictions for fair reference residuals.
features=['fibro_ECM_z','immune_z','proliferation_z']
X=np.column_stack([np.ones(len(meso)),scores.loc[meso,features].values]);xp=np.r_[1,scores.loc['CASE',features].values]
for target in ['TEAD482','Wang22_z']:
 y=scores.loc[meso,target].values;b=np.linalg.lstsq(X,y,rcond=None)[0]
 h=np.sum(X*(X@np.linalg.pinv(X.T@X)),axis=1)
 residual=(y-X@b)/(1-h)
 scores.loc[meso,target+'_adjusted']=residual
 scores.loc['CASE',target+'_adjusted']=scores.loc['CASE',target]-xp@b
 print(target,'adjustment coefficients',dict(zip(['intercept']+features,b)),flush=True)
summary=[]
for col in scores:
 vals=scores.loc[meso,col].dropna();v=scores.loc['CASE',col]
 summary.append(dict(metric=col,case=v,reference_n=len(vals),reference_median=vals.median(),reference_q05=vals.quantile(.05),reference_q95=vals.quantile(.95),percentile=100*((vals<v).sum()+.5*(vals==v).sum())/len(vals)))
summary=pd.DataFrame(summary);summary.to_csv(O/'score_summary.tsv',sep='\t',index=False)
scores.join(meta.set_index('th_dataset_id')[['disease','study_donor_id']]).to_csv(O/'sample_scores.tsv',sep='\t')
rows=[]
for g in allx:
 vals=ref.loc[meso,g];v=patient[g]
 rows.append(dict(gene=g,case_tpm=2**v-1,meso_median_tpm=2**vals.median()-1,z=z.loc['CASE',g],percentile=100*((vals<v).sum()+.5*(vals==v).sum())/len(vals),sets=','.join(k for k,vv in sigs.items() if g in vv)))
pd.DataFrame(rows).to_csv(O/'gene_results.tsv',sep='\t',index=False)
# Within-mesothelioma associations are proxies, never inferred fractions.
corr=[]
for s in ['TEAD482','Wang22_z']:
 for f in features+['astroglial_z','neuronal_z','epithelial_z']:
  rho,pv=spearmanr(scores.loc[meso,s],scores.loc[meso,f]);corr.append(dict(score=s,proxy=f,rho=rho,p=pv))
pd.DataFrame(corr).to_csv(O/'mixture_correlations.tsv',sep='\t',index=False)
# Validate against authors' same-donor public scores (different quantification; not independent replication).
u='https://raw.githubusercontent.com/owkin/HE2TEAD/4250cf1e00c9318387eacf6691e8d5e75e43d1f1/assets/activity_signature/MESO.csv'
r=requests.get(u);r.raise_for_status();(R/'HE2TEAD_MESO.csv').write_text(r.text)
print('Author CSV',r.text[:200],flush=True)
fig,axs=plt.subplots(2,3,figsize=(13,8))
for ax,c in zip(axs.flat,['TEAD482','Wang22_z','core_targets_z','fibro_ECM_z','immune_z','astroglial_z']):
 vals=scores.loc[meso,c];ax.hist(vals,bins=18,color='#8faec2');ax.axvline(scores.loc['CASE',c],color='#bf392b',lw=2,label='Brain metastasis');ax.set_title(c);ax.set_ylabel('TCGA MESO specimens');ax.legend(fontsize=8)
fig.suptitle('Exploratory Hippo–YAP scores: case versus 87 Treehouse TCGA mesotheliomas\nCross-platform, primary-versus-metastatic comparison; red line is the case')
fig.tight_layout();fig.savefig(O/'pathway_scores.png',dpi=170)
manifest={'host':host,'dataset':ds,'reference_n':len(ref),'meso_n':len(meso),'aliases':alias,'score_gene_counts':{'positive':len(p),'negative':len(n)},'files':{str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in [Path('inputs/RNA_CASE.geneTPM_nodup.csv'),cache,R/'signatures.json']}}
(O/'provenance.json').write_text(json.dumps(manifest,indent=2))
print(summary.to_string(index=False),flush=True)
