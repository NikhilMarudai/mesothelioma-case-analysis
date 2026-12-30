import json
from pathlib import Path
import numpy as np,pandas as pd
O=Path('results/hippo');a=json.load(open(O/'provenance.json'))['aliases'];sg=json.load(open('references/signatures.json'));sg={k:[a.get(g,g) for g in v] for k,v in sg.items()};hall={}
for line in open('references/h.all.v2025.1.Hs.symbols.gmt'):
 parts=line.strip().split('\t');hall[parts[0]]=set(a.get(g,g) for g in parts[2:])
raw=pd.read_csv('inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM;raw.index=[a.get(g,g) for g in raw.index];pat=np.log2(raw.groupby(level=0).sum()+1)
rows=[]
for label,file in [('Treehouse_TCGA','references/treehouse_tcga_panel.tsv.gz'),('MESOMICS','references/mesomics_panel_log2tpm.tsv.gz')]:
 ref=pd.read_csv(file,sep='\t',index_col=0)
 if label=='Treehouse_TCGA':
  ss=pd.read_csv(O/'sample_scores.tsv',sep='\t',index_col=0);ref=ref.loc[ss.index[ss.disease.eq('mesothelioma')]]
 for name,ex in [('exclude_E2F_G2M',hall['HALLMARK_E2F_TARGETS']|hall['HALLMARK_G2M_CHECKPOINT']),('exclude_EMT',hall['HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION']),('exclude_E2F_G2M_EMT',hall['HALLMARK_E2F_TARGETS']|hall['HALLMARK_G2M_CHECKPOINT']|hall['HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION'])]:
  p=[g for g in sg['Calvet_positive'] if g not in ex];n=[g for g in sg['Calvet_negative'] if g not in ex]
  rr=pd.concat([ref[p+n],pd.DataFrame([pat[p+n]],index=['CASE'])]).rank(axis=1,pct=True);sc=rr[p].mean(axis=1)-rr[n].mean(axis=1);v=sc['CASE'];vals=sc.drop('CASE');rows.append(dict(cohort=label,analysis=name,positive_genes=len(p),negative_genes=len(n),case=v,percentile=100*(vals<v).mean()))
 # Same exploratory mixture+proliferation adjustment independently in each cohort.
 ss=pd.read_csv(O/('sample_scores.tsv' if label=='Treehouse_TCGA' else 'mesomics_sample_scores.tsv'),sep='\t',index_col=0)
 features=['fibro_ECM_z','immune_z','proliferation_z'];X=np.column_stack([np.ones(len(ref)),ss.loc[ref.index,features].values]);xp=np.r_[1,ss.loc['CASE',features].values];hat=np.sum(X*(X@np.linalg.pinv(X.T@X)),axis=1)
 for target in ['TEAD482','Wang22_z']:
  y=ss.loc[ref.index,target].values;b=np.linalg.lstsq(X,y,rcond=None)[0];v=ss.loc['CASE',target]-xp@b;res=(y-X@b)/(1-hat);rows.append(dict(cohort=label,analysis=target+'_adjusted',case=v,percentile=100*(res<v).mean()))
pd.DataFrame(rows).to_csv(O/'extended_sensitivity.tsv',sep='\t',index=False);print(pd.DataFrame(rows).to_string(index=False))
