import json
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
O=Path('results/hippo');ref=pd.read_csv('references/treehouse_tcga_panel.tsv.gz',sep='\t',index_col=0);s=pd.read_csv(O/'sample_scores.tsv',sep='\t',index_col=0)
meso=s.index[s.disease.eq('mesothelioma')];a=pd.read_csv('references/HE2TEAD_MESO.csv').set_index('Case.ID');v=s.loc[meso,['TEAD482']].copy();v.index=v.index.str[:12];v=v.join(a);v.to_csv(O/'author_score_validation.tsv',sep='\t')
assert len(v)==87 and v.notna().all().all()
rho=float(spearmanr(v.TEAD482,v.TEAD_500).statistic);assert rho>.95
coverage=pd.read_csv(O/'signature_coverage.tsv',sep='\t');assert (coverage.expected==coverage.used).all()
clin=pd.read_csv('references/TCGA_MESO_clinical.tsv',sep='\t').set_index('sampleID');print(clin.histological_type.value_counts().to_string())
rows=[]
def result(name,vals,val):
 rows.append(dict(analysis=name,n=len(vals),case=val,percentile=100*((vals<val).sum()+.5*(vals==val).sum())/len(vals)))
for hist,ids in clin.groupby('histological_type').groups.items():
 for col in ['TEAD482','Wang22_z']:result(hist+' '+col,s.loc[ids,col],s.loc['CASE',col])
for d,ids in s.drop(index='CASE').groupby('disease').groups.items():
 result('disease: '+d,s.loc[ids,'TEAD482'],s.loc['CASE','TEAD482'])
g=pd.read_csv(O/'gene_results.tsv',sep='\t').set_index('gene');w=g.index[g.sets.str.contains('Wang22')].tolist();z=(ref.loc[meso,w]-ref.loc[meso,w].mean())/ref.loc[meso,w].std();case=g.loc[w,'z']
result('Wang22 median z',z.median(axis=1),case.median())
result('Wang22 winsorized +/-3',z.clip(-3,3).mean(axis=1),case.clip(-3,3).mean())
loo=[]
for gene in w:
 gs=[v for v in w if v!=gene];vals=z[gs].mean(axis=1);val=case[gs].mean();pct=100*(vals<val).mean();loo.append({'removed_gene':gene,'case':val,'percentile':pct})
pd.DataFrame(loo).to_csv(O/'wang_leave_one_out.tsv',sep='\t',index=False)
pd.DataFrame(rows).to_csv(O/'sensitivity_results.tsv',sep='\t',index=False)
report={'full_signature_coverage':True,'authors_same_donor_spearman':rho,'authors_matched_n':len(v),'wang_leave_one_out_percentile_range':[min(r['percentile'] for r in loo),max(r['percentile'] for r in loo)],'donor_unique_meso':s.loc[meso,'study_donor_id'].is_unique}
assert report['donor_unique_meso'];(O/'validation.json').write_text(json.dumps(report,indent=2));print(report);print(pd.DataFrame(rows).to_string(index=False))
