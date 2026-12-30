from pathlib import Path
import json,hashlib,platform
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path('results/hippo');a=pd.read_csv(O/'sample_scores.tsv',sep='\t',index_col=0);a=a[a.disease.eq('mesothelioma')|a.index.isin(['CASE'])];b=pd.read_csv(O/'mesomics_sample_scores.tsv',sep='\t',index_col=0)
fig,axs=plt.subplots(2,3,figsize=(13,8))
for ax,col,title in zip(axs.flat,['TEAD482','Wang22_z','core_targets_z','fibro_ECM_z','immune_z','astroglial_z'],['Broad TEAD effectors (482 genes)','Wang YAP/TAZ targets (22 genes)','CTGF, CYR61, ANKRD1, AMOTL2','Fibroblast / ECM marker proxy','Immune marker proxy','Astroglial marker proxy']):
 for i,(label,ss,color) in enumerate([('Treehouse TCGA (87)',a,'#35759a'),('MESOMICS (109)',b,'#b88334')]):
  vals=ss.drop(index='CASE')[col].sort_values();ax.plot(vals,np.arange(1,len(vals)+1)/len(vals)*100,color=color,label=label);v=ss.loc['CASE',col];pct=100*(vals<v).mean();ax.scatter([v],[pct],color=color,edgecolors='black',s=70,zorder=5)
 ax.set_title(title);ax.set_ylabel('Reference percentile');ax.set_xlabel('Score (dots = case)');ax.set_ylim(-3,105);ax.grid(alpha=.15)
axs[0,0].legend(fontsize=8,loc='lower right');fig.suptitle('Hippo–YAP bulk-RNA analysis\nExploratory cross-platform comparisons; marker scores do not estimate cell fractions',fontsize=14);fig.tight_layout();fig.savefig(O/'two_cohort_scores.png',dpi=180)
# Numerical independent check: rank difference equals pairwise positive/negative superiority minus 0.5.
sg=json.load(open('references/signatures.json'));aliases=json.load(open(O/'provenance.json'))['aliases'];raw=pd.read_csv('inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM;raw.index=[aliases.get(g,g) for g in raw.index];raw=raw.groupby(level=0).sum();p=raw[[aliases.get(g,g) for g in sg['Calvet_positive']]].values;n=raw[[aliases.get(g,g) for g in sg['Calvet_negative']]].values
brute=((p[:,None]>n).mean()+.5*(p[:,None]==n).mean())-.5
assert abs(brute-a.loc['CASE','TEAD482'])<1e-12
assert abs(a.loc['CASE','TEAD482']-b.loc['CASE','TEAD482'])<1e-12
for filename in ['signature_coverage.tsv','mesomics_coverage.tsv']:
 cov=pd.read_csv(O/filename,sep='\t');assert (cov.used==cov.expected).all()
# Retain cross-cohort per-gene comparisons in the reproducible report generation.
refm=pd.read_csv('references/mesomics_panel_log2tpm.tsv.gz',sep='\t',index_col=0)
g=pd.read_csv(O/'gene_results.tsv',sep='\t')
g['mesomics_percentile']=[100*(refm[x.gene]<np.log2(x.case_tpm+1)).mean() if x.gene in refm else np.nan for x in g.itertuples()]
g.to_csv(O/'gene_results.tsv',sep='\t',index=False)
manifest={'date':'2026-12-05','python':platform.python_version(),'pairwise_formula_check_passed':True,'both_cohorts_same_case_TEAD_score':True,'no_patient_data_uploaded_to_public_analysis_services':True,'mesomics_commit':json.load(open('references/mesomics_tree.json'))['sha'],'files':{str(f):hashlib.sha256(f.read_bytes()).hexdigest() for root in ['analysis','references','results/hippo'] for f in Path(root).glob('*') if f.is_file() and f.name!='analysis_manifest.json'}}
(O/'analysis_manifest.json').write_text(json.dumps(manifest,indent=2))
print('Validation passed; figure and provenance manifest written.')
