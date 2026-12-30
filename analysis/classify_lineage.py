"""Exploratory four-class RNA resemblance; offline; no diagnostic probabilities."""
from pathlib import Path
import json,gzip,re,hashlib,sys
import numpy as np,pandas as pd
from scipy.stats import rankdata
from sklearn.feature_selection import f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import balanced_accuracy_score,confusion_matrix
import sklearn
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path('references');D=R/'lineage';O=Path('results/lineage');O.mkdir(exist_ok=True)
LABELS=np.array(['LUAD','LUSC','MEN','MESO'])
a=json.loads(Path('results/hippo/provenance.json').read_text())['aliases']
def canonical(frame,linear=True):
 frame=frame.copy();frame.index=[a.get(g,g) for g in frame.index]
 return frame.groupby(level=0).sum() if linear else frame.groupby(level=0).mean()
def rank(frame):return frame.rank(axis=1,method='average',pct=True).to_numpy()
def norm(v):
 v=v-v.mean(axis=1,keepdims=True);return v/np.maximum(np.linalg.norm(v,axis=1,keepdims=True),1e-12)
def fit(x,y,k=500):
 f,_=f_classif(x,y);use=np.argsort(np.nan_to_num(f,nan=-1,posinf=1e10))[-min(k,x.shape[1]):]
 centers=np.stack([np.median(x[y==c][:,use],axis=0) for c in LABELS]);scaler=StandardScaler().fit(x[:,use]);lr=LogisticRegression(alpha=10,class_weight='balanced',max_iter=2000).fit(scaler.transform(x[:,use]),y)
 return use,centers,scaler,lr
def predict(model,x):
 use,centers,scaler,lr=model
 similarity=norm(x[:,use])@norm(centers).T
 return similarity,lr.predict(scaler.transform(x[:,use])),lr.decision_function(scaler.transform(x[:,use]))
def oof(x,y):
 sims=np.empty((len(y),4));logit=np.empty((len(y),4));lp=np.empty(len(y),dtype=object);folds=np.zeros(len(y),int)
 for fold,(tr,te) in enumerate(StratifiedKFold(n_splits=5,shuffle=True,random_state=41).split(x,y)):
  assert not set(tr)&set(te);model=fit(x[tr],y[tr]);sims[te],lp[te],logit[te]=predict(model,x[te]);folds[te]=fold
 return sims,lp,logit,folds
# Public reference identities and units. No expression-based removal of difficult samples.
features=json.loads((D/'features.json').read_text())
tree=pd.read_csv(D/'treehouse_log2tpm1.tsv.gz',sep='\t',index_col=0)
meta=pd.read_csv(D/'treehouse_selection.tsv',sep='\t').set_index('th_dataset_id')
ucsf=canonical(pd.read_csv(D/'GSE183653_meningioma_tpm.csv.gz',index_col=0)).T
uw=canonical(pd.read_csv(D/'GSE252291_UWFHCC_log2tpm_122823.txt.gz',sep='\t',index_col=0),False).T
# Ages are available for UCSF; adult primary reference only, before examining case values.
soft=gzip.decompress((D/'GSE183653_family.soft.gz').read_bytes()).decode()
ages={}
for block in soft.split('^SAMPLE = ')[1:]:
 name=re.search(r'^!Sample_description = (M\d+)\s*$',block,re.M);age=re.search(r'^!Sample_characteristics_ch1 = age: ([\d.]+)',block,re.M)
 if name and age:ages[name.group(1)]=float(age.group(1))
assert set(ucsf.index)<=set(ages)
ucsf=ucsf.loc[[s for s in ucsf.index if ages[s]>=18]]
# Independent MESOMICS matrix; normalize using all genes before mapping/restriction.
h=pd.read_csv(R/'hgnc_complete_set.txt',sep='\t',low_memory=False).dropna(subset=['ensembl_gene_id']);mapping=dict(zip(h.ensembl_gene_id,h.symbol))
mat=pd.concat([pd.read_csv(R/f'MESOMICS_gene_FPKM_matrix_{part}.csv',index_col=0) for part in ['1_50','51_100','101_129']],axis=1);mat.columns=mat.columns.str.replace('FPKM.','',regex=False)
clin=pd.read_excel(R/'MESOMICS_TableS2-3_SamplesOverview.xlsx',header=2).set_index('Sample');mi=[i for i in clin.index if i in mat and i!='MESO_054_T'];assert clin.loc[mi,'ID_MESOMICS'].is_unique
meso=mat[mi].div(mat[mi].sum(axis=0),axis=1)*1e6;meso.index=[mapping.get(g.split('.')[0]) for g in meso.index];meso=meso[meso.index.notna()];meso=canonical(meso).T
# Feature presence uses reference annotations only, never the patient's values or label.
candidate_genes=sorted(set(features)&set(meso.columns))
case_symbols={a.get(g,g) for g in pd.read_csv('inputs/RNA_CASE.geneTPM_nodup.csv',usecols=['Gene']).Gene}
missing_before_filter=sorted(set(candidate_genes)-case_symbols)
genes=sorted(set(candidate_genes)&case_symbols);assert len(genes)>15000
pd.Series(genes,name='gene').to_csv(O/'feature_universe.tsv',sep='\t',index=False)
train_ids=meta.index[meta.role=='development'];train=pd.concat([tree.loc[train_ids,genes],np.log2(ucsf[genes]+1).rename(index=lambda s:'UCSF_'+s)])
y=np.r_[meta.loc[train_ids,'label'].to_numpy(),np.repeat('MEN',len(ucsf))];x=rank(train)
assert np.isfinite(x).all() and train.index.is_unique
sim,lp,logit,folds=oof(x,y);pred=LABELS[sim.argmax(axis=1)];best=sim.max(axis=1);margin=np.sort(sim,axis=1)[:,-1]-np.sort(sim,axis=1)[:,-2]
threshold={}
for c in LABELS:
 good=(y==c)&(pred==c);assert good.sum()>10
 threshold[c]={'similarity_min':float(np.quantile(best[good],.05)),'margin_min':float(np.quantile(margin[good],.05))}
def accepted(s,l):
 p=LABELS[s.argmax(axis=1)];m=np.sort(s,axis=1)[:,-1]-np.sort(s,axis=1)[:,-2]
 return np.array([p[i]==l[i] and s[i].max()>=threshold[p[i]]['similarity_min'] and m[i]>=threshold[p[i]]['margin_min'] for i in range(len(s))])
pd.DataFrame({'sample':train.index,'true':y,'fold':folds,'centroid':pred,'logistic':lp,'similarity':best,'margin':margin}).to_csv(O/'heldout_predictions.tsv',sep='\t',index=False)
model=fit(x,y)
metrics={'date':'2026-12-11','classes':LABELS.tolist(),'feature_universe':len(genes),'selected_features':500,'training_counts':dict(pd.Series(y).value_counts().items()),'CV_type':'5-fold stratified sample-held-out; TCGA donor unique; UCSF sample-to-patient linkage not available, so independence of recurrent samples not established','centroid_balanced_accuracy':float(balanced_accuracy_score(y,pred)),'logistic_balanced_accuracy':float(balanced_accuracy_score(y,lp)),'thresholds':threshold,'clinical_calibration':False,'caveat':'Cancer class is partly confounded with study/platform; within-study accuracy is optimistic.'}
# All validation cohorts remain outside training. UW is explicitly a corrected-matrix stress test.
external={'MESOMICS':(np.log2(meso[genes]+1),np.repeat('MESO',len(meso))), 'UW_corrected_stress':(uw[genes],np.repeat('MEN',len(uw)))}
for role in ['external_treehouse','outside_classes']:
 ids=meta.index[meta.role==role];external[role]=(tree.loc[ids,genes],meta.loc[ids,'label'].to_numpy())
external_rows=[]
for source,(frame,truth) in external.items():
 s,l,_=predict(model,rank(frame));p=LABELS[s.argmax(axis=1)];acc=accepted(s,l)
 for i,name in enumerate(frame.index):external_rows.append(dict(source=source,sample=name,true=truth[i],centroid=p[i],logistic=l[i],accepted=bool(acc[i]),similarity=s[i].max(),margin=np.sort(s[i])[-1]-np.sort(s[i])[-2]))
ext=pd.DataFrame(external_rows);ext.to_csv(O/'external_predictions.tsv',sep='\t',index=False)
metrics['external_summary']=[dict(source=src,n=len(d),centroid_agreement=float((d.true==d.centroid).mean()),logistic_agreement=float((d.true==d.logistic).mean()),accepted_fraction=float(d.accepted.mean())) for src,d in ext.groupby('source')]
# Patient scored only after models, thresholds and validation are fixed.
raw=pd.read_csv('inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM;raw.index=[a.get(g,g) for g in raw.index];raw=raw.groupby(level=0).sum();missing=sorted(set(genes)-set(raw.index));assert not missing,missing
patient=np.log2(raw.reindex(genes).to_frame('CASE').T+1);px=rank(patient)
s,l,lg=predict(model,px);primary=LABELS[s[0].argmax()]
case_rows=[dict(model='rank_centroid',label=c,score=float(s[0,i]),score_type='correlation; not probability') for i,c in enumerate(LABELS)]
case_rows += [dict(model='rank_logistic',label=c,score=float(lg[0,i]),score_type='decision score; not probability') for i,c in enumerate(model[3].classes_)]
pd.DataFrame(case_rows).to_csv(O/'case_scores.tsv',sep='\t',index=False)
metrics['patient']={'centroid_top':str(primary),'logistic_top':str(l[0]),'similarity':float(s.max()),'margin':float(np.sort(s[0])[-1]-np.sort(s[0])[-2]),'passes_internal_similarity_gate':bool(accepted(s,l)[0]),'diagnostic_status':'INCONCLUSIVE: external calibration failure and reference sensitivity; no diagnosis assigned','missing_features':missing,'unavailable_symbols_excluded_before_fitting':missing_before_filter}
# Predeclared robustness checks, not optimized to obtain a preferred case label.
scenarios=[]
for k in [100,1000]:
 mm=fit(x,y,k);ss,ll,_=predict(mm,px);scenarios.append(dict(scenario=f'{k}_features',centroid=LABELS[ss[0].argmax()],logistic=ll[0],similarity=float(ss.max())))
sigs=json.loads((R/'signatures.json').read_text());exclude={a.get(g,g) for key in ['Calvet_positive','Calvet_negative','Wang22'] for g in sigs[key]}
keep=np.array([g not in exclude for g in genes]);mm=fit(x[:,keep],y);ss,ll,_=predict(mm,px[:,keep]);scenarios.append(dict(scenario='exclude_TEAD_and_Wang',centroid=LABELS[ss[0].argmax()],logistic=ll[0],similarity=float(ss.max())))
# Replace the meningioma training source entirely; UW correction prevents independent validation claims.
swap=pd.concat([tree.loc[train_ids,genes],uw[genes].rename(index=lambda v:'UW_'+v)]);sy=np.r_[meta.loc[train_ids,'label'],np.repeat('MEN',len(uw))];mm=fit(rank(swap),sy);ss,ll,_=predict(mm,px);scenarios.append(dict(scenario='UW_meningioma_training_stress',centroid=LABELS[ss[0].argmax()],logistic=ll[0],similarity=float(ss.max())))
pd.DataFrame(scenarios).to_csv(O/'case_sensitivity.tsv',sep='\t',index=False)
# Coefficient evidence for the primary logistic top versus its runner-up.
use,centers,scaler,lr=model;order=np.argsort(lg[0]);winner,runner=order[-1],order[-2];terms=scaler.transform(px[:,use])[0]*(lr.coef_[winner]-lr.coef_[runner]);table=pd.DataFrame({'gene':np.array(genes)[use],'case_tpm':raw.reindex(np.array(genes)[use]).values,'logistic_margin_contribution':terms});table.sort_values('logistic_margin_contribution',ascending=False).to_csv(O/'feature_contributions.tsv',sep='\t',index=False)
metrics['margin_contrast']={'winner':str(lr.classes_[winner]),'runner_up':str(lr.classes_[runner]),'intercept_difference':float(lr.intercept_[winner]-lr.intercept_[runner])}
assert np.isclose(terms.sum()+lr.intercept_[winner]-lr.intercept_[runner],lg[0,winner]-lg[0,runner])
(O/'summary.json').write_text(json.dumps(metrics,indent=2))
fig,axes=plt.subplots(1,2,figsize=(11,4.5));cm=confusion_matrix(y,pred,labels=LABELS);axes[0].imshow(cm/cm.sum(axis=1,keepdims=True),vmin=0,vmax=1,cmap='Blues');axes[0].set_xticks(range(4),LABELS);axes[0].set_yticks(range(4),LABELS);axes[0].set_xlabel('Predicted');axes[0].set_ylabel('Reference label');axes[0].set_title('Sample-held-out centroid classification')
for i in range(4):
 for j in range(4):axes[0].text(j,i,str(cm[i,j]),ha='center',va='center',color='white' if cm[i,j]/cm[i].sum()>.5 else 'black')
axes[1].barh(LABELS,s[0],color='#467c89');axes[1].set_xlim(-1,1);axes[1].set_xlabel('Correlation to class centroid (not probability)');axes[1].set_title('Patient resemblance among four classes');fig.suptitle('Exploratory RNA classifier · assay/study effects and incomplete class coverage remain');fig.tight_layout();fig.savefig(O/'classifier_summary.png',dpi=170);plt.close(fig)
inputs=[Path(__file__),Path('results/hippo/provenance.json'),D/'fetch_manifest.json',D/'GSE252291_family.soft.gz',Path('inputs/RNA_CASE.geneTPM_nodup.csv'),D/'treehouse_log2tpm1.tsv.gz',D/'treehouse_selection.tsv',D/'GSE183653_meningioma_tpm.csv.gz',D/'GSE252291_UWFHCC_log2tpm_122823.txt.gz',D/'GSE183653_family.soft.gz',D/'features.json',R/'hgnc_complete_set.txt',R/'signatures.json']+[R/f'MESOMICS_gene_FPKM_matrix_{part}.csv' for part in ['1_50','51_100','101_129']]+[R/'MESOMICS_TableS2-3_SamplesOverview.xlsx']
(O/'manifest.json').write_text(json.dumps({'python':sys.version,'sklearn':sklearn.__version__,'seed':41,'network_during_scoring':False,'input_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},'output_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.name!='manifest.json'}},indent=2))
print(json.dumps(metrics,indent=2));print(pd.DataFrame(scenarios).to_string(index=False));print(table.sort_values('logistic_margin_contribution',ascending=False).head(12).to_string(index=False))
