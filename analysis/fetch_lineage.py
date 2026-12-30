"""Public processed reference acquisition only; no patient values sent."""
from pathlib import Path
import os,json,hashlib
import certifi
os.environ['SSL_CERT_FILE']=certifi.where()
import pandas as pd,numpy as np,xenaPython as x,requests
R=Path('references');O=R/'lineage';O.mkdir(exist_ok=True)
sources={}
for accession,filename in [('GSE183653','GSE183653_meningioma_tpm.csv.gz'),('GSE252291','GSE252291_UWFHCC_log2tpm_122823.txt.gz')]:
 base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{accession[:-3]}nnn/{accession}'
 sources[filename]=base+'/suppl/'+filename
 sources[accession+'_family.soft.gz']=base+'/soft/'+accession+'_family.soft.gz'
 sources[accession+'.txt']=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession}&targ=self&form=text&view=full'
for name,url in sources.items():
 if not (O/name).exists():
  response=requests.get(url,timeout=120);response.raise_for_status();(O/name).write_bytes(response.content)
a=json.loads(Path('results/hippo/provenance.json').read_text())['aliases']
u=pd.read_csv(O/'GSE183653_meningioma_tpm.csv.gz',index_col=0);u.index=[a.get(g,g) for g in u.index];u=u.groupby(level=0).sum()
v=pd.read_csv(O/'GSE252291_UWFHCC_log2tpm_122823.txt.gz',sep='\t',index_col=0);v.index=[a.get(g,g) for g in v.index]
h=pd.read_csv(R/'hgnc_complete_set.txt',sep='\t',low_memory=False)
protein={a.get(g,g) for g in h.loc[h.locus_group.eq('protein-coding gene') & h.status.eq('Approved'),'symbol']}
avail=set(json.loads((R/'treehouse_genes.json').read_text()))
genes=sorted(protein&set(u.index)&set(v.index)&avail)
assert len(genes)>15000
(O/'features.json').write_text(json.dumps(genes))
m=pd.read_csv(R/'clinical_Treehouse-Tumor-Compendium-25.01-PolyA_20250131v1.tsv',sep='\t')
labels={'mesothelioma':'MESO','lung adenocarcinoma':'LUAD','lung squamous cell carcinoma':'LUSC','meningioma':'MEN'}
parts=[]
for disease,label in labels.items():
 q=m[(m.disease==disease)&(m.study_id=='TCGA')].sort_values('th_dataset_id').drop_duplicates('study_donor_id')
 if len(q):
  if label!='MESO':q=q.sample(n=min(160,len(q)),random_state=41).sort_values('th_dataset_id')
  q=q.copy();q['label']=label;q['role']='development';parts.append(q)
# Unmodelled cancers are challenge controls, never a catch-all training class.
for disease in ['breast invasive carcinoma','bladder urothelial carcinoma','glioblastoma multiforme','brain lower grade glioma']:
 q=m[(m.disease==disease)&m.study_id.eq('TCGA')].drop_duplicates('study_donor_id').sort_values('th_dataset_id').head(20).copy()
 if len(q):q['label']=disease;q['role']='outside_classes';parts.append(q)
q=m[m.disease.isin(labels)&~m.study_id.eq('TCGA')].copy();q['label']=q.disease.map(labels);q['role']='external_treehouse'
# IDs S01/S02 can be repeat samples of one individual when donor fields are missing.
q['dedup_key']=q.study_donor_id.where(~q.study_donor_id.isin(['unavailable','unknown']),q.th_dataset_id.str.replace(r'_S\d+$','',regex=True))
q=q.sort_values('th_dataset_id').drop_duplicates('dedup_key');parts.append(q)
sel=pd.concat(parts,ignore_index=True);sel.to_csv(O/'treehouse_selection.tsv',sep='\t',index=False)
ids=sel.th_dataset_id.tolist();frames=[]
host='https://xena.treehouse.gi.ucsc.edu';ds='Tumor-25.01-Polya_hugo_log2tpm_58581genes_2025-02-27.tsv'
for start in range(0,len(genes),400):
 gs=genes[start:start+400];path=O/f'treehouse_part_{start:05d}.tsv.gz'
 if path.exists():
  f=pd.read_csv(path,sep='\t',index_col=0);assert f.index.tolist()==ids and f.columns.tolist()==gs
 else:
  _,vals=x.dataset_probe_values(host,ds,ids,gs);f=pd.DataFrame(vals,index=gs,columns=ids).T.apply(pd.to_numeric);assert np.isfinite(f.to_numpy()).all();f.to_csv(path,sep='\t')
 frames.append(f);print(start+len(gs),'/',len(genes),flush=True)
pd.concat(frames,axis=1).to_csv(O/'treehouse_log2tpm1.tsv.gz',sep='\t')
manifest={'date':'2026-12-11','host':host,'dataset':ds,'public_query_only':True,'source_urls':sources,'fetch_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'features':len(genes),'samples':len(ids),'selection':'All 87 TCGA MESO; seed-41 160 TCGA LUAD and 160 LUSC; designated external and outside-class controls','sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file() and p.name!='fetch_manifest.json'}}
(O/'fetch_manifest.json').write_text(json.dumps(manifest,indent=2));print(sel.groupby(['role','label']).size())
