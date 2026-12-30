"""Fetch public reference-only matrices; no patient data in network requests."""
from pathlib import Path
import json,hashlib,os
from concurrent.futures import ThreadPoolExecutor,as_completed
import certifi
os.environ['SSL_CERT_FILE']=certifi.where()
import pandas as pd,numpy as np,xenaPython as x
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'references/tcga-umap';D.mkdir(exist_ok=True)
GDC_URL='https://api.gdc.cancer.gov/cases'
HOST='https://xena.treehouse.gi.ucsc.edu'
DATASET='Tumor-25.01-Polya_hugo_log2tpm_58581genes_2025-02-27.tsv'

def main():
    import requests
    gdc=D/'gdc_tcga_project_mapping.json'
    params={'filters':json.dumps({'op':'in','content':{'field':'project.program.name','value':['TCGA']}}),'fields':'submitter_id,project.project_id','size':20000,'format':'JSON'}
    if not gdc.exists():
        r=requests.get(GDC_URL,params=params,timeout=90);r.raise_for_status();gdc.write_text(r.text)
    data=json.loads(gdc.read_text())['data'];assert len(data['hits'])==data['pagination']['total']
    mapping={v['submitter_id']:v['project']['project_id'] for v in data['hits']}
    meta_path=ROOT/'references/clinical_Treehouse-Tumor-Compendium-25.01-PolyA_20250131v1.tsv'
    meta=pd.read_csv(meta_path,sep='\t');tcga=meta[meta.study_id.eq('TCGA')].copy()
    tcga['project']=tcga.study_donor_id.map(mapping)
    tcga['specimen_code']=tcga.th_dataset_id.str.split('-').str[3]
    # One available tumor profile per donor; include metastatic codes explicitly,
    # since melanoma TCGA includes many metastatic specimens. No normals selected.
    assert tcga.project.notna().all()
    tcga=tcga[tcga.specimen_code.isin(['01','02','03','05','06','07','08','09'])].sort_values('th_dataset_id').drop_duplicates('study_donor_id')
    tcga.to_csv(D/'eligible_donors.tsv',sep='\t',index=False)
    parts=[q.sample(n=min(100,len(q)),random_state=41).sort_values('th_dataset_id') for _,q in tcga.groupby('project',sort=True)]
    sel=pd.concat(parts);assert sel.study_donor_id.is_unique;sel.to_csv(D/'sample_selection.tsv',sep='\t',index=False)
    counts=tcga.groupby('project').size().rename('eligible').to_frame().join(sel.groupby('project').size().rename('selected'));counts.to_csv(D/'project_counts.tsv',sep='\t')
    genes=json.loads((ROOT/'references/lineage/features.json').read_text())
    ids=sel.th_dataset_id.tolist()
    print(counts.to_string(),flush=True);print('Total',len(ids),'genes',len(genes),flush=True)
    def fetch(start):
        gs=genes[start:start+300];p=D/f'part_{start:05d}.tsv.gz'
        if p.exists():
            f=pd.read_csv(p,sep='\t',index_col=0)
        else:
            _,values=x.dataset_probe_values(HOST,DATASET,ids,gs)
            f=pd.DataFrame(values,index=gs,columns=ids).T.apply(pd.to_numeric)
            assert np.isfinite(f.to_numpy()).all();f.to_csv(p,sep='\t')
        assert f.index.tolist()==ids and f.columns.tolist()==gs
        return start,f
    frames={}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for fut in as_completed([pool.submit(fetch,start) for start in range(0,len(genes),300)]):
            start,f=fut.result();frames[start]=f;print('cached',len(frames),'/',int(np.ceil(len(genes)/300)),flush=True)
    pd.concat([frames[k] for k in sorted(frames)],axis=1).to_csv(D/'reference_log2tpm1.tsv.gz',sep='\t')
    inputs=[gdc,meta_path,ROOT/'references/lineage/features.json',Path(__file__)]
    manifest={'public_queries_only':True,'gdc_url':GDC_URL,'gdc_params':params,'xena_host':HOST,'xena_dataset':DATASET,'seed':41,'samples':len(ids),'projects':len(counts),'genes':len(genes),'selection':'At most 100 unique tumor donors per GDC project; seed 41; TCGA specimen types retained in selection table; no normal samples','sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs+list(D.glob('*.tsv*'))}}
    (D/'fetch_manifest.json').write_text(json.dumps(manifest,indent=2))
if __name__=='__main__':main()
