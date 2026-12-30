"""Reference-only, label-unsupervised TCGA UMAP; patient transformed afterward.
No network requests. This map is not a diagnostic classifier.
"""
from pathlib import Path
import json,hashlib,sys
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA
from sklearn.cluster import HDBSCAN
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import adjusted_rand_score,adjusted_mutual_info_score
from sklearn.manifold import trustworthiness
import sklearn,umap
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from adjustText import adjust_text
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'references/tcga-umap';O=ROOT/'results/tcga-umap'
NAMES={'ACC':'Adrenocortical carcinoma','BLCA':'Bladder urothelial carcinoma','BRCA':'Breast invasive carcinoma','CESC':'Cervical cancer','CHOL':'Cholangiocarcinoma','COAD':'Colon adenocarcinoma','DLBC':'Diffuse large B-cell lymphoma','ESCA':'Esophageal carcinoma','GBM':'Glioblastoma','HNSC':'Head/neck squamous carcinoma','KICH':'Kidney chromophobe','KIRC':'Kidney clear cell carcinoma','KIRP':'Kidney papillary carcinoma','LAML':'Acute myeloid leukemia','LGG':'Lower-grade glioma','LIHC':'Liver hepatocellular carcinoma','LUAD':'Lung adenocarcinoma','LUSC':'Lung squamous carcinoma','MESO':'Mesothelioma','OV':'Ovarian serous carcinoma','PAAD':'Pancreatic adenocarcinoma','PCPG':'Pheochromocytoma/paraganglioma','PRAD':'Prostate adenocarcinoma','READ':'Rectum adenocarcinoma','SARC':'Sarcoma','SKCM':'Cutaneous melanoma','STAD':'Stomach adenocarcinoma','TGCT':'Testicular germ cell tumor','THCA':'Thyroid carcinoma','THYM':'Thymoma','UCEC':'Uterine endometrial carcinoma','UCS':'Uterine carcinosarcoma','UVM':'Uveal melanoma'}

def rank_rows(x):return pd.DataFrame(x).rank(axis=1,pct=True,method='average').to_numpy(dtype=np.float32)
def cluster_metrics(labels,clusters):
    keep=clusters>=0
    def measures(mask):
        return dict(ARI=float(adjusted_rand_score(labels[mask],clusters[mask])),AMI=float(adjusted_mutual_info_score(labels[mask],clusters[mask]))) if mask.sum()>1 else dict(ARI=None,AMI=None)
    return dict(n_clusters=len(set(clusters)-{-1}),coverage=float(keep.mean()),with_noise=measures(np.ones(len(labels),bool)),assigned_only=measures(keep))
def reference_neighbors(x,labels,k=15):
    dist,idx=NearestNeighbors(n_neighbors=k+1).fit(x).kneighbors(x)
    # Explicitly remove self by identity; duplicates can change neighbor order.
    ids=np.array([row[row!=i][:k] for i,row in enumerate(idx)])
    ds=np.array([rowd[rowi!=i][:k] for i,(rowd,rowi) in enumerate(zip(dist,idx))])
    agreement=(labels[ids]==labels[:,None]).mean(axis=1)
    return ids,ds,agreement

def main():
    O.mkdir(exist_ok=True)
    meta=pd.read_csv(D/'sample_selection.tsv',sep='\t').set_index('th_dataset_id')
    ref=pd.read_csv(D/'reference_log2tpm1.tsv.gz',sep='\t',index_col=0).loc[meta.index]
    aliases=json.loads((ROOT/'results/hippo/provenance.json').read_text())['aliases']
    raw=pd.read_csv(ROOT/'inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM
    assert pd.api.types.is_numeric_dtype(raw) and np.isfinite(raw.to_numpy()).all() and (raw>=0).all(), 'Patient TPM must be finite and nonnegative'
    raw.index=[aliases.get(g,g) for g in raw.index];raw=raw.groupby(level=0).sum(min_count=1)
    missing=sorted(set(ref.columns)-set(raw.index));genes=np.array(sorted(set(ref.columns)&set(raw.index)))
    x=rank_rows(ref.loc[:,genes].to_numpy());px=rank_rows(raw.reindex(genes).to_numpy()[None,:])
    assert np.isfinite(x).all() and np.isfinite(px).all() and meta.study_donor_id.is_unique
    labels=meta.project.str.replace('TCGA-','',regex=False).to_numpy();projects=sorted(set(labels));assert set(projects)==set(NAMES)
    variance=np.var(x,axis=0);use=np.argsort(variance)[-2000:];z=x[:,use];pz=px[:,use]
    pd.DataFrame({'gene':genes,'reference_rank_variance':variance,'selected_for_PCA':np.isin(np.arange(len(genes)),use)}).to_csv(O/'gene_selection.tsv',sep='\t',index=False)
    pca=PCA(n_components=50,svd_solver='randomized',random_state=41)
    pc=pca.fit_transform(z);pp=pca.transform(pz)
    print('PCA complete',float(pca.explained_variance_ratio_.sum()),flush=True)
    ref_pc=meta[['project','study_donor_id','specimen_code']].reset_index();ref_pc=pd.concat([ref_pc,pd.DataFrame(pc,columns=[f'PC{i+1}' for i in range(50)])],axis=1);ref_pc.to_csv(O/'reference_PCA.tsv.gz',sep='\t',index=False)
    neighbor_rows=[];space_metrics={};per_project=[];reference_agreements={}
    for name,arr,case in [('all_gene_ranks',x,px),('selected_gene_ranks',z,pz),('PCA50',pc,pp)]:
        idx,ds,agree=reference_neighbors(arr,labels)
        distance=cdist(case,arr)[0];order=np.argsort(distance)[:50]
        for i,j in enumerate(order):neighbor_rows.append(dict(space=name,neighbor_rank=i+1,sample=meta.index[j],project=labels[j],distance=float(distance[j])))
        case15=distance[order[14]]
        space_metrics[name]=dict(same_project_neighbor_agreement=float(agree.mean()),macro_same_project_agreement=float(pd.Series(agree).groupby(labels).mean().mean()),patient_15th_neighbor_distance=float(case15),patient_15th_distance_percentile=float(100*np.mean(ds[:,-1]<=case15)),patient_top15_counts=pd.Series(labels[order[:15]]).value_counts().to_dict())
        for c in projects:per_project.append(dict(space=name,project=c,n=int(sum(labels==c)),same_project_agreement=float(agree[labels==c].mean())))
        reference_agreements[name]=agree
    primary=None;sens=[];allcoords=[]
    for seed,n in [(41,30),(7,30),(123,30),(41,15),(41,60)]:
        mapper=umap.UMAP(n_components=2,n_neighbors=n,min_dist=.25,metric='euclidean',random_state=seed,transform_seed=seed,n_jobs=1,compatibility_layout=True)
        coords=mapper.fit_transform(pc);case_coords=mapper.transform(pp)
        idx,ds,agree=reference_neighbors(coords,labels)
        dist=cdist(case_coords,coords)[0];order=np.argsort(dist)[:15]
        overlap=len(set(order)&set(np.argsort(cdist(pp,pc)[0])[:15]))/15
        sens.append(dict(seed=seed,n_neighbors=n,patient_top15_counts=json.dumps(pd.Series(labels[order]).value_counts().to_dict(),sort_keys=True),neighbor_overlap_with_PCA=overlap,reference_neighbor_agreement=float(agree.mean()),patient_x=float(case_coords[0,0]),patient_y=float(case_coords[0,1])))
        frame=pd.DataFrame({'sample':meta.index,'project':labels,'umap1':coords[:,0],'umap2':coords[:,1],'seed':seed,'n_neighbors':n});allcoords.append(frame)
        print('UMAP',seed,n,'patient',sens[-1]['patient_top15_counts'],flush=True)
        if seed==41 and n==30:
            primary=(coords,case_coords)
            for i,j in enumerate(np.argsort(dist)[:50]):neighbor_rows.append(dict(space='UMAP2D',neighbor_rank=i+1,sample=meta.index[j],project=labels[j],distance=float(dist[j])))
            space_metrics['UMAP2D']=dict(same_project_neighbor_agreement=float(agree.mean()),macro_same_project_agreement=float(pd.Series(agree).groupby(labels).mean().mean()),patient_top15_counts=pd.Series(labels[order]).value_counts().to_dict(),neighbor_overlap_with_PCA=overlap)
            for c in projects:per_project.append(dict(space='UMAP2D',project=c,n=int(sum(labels==c)),same_project_agreement=float(agree[labels==c].mean())))
    coords,case_coords=primary
    pd.concat(allcoords).to_csv(O/'all_reference_embeddings.tsv.gz',sep='\t',index=False)
    pd.DataFrame(sens).to_csv(O/'projection_sensitivity.tsv',sep='\t',index=False)
    pd.DataFrame(neighbor_rows).to_csv(O/'patient_neighbors.tsv',sep='\t',index=False)
    pd.DataFrame(per_project).to_csv(O/'project_neighbor_agreement.tsv',sep='\t',index=False)
    clustmetrics={};clusterids={};compositions=[]
    for name,arr in [('PCA50',pc),('UMAP2D',coords)]:
        cl=HDBSCAN(min_cluster_size=30,min_samples=10,metric='euclidean').fit_predict(arr)
        clusterids[name]=cl;clustmetrics[name]=cluster_metrics(labels,cl)
        counts=pd.crosstab(pd.Series(cl,name='cluster'),pd.Series(labels,name='project'))
        for cluster,row in counts.iterrows():
            total=int(row.sum());order=row.sort_values(ascending=False)
            for project,count in row.items():
                if count:compositions.append(dict(space=name,cluster=cluster,project=project,n=int(count),cluster_total=total,proportion=float(count/total),top_project=order.index[0],top_project_fraction=float(order.iloc[0]/total)))
    pd.DataFrame(compositions).to_csv(O/'cluster_composition.tsv',sep='\t',index=False)
    out=meta.reset_index()[['th_dataset_id','study_donor_id','project','disease','specimen_code']].copy()
    out['umap1']=coords[:,0];out['umap2']=coords[:,1];out['PCA_cluster']=clusterids['PCA50'];out['UMAP_cluster']=clusterids['UMAP2D'];out['PCA_neighbor_agreement']=reference_agreements['PCA50'];out.to_csv(O/'reference_points.tsv',sep='\t',index=False)
    pd.DataFrame([dict(sample='PATIENT',umap1=case_coords[0,0],umap2=case_coords[0,1],**{f'PC{i+1}':float(pp[0,i]) for i in range(50)})]).to_csv(O/'patient_projection.tsv',sep='\t',index=False)
    sizes=pd.Series(labels).value_counts();baseline=float(sum(sizes*(sizes-1))/(len(labels)*(len(labels)-1)))
    residuals=np.linalg.norm(z-pca.inverse_transform(pc),axis=1);patient_residual=float(np.linalg.norm(pz-pca.inverse_transform(pp)))
    summary=dict(reference_samples=len(meta),projects=len(projects),project_names=NAMES,feature_universe=len(genes),missing_symbols_excluded=missing,selected_features=2000,PCA_components=50,PCA_variance_explained=float(pca.explained_variance_ratio_.sum()),UMAP=dict(n_neighbors=30,min_dist=.25,metric='euclidean',seed=41,compatibility_layout=True),patient_assay_gene_availability_defines_common_universe=True,labels_used_for_embedding=False,patient_used_for_fit=False,reference_label_agreement_is_descriptive_not_heldout=True,balanced_sampling_caveat='Neighborhood class counts are not prevalence estimates or diagnostic probabilities.',random_same_project_baseline=baseline,spaces=space_metrics,clusters=clustmetrics,trustworthiness_PCA_to_UMAP15=float(trustworthiness(pc,coords,n_neighbors=15)),patient_PCA_reconstruction_residual=patient_residual,patient_residual_percentile_against_fitted_references=float(100*np.mean(residuals<=patient_residual)),meningioma_present=False,diagnostic_status='Exploratory reference projection; no diagnosis or confidence calibration')
    (O/'summary.json').write_text(json.dumps(summary,indent=2))
    # Direct class labels are annotations placed after unsupervised fitting.
    palette=list(plt.get_cmap('tab20').colors)+list(plt.get_cmap('tab20b').colors)
    colors={c:palette[i] for i,c in enumerate(projects)}
    def colored_map(ax,label=True):
        texts=[]
        for c in projects:
            q=coords[labels==c];ax.scatter(q[:,0],q[:,1],s=13,color=colors[c],alpha=.68,linewidths=0)
            if label:
                center=np.median(q,axis=0);texts.append(ax.text(*center,c,fontsize=9,weight='bold',bbox=dict(facecolor='white',alpha=.8,pad=1,edgecolor='none')))
        ax.scatter(*case_coords[0],s=340,marker='*',color='#ec3648',edgecolor='black',linewidth=1.2,zorder=10)
        texts.append(ax.text(case_coords[0,0],case_coords[0,1],'PATIENT',color='#b51428',fontsize=12,weight='bold',bbox=dict(facecolor='white',alpha=.9,pad=2,edgecolor='none')))
        np.random.seed(41);adjust_text(texts,ax=ax,arrowprops=dict(arrowstyle='-',color='#666',lw=.6),iter_lim=180)
        ax.set(xlabel='UMAP 1 (arbitrary units)',ylabel='UMAP 2 (arbitrary units)');ax.spines[['top','right']].set_visible(False)
    fig,ax=plt.subplots(figsize=(15,11));colored_map(ax);ax.set_title(f'TCGA RNA reference map — one point per tumor; patient projected afterward\n{len(meta):,} unique donors · {len(projects)} projects · cancer labels annotate an unsupervised embedding',fontsize=14)
    fig.text(.5,.01,'Distances and islands in 2D are not diagnostic probabilities. No TCGA meningioma cohort. Patient assay mismatch remains.',ha='center',fontsize=10);fig.tight_layout(rect=(0,.03,1,1));fig.savefig(O/'tcga_umap_labeled.png',dpi=180);fig.savefig(O/'tcga_umap_labeled.svg');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(16,7))
    for ax,name in zip(axes,['PCA50','UMAP2D']):
        cl=clusterids[name];texts=[]
        cluster_palette=[c for c in palette if max(c)-min(c)>.12]
        for c in sorted(set(cl)):
            mask=cl==c;color='#cccccc' if c==-1 else cluster_palette[c%len(cluster_palette)]
            ax.scatter(coords[mask,0],coords[mask,1],s=8,color=color,alpha=.65,linewidths=0)
            if c>=0:
                counts=pd.Series(labels[mask]).value_counts();center=np.median(coords[mask],axis=0)
                texts.append(ax.text(*center,f'C{c}: {counts.index[0]} {counts.iloc[0]/mask.sum():.0%}',fontsize=7,bbox=dict(facecolor='white',alpha=.8,pad=1,edgecolor='none')))
        np.random.seed(41);adjust_text(texts,ax=ax,x=[case_coords[0,0]],y=[case_coords[0,1]],arrowprops=dict(arrowstyle='-',color='#666',lw=.5),iter_lim=160)
        ax.scatter(*case_coords[0],s=170,marker='*',color='#ec3648',edgecolor='black',zorder=10)
        m=clustmetrics[name];ax.set_title(f"Clustering in {name} (shown on same UMAP)\n{m['n_clusters']} clusters; {m['coverage']:.0%} assigned; ARI {m['with_noise']['ARI']:.3f}")
        ax.set_xlabel('UMAP 1');ax.set_ylabel('UMAP 2')
    fig.suptitle('Unsupervised HDBSCAN groups — labels show most frequent TCGA project and share; gray = noise');fig.tight_layout();fig.savefig(O/'cluster_label_agreement.png',dpi=180);plt.close(fig)
    # Patient neighborhood details: independent PCA-space evidence, not a 2D call.
    nb=pd.DataFrame(neighbor_rows);fig,axes=plt.subplots(1,3,figsize=(13,4.8))
    for ax,space in zip(axes,['all_gene_ranks','PCA50','UMAP2D']):
        q=nb[(nb.space==space)&(nb.neighbor_rank<=15)].project.value_counts().iloc[::-1]
        ax.barh(q.index,q.values,color=[colors[c] for c in q.index]);ax.set_xlim(0,15);ax.set_xlabel('Count among 15 nearest references');ax.set_title(space.replace('_',' '))
    fig.suptitle('Patient neighbors depend on representation — counts are not diagnosis probabilities');fig.tight_layout();fig.savefig(O/'patient_neighbors.png',dpi=180);plt.close(fig)
    inputs=[Path(__file__),D/'reference_log2tpm1.tsv.gz',D/'sample_selection.tsv',D/'fetch_manifest.json',ROOT/'results/hippo/provenance.json',ROOT/'inputs/RNA_CASE.geneTPM_nodup.csv']
    manifest=dict(python=sys.version,sklearn=sklearn.__version__,umap=umap.__version__,network_during_analysis=False,input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},output_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.name!='manifest.json'})
    (O/'manifest.json').write_text(json.dumps(manifest,indent=2));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
