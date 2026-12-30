"""Zoomed 2D views: where the patient sits among mesothelioma subtypes. Uses only data already on disk."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import rankdata
R='references/'
pts=pd.read_csv('results/tcga-umap/reference_points.tsv',sep='\t').set_index('th_dataset_id')
pat=pd.read_csv('results/tcga-umap/patient_projection.tsv',sep='\t').iloc[0]
tc=pd.read_csv(R+'TCGA_MESO_clinical.tsv',sep='\t').set_index('sampleID').histological_type
short=lambda s:{'Epithelioid mesothelioma':'Epithelioid','Biphasic mesothelioma':'Biphasic','Sarcomatoid mesothelioma':'Sarcomatoid'}.get(s,'Not specified')
col={'Epithelioid':'#2a78b5','Biphasic':'#e6a117','Sarcomatoid':'#c0392b','Not specified':'#8c8c8c'}
fig,ax=plt.subplots(1,3,figsize=(18,6))
# A: zoom of existing pan-cancer UMAP
a=ax[0]; win=pts[(pts.umap1.between(pat.umap1-3.2,pat.umap1+3.2))&(pts.umap2.between(pat.umap2-2.6,pat.umap2+2.6))]
oth=win[win.project!='TCGA-MESO']
for pr,gp in oth.groupby('project'):
    a.scatter(gp.umap1,gp.umap2,s=22,c='#cfcfcf',edgecolor='none'); a.annotate(pr.replace('TCGA-',''),(gp.umap1.median(),gp.umap2.median()),fontsize=9,color='#666')
me=win[win.project=='TCGA-MESO']; hh=tc.reindex(me.index).map(short)
for k in col: 
    s=me[hh==k]; a.scatter(s.umap1,s.umap2,s=42,c=col[k],edgecolor='white',linewidth=.5,label=f'{k} ({len(s)})')
a.scatter(pat.umap1,pat.umap2,marker='*',s=520,c='#111',edgecolor='white',linewidth=1.2,zorder=5); a.annotate('Patient',(pat.umap1,pat.umap2),xytext=(8,10),textcoords='offset points',fontweight='bold')
a.set_title('A. Zoom of the all-cancer map\n(grey = other cancer types)'); a.legend(fontsize=9,loc='best'); a.set_xlabel('UMAP 1'); a.set_ylabel('UMAP 2')
# B, C: PCA within each mesothelioma cohort, patient projected
raw=pd.read_csv('inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM.groupby(level=0).sum()
T=pd.read_csv(R+'tcga-umap/reference_log2tpm1.tsv.gz',sep='\t',index_col=0); T=T.loc[pts.index[pts.project=='TCGA-MESO']]
h=pd.read_csv(R+'hgnc_complete_set.txt',sep='\t',low_memory=False).dropna(subset=['ensembl_gene_id']); m=dict(zip(h.ensembl_gene_id,h.symbol))
mat=pd.concat([pd.read_csv(R+f'MESOMICS_gene_FPKM_matrix_{x}.csv',index_col=0) for x in ['1_50','51_100','101_129']],axis=1); mat.columns=mat.columns.str.replace('FPKM.','',regex=False)
clin=pd.read_excel(R+'MESOMICS_TableS2-3_SamplesOverview.xlsx',header=2).set_index('Sample'); ids=[v for v in clin.index if v in mat and v!='MESO_054_T']
tpm=(mat[ids].div(mat[ids].sum(0),axis=1)*1e6).copy(); tpm['s']=[m.get(g.split('.')[0]) for g in tpm.index]; M=np.log2(tpm.dropna(subset=['s']).groupby('s').sum().T+1)
g=sorted(set(M.columns)&set(T.columns)&set(raw.index))
def panel(a,X,types,title):
    Xr=rankdata(X[g].values,axis=1)/len(g); p=rankdata(np.log2(raw[g].values+1))/len(g)
    top=np.argsort(Xr.var(0))[-2000:]; mu=Xr[:,top].mean(0); U,S,Vt=np.linalg.svd(Xr[:,top]-mu,full_matrices=False)
    Z=(Xr[:,top]-mu)@Vt[:2].T; z=(p[top]-mu)@Vt[:2].T; ev=100*S[:2]**2/(S**2).sum()
    for k in col:
        i=(types.values==k)
        if i.any(): a.scatter(Z[i,0],Z[i,1],s=42,c=col[k],edgecolor='white',linewidth=.5,label=f'{k} ({i.sum()})')
    a.scatter(z[0],z[1],marker='*',s=520,c='#111',edgecolor='white',linewidth=1.2,zorder=5); a.annotate('Patient',z,xytext=(8,10),textcoords='offset points',fontweight='bold')
    a.set_title(title); a.set_xlabel(f'PC1 ({ev[0]:.0f}% of variation)'); a.set_ylabel(f'PC2 ({ev[1]:.0f}%)'); a.legend(fontsize=9)
    return Z,z
panel(ax[1],T,tc.reindex(T.index).map(short),'B. 87 TCGA mesotheliomas only')
panel(ax[2],M,clin.loc[ids,'Type'].map({'MME':'Epithelioid','MMB':'Biphasic','MMS':'Sarcomatoid'}),'C. 109 MESOMICS mesotheliomas only')
fig.suptitle('Where the patient sits among mesothelioma subtypes — maps fitted on reference tumors, patient placed afterward',fontsize=13)
fig.text(.5,.005,'Resemblance, not diagnosis. Patient RNA is from a different assay (capture, FFPE) and a brain metastasis; all reference tumors are pleural primaries.',ha='center',fontsize=9,color='#555')
fig.tight_layout(rect=(0,.03,1,.95)); fig.savefig('results/meso-subtype/meso_subtype_map.png',dpi=160)
