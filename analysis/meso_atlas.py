"""Mesothelioma-only atlas: 3 public bulk cohorts, subtype score, UMAP, marker heatmap; patient placed afterward.
Cohorts: TCGA (Treehouse), MESOMICS, GSE327166 (independent test: per-specimen slide histology)."""
import numpy as np, pandas as pd, matplotlib, warnings; warnings.filterwarnings('ignore')
matplotlib.use('Agg'); import matplotlib.pyplot as plt, umap
from scipy.stats import rankdata, ttest_ind, mannwhitneyu, spearmanr
R='references/'; OUT='results/meso-subtype/'
h=pd.read_csv(R+'hgnc_complete_set.txt',sep='\t',low_memory=False).dropna(subset=['ensembl_gene_id']); e2s=dict(zip(h.ensembl_gene_id,h.symbol))
# --- cohorts
T=pd.read_csv(R+'tcga-umap/reference_log2tpm1.tsv.gz',sep='\t',index_col=0)
sel=pd.read_csv(R+'tcga-umap/sample_selection.tsv',sep='\t').set_index('th_dataset_id'); T=T.loc[sel.index[sel.project.eq('TCGA-MESO')]]
tc=pd.read_csv(R+'TCGA_MESO_clinical.tsv',sep='\t').set_index('sampleID').histological_type.reindex(T.index)
tlab=tc.map({'Epithelioid mesothelioma':'Epithelioid','Biphasic mesothelioma':'Biphasic','Sarcomatoid mesothelioma':'Sarcomatoid'}).fillna('Not specified')
mat=pd.concat([pd.read_csv(R+f'MESOMICS_gene_FPKM_matrix_{x}.csv',index_col=0) for x in ['1_50','51_100','101_129']],axis=1); mat.columns=mat.columns.str.replace('FPKM.','',regex=False)
clin=pd.read_excel(R+'MESOMICS_TableS2-3_SamplesOverview.xlsx',header=2).set_index('Sample'); ids=[v for v in clin.index if v in mat and v!='MESO_054_T']
def tosym(df):
    df=df.copy(); df['s']=[e2s.get(g.split('.')[0]) for g in df.index]; return df.dropna(subset=['s']).groupby('s').sum()
M=np.log2(tosym(mat[ids].div(mat[ids].sum(0),axis=1)*1e6).T+1); mlab=clin.loc[ids,'Type'].map({'MME':'Epithelioid','MMB':'Biphasic','MMS':'Sarcomatoid'})
G=np.log2(tosym(pd.read_csv(R+'meso-extra/GSE327166_bulkRNA_TPM_matrix.tsv.gz',sep='\t',index_col=0)).T+1)
gm=pd.read_csv(R+'meso-extra/GSE327166_bulkRNA_sample_metadata.tsv.gz',sep='\t').set_index('dbgap_id').reindex(G.index)
keep=gm.index[gm.case_diagnosis.str.startswith('Mesothelioma',na=False)&gm.prox_slide_histology.isin(['Epithelioid','Biphasic','Sarcomatoid'])]
G=G.loc[keep]; gm=gm.loc[keep]; glab=gm.prox_slide_histology
raw=pd.read_csv('inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM.groupby(level=0).sum()
g=sorted(set(M.columns)&set(T.columns)&set(G.columns)&set(raw.index))
rk=lambda A:rankdata(A,axis=1)/A.shape[1]
C={'TCGA':(pd.DataFrame(rk(T[g].values),T.index,g),tlab),'MESOMICS':(pd.DataFrame(rk(M[g].values),M.index,g),mlab),'GSE327166':(pd.DataFrame(rk(G[g].values),G.index,g),glab)}
P=pd.Series(rk(np.log2(raw[g].values+1)[None])[0],g)
print('genes',len(g),{k:(len(v[0]),v[1].value_counts().to_dict()) for k,v in C.items()})
# --- subtype score: genes chosen in TCGA+MESOMICS (must agree in both), tested untouched in GSE327166
def tstat(Xr,lab): return ttest_ind(Xr[lab=='Epithelioid'],Xr[lab.isin(['Biphasic','Sarcomatoid'])]).statistic
t1,t2=tstat(*C['TCGA']),tstat(*C['MESOMICS']); comb=np.where(np.sign(t1)==np.sign(t2),np.sign(t1)*np.minimum(abs(t1),abs(t2)),0); o=np.argsort(comb)
up=[g[i] for i in o[-100:]][::-1]; dn=[g[i] for i in o[:100]]
score=lambda Xr:Xr[up].mean(axis=1)-Xr[dn].mean(axis=1); ps=P[up].mean()-P[dn].mean()
S={k:score(v[0]) for k,v in C.items()}
auc=lambda a,b:mannwhitneyu(a,b).statistic/(len(a)*len(b)); pct=lambda v:100*((v<ps).mean())
sg,lg=S['GSE327166'],glab
print('INDEPENDENT TEST GSE327166: AUC E vs S %.2f | E vs B+S %.2f | Spearman score vs slide sarcomatoid%% %.2f (n=%d)'%(auc(sg[lg=='Epithelioid'],sg[lg=='Sarcomatoid']),auc(sg[lg=='Epithelioid'],sg[lg!='Epithelioid']),spearmanr(sg,gm.prox_slide_sarcomatoid_pct,nan_policy='omit')[0],len(sg)))
print('patient score %.3f'%ps); rows=[]
for k,(Xr,lab) in C.items():
    for s in ['Epithelioid','Biphasic','Sarcomatoid']:
        v=S[k][lab==s]; rows.append((k,s,len(v),v.median(),pct(v))); print('  %-10s %-12s n=%3d median %.3f patient percentile %5.1f'%rows[-1])
pd.DataFrame(rows,columns=['cohort','subtype','n','median_score','patient_percentile']).to_csv(OUT+'subtype_score_by_cohort.tsv',sep='\t',index=False)
pd.DataFrame({'gene':up+dn,'direction':['epithelioid']*100+['sarcomatoid']*100,'patient_rank':P[up+dn].values,'patient_TPM':raw[up+dn].values}).to_csv(OUT+'subtype_genes.tsv',sep='\t',index=False)
print('top epithelioid genes',up[:20]); print('top sarcomatoid genes',dn[:20])
# --- UMAP: per-cohort centred ranks, genes variable within cohorts; patient centred on the mean of cohort centres
cen={k:v[0].mean(0) for k,v in C.items()}; wv=sum(v[0].var(0) for v in C.values()); top=wv.sort_values().index[-2000:]
X=np.vstack([(C[k][0][top]-cen[k][top]).values for k in C]); p=(P[top]-sum(cen[k][top] for k in C)/3).values
U,Sv,Vt=np.linalg.svd(X-X.mean(0),full_matrices=False); pcs=30; Z=(X-X.mean(0))@Vt[:pcs].T; z=((p-X.mean(0))@Vt[:pcs].T)[None]
coh=np.concatenate([[k]*len(C[k][0]) for k in C]); lab=np.concatenate([C[k][1].values for k in C]); sc=np.concatenate([S[k].values for k in C])
nn=[]; 
for seed in [41,7,123]:
    um=umap.UMAP(n_neighbors=20,min_dist=0.3,random_state=seed).fit(Z); E=um.embedding_; e=um.transform(z)[0]
    d=np.linalg.norm(E-e,axis=1); nn.append(pd.Series(lab[np.argsort(d)[:15]]).value_counts().to_dict())
    if seed==41: E0,e0=E,e
dz=np.linalg.norm(Z-z,axis=1); o15=np.argsort(dz)[:15]
print('UMAP 15 nearest by seed',nn); print('PCA-space 15 nearest:',pd.Series(lab[o15]).value_counts().to_dict(),'| cohorts',pd.Series(coh[o15]).value_counts().to_dict())
base=pd.Series(lab).value_counts(normalize=True).round(2).to_dict(); print('base rates',base)
col={'Epithelioid':'#2a78b5','Biphasic':'#e6a117','Sarcomatoid':'#c0392b','Not specified':'#9a9a9a'}; mk={'TCGA':'o','MESOMICS':'s','GSE327166':'^'}
fig,ax=plt.subplots(1,3,figsize=(19,6.2))
for k in mk:
    for s in col:
        i=(coh==k)&(lab==s)
        if i.any(): ax[0].scatter(E0[i,0],E0[i,1],s=38,c=col[s],marker=mk[k],edgecolor='white',linewidth=.4)
for s in col: ax[0].scatter([],[],c=col[s],s=40,label=f'{s} ({(lab==s).sum()})')
for k in mk: ax[0].scatter([],[],c='#444',marker=mk[k],s=40,label=f'{k} ({(coh==k).sum()})')
im=ax[1].scatter(E0[:,0],E0[:,1],s=34,c=sc,cmap='RdYlBu',edgecolor='white',linewidth=.3); plt.colorbar(im,ax=ax[1],label='sarcomatoid  ←  subtype score  →  epithelioid')
for a,t in zip(ax[:2],['A. Mesothelioma-only map: pathology subtype','B. Same map: gene-expression subtype score']):
    a.scatter(*e0,marker='*',s=560,c='#111',edgecolor='white',linewidth=1.3,zorder=6); a.annotate('Patient',e0,xytext=(9,9),textcoords='offset points',fontweight='bold'); a.set_title(t); a.set_xlabel('UMAP 1'); a.set_ylabel('UMAP 2')
ax[0].legend(fontsize=8,ncol=2,loc='best')
a=ax[2]; x=0; ticks=[]
for k in C:
    for s in ['Epithelioid','Biphasic','Sarcomatoid']:
        v=S[k][C[k][1]==s].values; a.scatter(x+np.random.RandomState(1).uniform(-.25,.25,len(v)),v,s=16,c=col[s],alpha=.8,edgecolor='none'); a.hlines(np.median(v),x-.32,x+.32,color='k',lw=1.6); ticks.append(f'{s[:4]}.\n{len(v)}'); x+=1
    a.text(x-2,a.get_ylim()[1],k,ha='center',va='bottom',fontsize=9); x+=.5
a.axhline(ps,color='#111',ls='--',lw=1.4); a.text(a.get_xlim()[1],ps,' Patient',va='center',fontweight='bold')
a.set_xticks([0,1,2,3.5,4.5,5.5,7,8,9]); a.set_xticklabels(ticks,fontsize=8); a.set_ylabel('subtype score (high = epithelioid)'); a.set_title('C. Subtype score by cohort\n(GSE327166 not used to choose genes)',pad=18)
fig.text(.5,.005,'Maps fitted on 271 public pleural mesotheliomas after removing each cohort\'s average; patient placed afterward. Resemblance, not diagnosis. Patient assay differs from all references.',ha='center',fontsize=9,color='#555')
fig.tight_layout(rect=(0,.03,1,1)); fig.savefig(OUT+'meso_atlas.png',dpi=160)
# --- heatmap: curated markers + top data-driven genes, samples ordered by score
cur_e=['CLDN15','MSLN','UPK3B','CALB2','WT1','PDPN','KRT5','KRT19','CDH1','EPCAM','ITLN1','UPK1B','PKHD1L1','ELMO3']; cur_s=['VIM','LOXL2','COL5A1','COL5A2','FN1','SPARC','TWIST1','ZEB1','SNAI2','PRRX1','POSTN','COL1A1','ACTA2','TGFBI']
genes=[x for x in cur_e+up[:12]+cur_s+dn[:12] if x in g]; genes=list(dict.fromkeys(genes))
blocks=[]; 
for k in C:
    Xr=C[k][0][genes]; zc=(Xr-Xr.mean(0))/Xr.std(0); blocks.append(zc.loc[S[k].sort_values(ascending=False).index])
allr=pd.concat([C[k][0][genes] for k in C]); pz=(P[genes]-allr.mean(0))/allr.std(0)
fig,axs=plt.subplots(1,4,figsize=(17,11),gridspec_kw={'width_ratios':[87,109,len(G),7],'wspace':.04})
for a,k,b in zip(axs,C,blocks):
    a.imshow(b.T.values,aspect='auto',cmap='RdBu_r',vmin=-2.5,vmax=2.5,interpolation='nearest'); a.set_xticks([]); a.set_title(f'{k}\nepithelioid-like → sarcomatoid-like',fontsize=10)
    l=C[k][1][b.index]; a.scatter(range(len(l)),[-1.2]*len(l),c=[col[v] for v in l],s=14,marker='s',clip_on=False); a.set_yticks([])
axs[0].set_yticks(range(len(genes))); axs[0].set_yticklabels(genes,fontsize=7)
axs[3].imshow(pz.values[:,None],aspect='auto',cmap='RdBu_r',vmin=-2.5,vmax=2.5); axs[3].set_xticks([]); axs[3].set_yticks([]); axs[3].set_title('Patient',fontsize=10,fontweight='bold')
ne=len(dict.fromkeys(x for x in cur_e+up[:12] if x in genes))
for a in axs: a.axhline(ne-.5,color='k',lw=1.2)
fig.text(.5,.02,'Rows above the line: epithelioid genes; below: sarcomatoid genes. Red = higher than cohort average. Squares on top: pathology subtype (blue epithelioid, yellow biphasic, red sarcomatoid, grey unspecified).',ha='center',fontsize=9)
fig.savefig(OUT+'subtype_gene_heatmap.png',dpi=150,bbox_inches='tight')
pz.round(2).to_csv(OUT+'patient_marker_z.tsv',sep='\t',header=['z_vs_pooled_reference'])
print(pd.DataFrame({'TPM':raw[cur_e+cur_s].round(1),'z':pz[cur_e+cur_s].round(2)}).T.to_string())
