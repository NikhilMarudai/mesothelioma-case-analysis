"""Offline reference-sensitivity audit. Does not change the original classifier outputs.

Ranks are calculated once over the original shared gene universe. All feature
selection and cohort-shift filters use references only. Patient-oriented model
comparisons are exploratory, not tuning or clinical calibration.
"""
from pathlib import Path
import gzip, hashlib, json, re, sys
import numpy as np
import pandas as pd
from sklearn.feature_selection import f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import balanced_accuracy_score
import sklearn
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
D = ROOT/'references/lineage'
OUT = ROOT/'results/lineage-sensitivity'
INPUTS = []
def tracked(path):
    path = ROOT/path if not Path(path).is_absolute() else Path(path)
    INPUTS.append(path)
    return path

def load_data():
    aliases = json.loads(tracked('results/hippo/provenance.json').read_text())['aliases']
    def canonical(frame, linear=True):
        frame.index = [aliases.get(g,g) for g in frame.index]
        return frame.groupby(level=0).sum() if linear else frame.groupby(level=0).mean()
    genes = pd.read_csv(tracked('results/lineage/feature_universe.tsv'),sep='\t').gene.to_numpy()
    tree = pd.read_csv(tracked(D/'treehouse_log2tpm1.tsv.gz'),sep='\t',index_col=0)
    meta = pd.read_csv(tracked(D/'treehouse_selection.tsv'),sep='\t').set_index('th_dataset_id')
    uc = canonical(pd.read_csv(tracked(D/'GSE183653_meningioma_tpm.csv.gz'),index_col=0)).T
    uw = canonical(pd.read_csv(tracked(D/'GSE252291_UWFHCC_log2tpm_122823.txt.gz'),sep='\t',index_col=0),False).T
    soft = gzip.decompress(tracked(D/'GSE183653_family.soft.gz').read_bytes()).decode()
    ages = {}
    for block in soft.split('^SAMPLE = ')[1:]:
        name = re.search(r'^!Sample_description = (M\d+)\s*$',block,re.M)
        age = re.search(r'^!Sample_characteristics_ch1 = age: ([\d.]+)',block,re.M)
        if name and age: ages[name.group(1)] = float(age.group(1))
    uc = uc.loc[[s for s in uc.index if ages[s]>=18]]
    raw = pd.read_csv(tracked('inputs/RNA_CASE.geneTPM_nodup.csv')).set_index('Gene').TPM
    raw.index = [aliases.get(g,g) for g in raw.index];raw = raw.groupby(level=0).sum()
    ids = meta.index[meta.role.eq('development')]
    def ranks(f):
        arr = f.loc[:,genes].rank(axis=1,method='average',pct=True).to_numpy()
        assert np.isfinite(arr).all()
        return arr
    tx, ux, wx = ranks(tree.loc[ids]), ranks(uc), ranks(uw)
    px = ranks(raw.to_frame('CASE').T)
    # Original external MESOMICS donor selection and full-matrix normalization.
    h = pd.read_csv(tracked('references/hgnc_complete_set.txt'),sep='\t',low_memory=False).dropna(subset=['ensembl_gene_id'])
    mapping = dict(zip(h.ensembl_gene_id,h.symbol))
    mat = pd.concat([pd.read_csv(tracked(f'references/MESOMICS_gene_FPKM_matrix_{p}.csv'),index_col=0) for p in ['1_50','51_100','101_129']],axis=1)
    mat.columns = mat.columns.str.replace('FPKM.','',regex=False)
    clin = pd.read_excel(tracked('references/MESOMICS_TableS2-3_SamplesOverview.xlsx'),header=2).set_index('Sample')
    mi = [i for i in clin.index if i in mat and i!='MESO_054_T'];assert clin.loc[mi,'ID_MESOMICS'].is_unique
    meso = mat[mi].div(mat[mi].sum(axis=0),axis=1)*1e6
    meso.index = [mapping.get(g.split('.')[0]) for g in meso.index]
    meso = canonical(meso[meso.index.notna()]).T
    extids = meta.index[meta.role.eq('external_treehouse')]
    return genes,tx,meta.loc[ids,'label'].to_numpy(),ux,wx,px,raw,ranks(meso),ranks(tree.loc[extids]),meta.loc[extids,'label'].to_numpy()

def fit(x,y,k=500,use=None,eligible=None):
    if use is None:
        f,_ = f_classif(x,y)
        pool = np.arange(x.shape[1]) if eligible is None else np.asarray(eligible)
        use = pool[np.argsort(np.nan_to_num(f[pool],nan=-1,posinf=1e10))[-min(k,len(pool)):]]
    use = np.asarray(use)
    scaler = StandardScaler().fit(x[:,use])
    lr = LogisticRegression(alpha=10,class_weight='balanced',max_iter=2000).fit(scaler.transform(x[:,use]),y)
    centers = np.stack([np.median(x[y==c][:,use],axis=0) for c in lr.classes_])
    return dict(use=use,scaler=scaler,lr=lr,centers=centers)

def scores(m,x):
    z = m['scaler'].transform(x[:,m['use']])
    decision = m['lr'].decision_function(z)
    if decision.ndim==1: decision=np.c_[-decision/2,decision/2]
    def norm(a):
        a=a-a.mean(axis=1,keepdims=True)
        return a/np.maximum(np.linalg.norm(a,axis=1,keepdims=True),1e-12)
    sim=norm(x[:,m['use']])@norm(m['centers']).T
    return decision,sim

def contrast_terms(m,px,anchor,n_genes):
    """Exact MESO-minus-LUSC decomposition around a common TCGA anchor."""
    lr=m['lr'];classes=lr.classes_.tolist()
    if len(classes)==2:
        beta=lr.coef_[0]/m['scaler'].scale_
        if classes[1]!='MESO': beta=-beta
    else: beta=(lr.coef_[classes.index('MESO')]-lr.coef_[classes.index('LUSC')])/m['scaler'].scale_
    terms=np.zeros(n_genes);terms[m['use']]=(px[0,m['use']]-anchor[0,m['use']])*beta
    d,_=scores(m,anchor);offset=d[0,classes.index('MESO')]-d[0,classes.index('LUSC')]
    d,_=scores(m,px);margin=d[0,classes.index('MESO')]-d[0,classes.index('LUSC')]
    assert np.isclose(terms.sum()+offset,margin)
    return terms,float(offset),float(margin)

def length_perturbation(genes,ux,wx):
    """Approximate exon-union reweighting of UW TPM; NOT clinical harmonization."""
    path=tracked(D/'gencode_v39_transcripts.tsv.gz')
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='222d37ae40cf13cb4db5c53fa6edc167975d96fe85ca49ecb16dd5602bae80c2'
    records={}
    with gzip.open(path,'rt') as f:
        for line in f:
            v=line.rstrip().split('\t')
            if not re.fullmatch(r'chr(?:[0-9]+|X|Y|M)',v[2]): continue
            key=(v[12],v[2]);r=records.setdefault(key,dict(start=int(v[4]),end=int(v[5]),exons=[]))
            r['start']=min(r['start'],int(v[4]));r['end']=max(r['end'],int(v[5]))
            r['exons'].extend(zip(map(int,v[9].rstrip(',').split(',')),map(int,v[10].rstrip(',').split(','))))
    lengths=[]
    counts=pd.Series([g for g,c in records]).value_counts()
    for (gene,chrom),r in records.items():
        if counts[gene]!=1: continue
        merged=[]
        for start,end in sorted(r['exons']):
            if merged and start<=merged[-1][1]: merged[-1][1]=max(end,merged[-1][1])
            else: merged.append([start,end])
        exon=sum(b-a for a,b in merged);span=r['end']-r['start']
        if exon>0 and span>=exon: lengths.append(dict(gene=gene,chrom=chrom,genomic_span=span,exon_union=exon,factor=span/exon))
    lens=pd.DataFrame(lengths).set_index('gene');lens.to_csv(OUT/'reference_gene_lengths.tsv',sep='\t')
    original=pd.read_csv(tracked(D/'GSE252291_UWFHCC_log2tpm_122823.txt.gz'),sep='\t',index_col=0)
    linear=np.expm1(np.log(2)*original)
    common=original.index.intersection(lens.index)
    grid=[]
    span_values=linear.loc[common].mul(lens.loc[common,'genomic_span'],axis=0)
    units={}
    for sample in span_values:
        v=span_values[sample].to_numpy();v=v[v>0]
        # A few annotation mismatches can precede the count-one spike. Infer
        # its repeated unit by the modal value, not an anomalous minimum.
        rounded=np.round(v,5);mode=pd.Series(rounded).value_counts().index[0]
        units[sample]=np.median(v[rounded==mode])
    for length in ['genomic_span','exon_union']:
        count_like=linear.loc[common].mul(lens.loc[common,length],axis=0)
        for sample in count_like:
            v=count_like[sample].to_numpy();v=v[v>0];unit=units[sample];scaled=v/unit
            grid.append(dict(length_rule=length,sample=sample,inferred_span_count_unit=unit,nonzero_genes=len(v),near_integer_fraction=np.mean(np.abs(scaled-np.rint(scaled))<1e-4)))
    grid=pd.DataFrame(grid);grid.to_csv(OUT/'length_fingerprint.tsv',sep='\t',index=False)
    aliases=json.loads(tracked('results/hippo/provenance.json').read_text())['aliases']
    adjusted=np.log2(linear.mul(lens.factor.reindex(original.index).fillna(1),axis=0)+1)
    adjusted.index=[aliases.get(g,g) for g in adjusted.index]
    adjusted=adjusted.groupby(level=0).mean().T
    ax=adjusted.loc[:,genes].rank(axis=1,method='average',pct=True).to_numpy()
    supported={aliases.get(g,g) for g in original.index if g in lens.index}
    stats=dict(annotation_url='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV39.txt.gz',shared_genes_with_factor=sum(g in supported for g in genes),unresolved_factor=1,median_MEN_rank_gap_before=float(np.median(np.abs(np.median(wx,axis=0)-np.median(ux,axis=0)))),median_MEN_rank_gap_after=float(np.median(np.abs(np.median(ax,axis=0)-np.median(ux,axis=0)))),fingerprint_tolerance=1e-4,fingerprint_median=grid.groupby('length_rule').near_integer_fraction.median().to_dict(),caution='Approximate exon unions, not transcript effective lengths; correction status unverified; diagnostic perturbation only')
    return ax,stats

def main():
    OUT.mkdir(exist_ok=True)
    genes,tx,ty,ux,wx,px,raw,mx,ex,ey=load_data()
    def dataset(men): return np.r_[tx,men],np.r_[ty,np.repeat('MEN',len(men))]
    x,y=dataset(ux);w,wy=dataset(wx)
    primary,swapped=fit(x,y),fit(w,wy)
    anchor=np.median(tx,axis=0,keepdims=True)
    t0,b0,d0=contrast_terms(primary,px,anchor,len(genes));t1,b1,d1=contrast_terms(swapped,px,anchor,len(genes))
    shift=np.median(wx,axis=0)-np.median(ux,axis=0)
    lineage=np.median(tx[ty=='MESO'],axis=0)-np.median(tx[ty=='LUSC'],axis=0)
    selected0=np.isin(np.arange(len(genes)),primary['use']);selected1=np.isin(np.arange(len(genes)),swapped['use'])
    evidence=pd.DataFrame(dict(gene=genes,case_tpm=raw.reindex(genes).values,case_rank=px[0],primary_selected=selected0,swapped_selected=selected1,primary_contribution=t0,swapped_contribution=t1,contribution_change=t1-t0,MEN_UW_minus_UCSF_rank=shift,MESO_minus_LUSC_rank=lineage))
    for name,arr in [('MEN_UCSF',ux),('MEN_UW',wx),('MESO',tx[ty=='MESO']),('LUSC',tx[ty=='LUSC']),('LUAD',tx[ty=='LUAD'])]:
        evidence[name+'_median_rank']=np.median(arr,axis=0)
        evidence[name+'_case_percentile']=100*(np.mean(arr<px,axis=0)+.5*np.mean(arr==px,axis=0))
    evidence.sort_values('contribution_change').to_csv(OUT/'gene_switch_evidence.tsv',sep='\t',index=False)
    rows=[];external=[];model_store={}
    def record(name,model):
        model_store[name]=model
        d,s=scores(model,px);classes=model['lr'].classes_.tolist()
        terms,offset,margin=contrast_terms(model,px,anchor,len(genes))
        rows.append(dict(scenario=name,n_features=len(model['use']),logistic=classes[d[0].argmax()],centroid=classes[s[0].argmax()],MESO_minus_LUSC_margin=margin,anchor_offset=offset,contribution_sum=terms.sum()))
        for source,arr,truth in [('MESOMICS',mx,np.repeat('MESO',len(mx))),('external_Treehouse',ex,ey)]:
            dd,ss=scores(model,arr)
            for i in range(len(arr)):
                external.append(dict(scenario=name,cohort=source,row=i,true=truth[i],label_represented=truth[i] in classes,logistic=classes[dd[i].argmax()],centroid=classes[ss[i].argmax()]))
    record('UCSF_primary',primary);record('UW_replacement',swapped)
    record('UW_fixed_UCSF_features',fit(w,wy,use=primary['use']))
    record('UCSF_fixed_UW_features',fit(x,y,use=swapped['use']))
    shared=np.intersect1d(primary['use'],swapped['use'])
    record('UCSF_shared_features',fit(x,y,use=shared));record('UW_shared_features',fit(w,wy,use=shared))
    record('TCGA_three_classes_no_MEN',fit(tx,ty))
    mask=np.isin(ty,['MESO','LUSC'])
    record('TCGA_MESO_vs_LUSC',fit(tx[mask],ty[mask]))
    pooled,py=dataset(np.r_[ux,wx]);record('pooled_MEN_sources',fit(pooled,py))
    length_wx,length_stats=length_perturbation(genes,ux,wx)
    lx,ly=dataset(length_wx)
    record('UW_exon_union_approx_reselect',fit(lx,ly))
    record('UW_exon_union_approx_fixed_UW_genes',fit(lx,ly,use=swapped['use']))
    for fraction in [.2,.5]:
        eligible=np.flatnonzero(np.abs(shift)<=np.quantile(np.abs(shift),1-fraction))
        for name,arr,truth in [('UCSF',x,y),('UW',w,wy)]:
            record(f'{name}_exclude_top_{int(100*fraction)}pct_MEN_source_shift',fit(arr,truth,eligible=eligible))
    pd.DataFrame(rows).to_csv(OUT/'controlled_comparisons.tsv',sep='\t',index=False)
    pd.DataFrame(external).to_csv(OUT/'external_predictions.tsv',sep='\t',index=False)
    # Equal MEN sample count: separates cohort size from cohort content.
    reps=[]
    for seed in range(20):
        idx=np.random.default_rng(seed).choice(len(wx),size=len(ux),replace=False)
        bx,by=dataset(wx[idx]);mm=fit(bx,by);dd,ss=scores(mm,px);classes=mm['lr'].classes_.tolist()
        reps.append(dict(seed=seed,MEN_n=len(ux),logistic=classes[dd[0].argmax()],centroid=classes[ss[0].argmax()],MESO_minus_LUSC_margin=dd[0,classes.index('MESO')]-dd[0,classes.index('LUSC')]))
    pd.DataFrame(reps).to_csv(OUT/'equal_size_repeats.tsv',sep='\t',index=False)
    # Reference-only study identifiability. This cannot partition biology vs batch.
    source_x=np.r_[ux,wx];source_y=np.r_[np.repeat('UCSF',len(ux)),np.repeat('UW',len(wx))]
    cvrows=[]
    for experiment,arr,truth in [('MEN_source',source_x,source_y),('TCGA_MESO_vs_LUSC',tx[mask],ty[mask])]:
        for fold,(tr,te) in enumerate(StratifiedKFold(5,shuffle=True,random_state=41).split(arr,truth)):
            mm=fit(arr[tr],truth[tr]);pred=mm['lr'].predict(mm['scaler'].transform(arr[te][:,mm['use']]))
            for i,j in enumerate(te):cvrows.append(dict(experiment=experiment,row=j,fold=fold,true=truth[j],predicted=pred[i]))
    cv=pd.DataFrame(cvrows);cv.to_csv(OUT/'reference_cv.tsv',sep='\t',index=False)
    # Marker panel chosen for lineage interpretation, not fitted or optimized.
    markers=['KRT5','KRT14','KRT6A','KRT6B','KRT17','TP63','SOX2','DSG3','DSC3','SFN','IVL','CLDN4','CLDN3','TACSTD2','CEACAM6','MSLN','CALB2','WT1','PDPN','GATA3','NKX2-1','NAPSA','SFTPA1','SFTPB','SSTR2','PGR','MUC1','NF2','YAP1','WWTR1','GFAP','AQP4','MBP','OLIG2','RBFOX3','PTPRC','COL1A1','PECAM1']
    evidence[evidence.gene.isin(markers)].to_csv(OUT/'lineage_marker_context.tsv',sep='\t',index=False)
    old=pd.read_csv(tracked('results/lineage/case_scores.tsv'),sep='\t').query("model=='rank_logistic'").set_index('label').score
    dd,_=scores(primary,px);assert np.allclose(dd[0],old.loc[primary['lr'].classes_])
    oldswap=pd.read_csv(tracked('results/lineage/case_sensitivity.tsv'),sep='\t').set_index('scenario').loc['UW_meningioma_training_stress']
    assert rows[1]['logistic']==oldswap.logistic and rows[1]['centroid']==oldswap.centroid
    summary=dict(status='Exploratory diagnostic audit; no diagnosis or calibrated probability',feature_universe=len(genes),primary_selected=500,swapped_selected=500,shared_selected=len(shared),jaccard=len(shared)/len(np.union1d(primary['use'],swapped['use'])),primary_margin=d0,swapped_margin=d1,margin_change=d1-d0,anchor_change=b1-b0,gene_contribution_change=float((t1-t0).sum()),source_shift_median_all=float(np.median(np.abs(shift))),source_shift_median_primary_features=float(np.median(np.abs(shift[primary['use']]))),source_shift_median_swapped_features=float(np.median(np.abs(shift[swapped['use']]))),reference_cv={name:float(balanced_accuracy_score(q.true,q.predicted)) for name,q in cv.groupby('experiment')},equal_size_logistic_counts=pd.Series([r['logistic'] for r in reps]).value_counts().to_dict(),equal_size_centroid_counts=pd.Series([r['centroid'] for r in reps]).value_counts().to_dict(),cohort_shift_warning='Study is confounded with processing and biological composition. Source predictability cannot identify technical batch alone.',patient_used_for_fitting=False,analysis_design='Post-hoc diagnostic sensitivity analysis; scenarios are not independently validated candidate replacements',contribution_change_by_membership={'dropped':float((t1-t0)[selected0 & ~selected1].sum()),'added':float((t1-t0)[selected1 & ~selected0].sum()),'shared':float((t1-t0)[selected0 & selected1].sum())})
    summary['length_perturbation']=length_stats
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2))
    fig,axes=plt.subplots(1,2,figsize=(13,6),gridspec_kw={'width_ratios':[1.2,1]})
    chosen=pd.DataFrame(rows).set_index('scenario').loc[['UCSF_primary','UW_replacement','UW_fixed_UCSF_features','UCSF_fixed_UW_features','UW_exon_union_approx_reselect','UW_exon_union_approx_fixed_UW_genes','TCGA_MESO_vs_LUSC','pooled_MEN_sources']].reset_index().iloc[::-1]
    display={'UCSF_primary':'Original UCSF','UW_replacement':'UW replacement','UW_fixed_UCSF_features':'UW, original genes','UCSF_fixed_UW_features':'UCSF, replacement genes','UW_exon_union_approx_reselect':'UW, length adjustment + reselection','UW_exon_union_approx_fixed_UW_genes':'UW, length adjustment, fixed genes','TCGA_MESO_vs_LUSC':'TCGA MESO versus LUSC','pooled_MEN_sources':'Pool MEN sources'}
    axes[0].barh(chosen.scenario.map(display),chosen.MESO_minus_LUSC_margin,color=np.where(chosen.MESO_minus_LUSC_margin>0,'#247a73','#b37842'))
    axes[0].axvline(0,color='#333',lw=1);axes[0].set_xlabel('MESO − LUSC logistic decision margin\nPositive favors MESO; not a probability');axes[0].set_title('Controlled reference comparisons')
    top=evidence.nsmallest(12,'contribution_change').iloc[::-1]
    axes[1].barh(top.gene,top.contribution_change,color='#b37842');axes[1].set_xlabel('Change in gene contribution\nNegative shifts toward LUSC');axes[1].set_title('Largest gene-level shifts toward LUSC')
    fig.suptitle('Reference sensitivity: source effects and biology remain confounded');fig.tight_layout();fig.savefig(OUT/'reference_switch.png',dpi=170);plt.close(fig)
    panel=['KRT5','KRT14','KRT17','TP63','SOX2','DSG3','CLDN4','TACSTD2','MSLN','CALB2','WT1','SSTR2','GFAP','PTPRC']
    e=evidence.set_index('gene').loc[panel]
    heat=e[['case_rank','MESO_median_rank','LUSC_median_rank','MEN_UCSF_median_rank','MEN_UW_median_rank']].to_numpy()
    fig,ax=plt.subplots(figsize=(8,6));im=ax.imshow(heat,vmin=0,vmax=1,cmap='YlGnBu',aspect='auto')
    ax.set_yticks(range(len(panel)),panel);ax.set_xticks(range(5),['Patient','MESO','LUSC','MEN UCSF','MEN UW'])
    ax.set_title('Lineage-marker context: within-sample expression ranks\nReference columns are cohort medians; not cell fractions')
    fig.colorbar(im,ax=ax,label='Fractional expression rank');fig.tight_layout();fig.savefig(OUT/'marker_context.png',dpi=170);plt.close(fig)
    tracked(Path(__file__));tracked('analysis/classify_lineage.py')
    manifest=dict(python=sys.version,sklearn=sklearn.__version__,network=False,input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in set(INPUTS)},output_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.iterdir() if p.name!='manifest.json'})
    (OUT/'manifest.json').write_text(json.dumps(manifest,indent=2))
    print(json.dumps(summary,indent=2));print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__':main()
