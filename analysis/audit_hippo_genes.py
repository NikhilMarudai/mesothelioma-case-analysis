"""Offline attribution of existing Hippo scores; no network or raw-read processing.

Run: .venv/bin/python analysis/audit_hippo_genes.py
Outputs are descriptive sensitivities, not cell fractions or causal effects.
"""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R, OLD, O = ROOT/'references', ROOT/'results/hippo', ROOT/'results/gene-audit'
O.mkdir(exist_ok=True)
aliases = json.loads((OLD/'provenance.json').read_text())['aliases']
original = json.loads((R/'signatures.json').read_text())
sigs = {k: [aliases.get(g,g) for g in v] for k,v in original.items()}
positive, negative, wang = [sigs[k] for k in ['Calvet_positive','Calvet_negative','Wang22']]
union = positive + negative
assert len(set(union)) == 482 and not set(positive)&set(negative)
raw = pd.read_csv(ROOT/'inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM
assert raw.index.is_unique and raw.notna().all() and (raw >= 0).all()
raw.index = [aliases.get(g,g) for g in raw.index]
raw = raw.groupby(level=0).sum()
patient = np.log2(raw+1)
old_tcga = pd.read_csv(OLD/'sample_scores.tsv',sep='\t',index_col=0)
ids = old_tcga.index[old_tcga.disease.fillna('').str.contains('mesothelioma',case=False)]
assert len(ids)==87 and old_tcga.loc[ids,'study_donor_id'].is_unique
old_meso = pd.read_csv(OLD/'mesomics_sample_scores.tsv',sep='\t',index_col=0)
mid = old_meso.index.drop('CASE')
assert len(mid)==109 and mid.is_unique
clinical = pd.read_excel(R/'MESOMICS_TableS2-3_SamplesOverview.xlsx',header=2).set_index('Sample')
assert clinical.loc[mid,'ID_MESOMICS'].is_unique
refs = {
 'TCGA': pd.read_csv(R/'treehouse_tcga_panel.tsv.gz',sep='\t',index_col=0).loc[ids],
 'MESOMICS': pd.read_csv(R/'mesomics_panel_log2tpm.tsv.gz',sep='\t',index_col=0).loc[mid],
}
def pct(values, value):
    a=np.asarray(values)
    return float(100*(np.sum(a<value)+0.5*np.sum(a==value))/len(a))
def tead(x,p=positive,n=negative):
    ranks=x[p+n].rank(axis=1,method='average',pct=True)
    return ranks[p].mean(axis=1)-ranks[n].mean(axis=1)
def pair_score(x):
    p,n=np.asarray(x[positive]),np.asarray(x[negative])
    return float(np.mean((p[:,None]>n[None,:])+0.5*(p[:,None]==n[None,:]))-0.5)

contributions=[]; genes=[]; perturbations=[]; components=[]; validations={}
weights=pd.Series({**{g:1/len(positive) for g in positive},**{g:-1/len(negative) for g in negative}})
for cohort,ref in refs.items():
    assert ref.index.is_unique and ref.columns.is_unique
    required=set(union+wang)
    assert required <= set(ref.columns) and required <= set(patient.index)
    assert ref[list(required)].notna().all().all()
    allx=pd.concat([ref,pd.DataFrame([patient.reindex(ref.columns)],index=['CASE'])])
    ranks=allx[union].rank(axis=1,method='average',pct=True)
    mu,sd=ref.mean(),ref.std(ddof=1)
    assert (sd[wang]>0).all()
    z=(allx-mu)/sd.replace(0,np.nan)
    ts=tead(allx); ws=z[wang].mean(axis=1)
    old=old_tcga if cohort=='TCGA' else old_meso
    assert np.allclose(ts,old.loc[allx.index,'TEAD482'],atol=1e-12,rtol=0)
    assert np.allclose(ws,old.loc[allx.index,'Wang22_z'],atol=1e-12,rtol=0)
    delta=(ranks.loc['CASE']-ranks.loc[ref.index].mean())*weights
    wc=z.loc['CASE',wang]/len(wang)
    assert np.isclose(delta.sum(),ts['CASE']-ts.loc[ref.index].mean(),atol=1e-12)
    assert np.isclose(wc.sum(),ws['CASE'],atol=1e-12)
    assert np.isclose(pair_score(patient),ts['CASE'],atol=1e-12)
    assert np.isclose(pair_score(raw),ts['CASE'],atol=1e-12)
    for g in union:
        contributions.append(dict(cohort=cohort,signature='TEAD482',gene=g,direction='positive' if g in positive else 'negative',case_rank=ranks.loc['CASE',g],reference_mean_rank=ranks.loc[ref.index,g].mean(),case_score_term=ranks.loc['CASE',g]*weights[g],contribution_vs_reference_mean=delta[g]))
    for g in wang:
        contributions.append(dict(cohort=cohort,signature='Wang22',gene=g,direction='positive',case_rank=np.nan,reference_mean_rank=np.nan,case_score_term=wc[g],contribution_vs_reference_mean=wc[g]))
    for label,gs,sign in [('positive_effectors',positive,1),('negative_effectors',negative,-1)]:
        v=ranks[gs].mean(axis=1)
        components.append(dict(cohort=cohort,component=label,case_mean_rank=v['CASE'],reference_mean_rank=v.loc[ref.index].mean(),signed_shift=sign*(v['CASE']-v.loc[ref.index].mean()),rank_percentile=pct(v.loc[ref.index],v['CASE'])))
    for g in ref.columns:
        if g not in patient: continue
        groups=[k for k,gs in sigs.items() if g in gs]
        genes.append(dict(cohort=cohort,gene=g,case_tpm=raw[g],reference_median_tpm=2**ref[g].median()-1,z=z.loc['CASE',g],percentile=pct(ref[g],patient[g]),sets=','.join(groups)))
    for signature,base in [('TEAD482',ts),('Wang22',ws)]:
        universe=union if signature=='TEAD482' else wang
        attribution=delta if signature=='TEAD482' else wc
        scenarios=[('none',[])] + [('leave_out_'+g,[g]) for g in universe]
        scenarios += [('remove_top_'+str(k),attribution.nlargest(k).index.tolist()) for k in [1,5,10]]
        for label,groups in [('remove_brain_proxy',['astroglial','neuronal']),('remove_fibro_proxy',['fibro_ECM']),('remove_immune_proxy',['immune'])]:
            scenarios.append((label,sorted(set(sum([sigs[k] for k in groups],[]))&set(universe))))
        for label,drop in scenarios:
            if signature=='TEAD482':
                p=[g for g in positive if g not in drop];n=[g for g in negative if g not in drop]
                v=tead(allx,p,n)
            else:
                keep=[g for g in wang if g not in drop];v=z[keep].mean(axis=1)
            perturbations.append(dict(cohort=cohort,signature=signature,scenario=label,dropped_genes=','.join(drop),case_score=v['CASE'],reference_mean=v.loc[ref.index].mean(),percentile=pct(v.loc[ref.index],v['CASE']),percentile_change=pct(v.loc[ref.index],v['CASE'])-pct(base.loc[ref.index],base['CASE'])))
    validations[cohort]={'reference_n':len(ref),'TEAD_case':ts['CASE'],'Wang22_case':ws['CASE'],'TEAD_delta_vs_mean':delta.sum(),'TEAD_reconstruction_error':float(abs(delta.sum()-(ts['CASE']-ts.loc[ref.index].mean()))),'Wang_reconstruction_error':float(abs(wc.sum()-ws['CASE'])),'all_reference_scores_match_previous':True,'donors_unique':True,'independent_pairwise_score':pair_score(patient)}

# Edge cases test the score definition rather than repeat its implementation.
equal=pd.Series(1.0,index=union)
high=equal.copy();high[positive]=2
low=equal.copy();low[negative]=2
for vector,expected in [(equal,0),(high,.5),(low,-.5)]:
    assert np.isclose(tead(pd.DataFrame([vector])).iloc[0],expected)
    assert np.isclose(pair_score(vector),expected)
validations['edge_cases']=['all ties = 0','all positive above negative = 0.5','reverse = -0.5','TPM/log rank invariance']
ct=pd.DataFrame(contributions); gt=pd.DataFrame(genes); pt=pd.DataFrame(perturbations)
for name,table in [('contributions',ct),('gene_evidence',gt),('sensitivity',pt),('signature_components',pd.DataFrame(components))]:
    table.to_csv(O/(name+'.tsv'),sep='\t',index=False)
(O/'validation.json').write_text(json.dumps(validations,indent=2))
fig,axs=plt.subplots(2,2,figsize=(14,11))
for col,cohort in enumerate(refs):
    for row,signature in enumerate(['TEAD482','Wang22']):
        d=ct[(ct.cohort==cohort)&(ct.signature==signature)].set_index('gene').contribution_vs_reference_mean
        shown=pd.concat([d.nlargest(8),d.nsmallest(5)]).sort_values()
        ax=axs[row,col];ax.barh(shown.index,shown,color=['#bb4e48' if v<0 else '#287a87' for v in shown]);ax.axvline(0,color='black',lw=.6)
        ax.set_title(f'{cohort}: {signature}');ax.set_xlabel('Contribution to case score minus reference mean')
fig.suptitle('Which genes raise or oppose the existing Hippo scores?\nPositive bars can reflect LOW negative effectors; not all are elevated genes\nAttribution of a bulk score; not causality or cell localization',fontsize=13)
fig.tight_layout(rect=[0,0,1,.94]);fig.savefig(O/'gene_contributions.png',dpi=180);plt.close(fig)
marker_groups=['astroglial','neuronal','immune','fibro_ECM','epithelial']
markers=list(dict.fromkeys(sum([sigs[k] for k in marker_groups],[])))
grid=gt[gt.gene.isin(markers)].pivot(index='gene',columns='cohort',values='percentile').reindex(markers)[list(refs)]
fig,ax=plt.subplots(figsize=(6,10));im=ax.imshow(grid,vmin=0,vmax=100,cmap='coolwarm',aspect='auto')
ax.set_yticks(range(len(grid)),grid.index);ax.set_xticks(range(2),grid.columns)
for i in range(len(grid)):
    for j in range(2):ax.text(j,i,f'{grid.iloc[i,j]:.0f}',ha='center',va='center',fontsize=8)
ax.set_title('Lineage-marker discordance\nPercentile versus mesothelioma cohorts\nNot normal-brain specificity or cell fractions')
fig.colorbar(im,ax=ax,label='Empirical percentile');fig.tight_layout();fig.savefig(O/'lineage_markers.png',dpi=160);plt.close(fig)
inputs=[ROOT/'inputs/RNA_CASE.geneTPM_nodup.csv',R/'signatures.json',R/'treehouse_tcga_panel.tsv.gz',R/'mesomics_panel_log2tpm.tsv.gz',R/'MESOMICS_TableS2-3_SamplesOverview.xlsx',OLD/'sample_scores.tsv',OLD/'mesomics_sample_scores.tsv',OLD/'provenance.json',Path(__file__)]
(O/'manifest.json').write_text(json.dumps({'date':'2026-12-06','python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'network_used':False,'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},'interpretation':'Patient-selected feature removals are descriptive stress tests, not prevalidated biomarkers; no deconvolution or fractions inferred.'},indent=2))
print(json.dumps(validations,indent=2))
print(pt[pt.scenario.isin(['none','remove_top_5','remove_top_10'])].to_string(index=False))
