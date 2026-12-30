"""Offline normal-cerebellum comparison of the existing vendor expression matrix.

No read reprocessing, batch correction, deconvolution or network activity.
"""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / 'references/normal-cerebellum'
OUT = ROOT / 'results/normal-cerebellum'
LABELS = ['Brain - Cerebellum', 'Brain - Cerebellar Hemisphere', 'Mesothelioma']


def percentile(values, value):
    a = np.asarray(values, dtype=float)
    assert len(a) and np.isfinite(a).all() and np.isfinite(value)
    return float(100 * (np.sum(a < value) + 0.5 * np.sum(a == value)) / len(a))


def tead(frame, positive, negative):
    assert positive and negative and not set(positive) & set(negative)
    columns = positive + negative
    assert len(set(columns)) == len(columns)
    assert np.isfinite(frame[columns].to_numpy()).all()
    ranks = frame[columns].rank(axis=1, method='average', pct=True)
    return ranks[positive].mean(axis=1) - ranks[negative].mean(axis=1)


def pairwise(frame, positive, negative):
    return np.array([
        np.mean((p[:, None] > n[None, :]) + 0.5 * (p[:, None] == n[None, :])) - 0.5
        for p, n in zip(frame[positive].to_numpy(), frame[negative].to_numpy())
    ])


def linear_tpm(frame):
    result = np.exp2(frame) - 0.001
    assert np.isfinite(result.to_numpy()).all()
    zero = (frame - np.log2(0.001)).abs() <= 0.0005
    assert (result.mask(zero, 0) >= 0).all().all(), 'Wrong reference unit or corrupt expression'
    # The source stores the zero floor as -9.966 (three decimal places).
    # Invert this known encoding only; never silently clip other invalid values.
    return result.mask(zero, 0.0)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    OUT.mkdir(exist_ok=True)
    aliases = json.loads((ROOT / 'results/hippo/provenance.json').read_text())['aliases']
    sigs = {k: [aliases.get(g, g) for g in gs] for k, gs in
            json.loads((ROOT / 'references/signatures.json').read_text()).items()}
    positive, negative, wang = [sigs[k] for k in ['Calvet_positive', 'Calvet_negative', 'Wang22']]
    union = positive + negative
    assert (len(positive), len(negative), len(set(union)), len(wang)) == (249, 233, 482, 22)
    metadata = pd.read_csv(REF / 'sample_selection.tsv', sep='\t')
    selected = metadata[metadata.selected].set_index('sample')
    assert not selected.reset_index().duplicated(['detailed_category', 'donor']).any()
    mapping = pd.read_csv(REF / 'gene_mapping.tsv', sep='\t').set_index('id')
    stored = pd.read_csv(REF / 'public_panel_log2tpm001.tsv.gz', sep='\t', index_col=0)
    assert stored.index.tolist() == selected.index.tolist()
    assert stored.columns.tolist() == mapping.index.tolist()
    features = linear_tpm(stored)
    # Symbols with multiple Ensembl features: sum on linear TPM, never average logs.
    ref = features.T.groupby(mapping.canonical, sort=True).sum().T
    raw = pd.read_csv(ROOT / 'inputs/RNA_CASE.geneTPM_nodup.csv').set_index('Gene').TPM
    assert raw.index.is_unique and raw.notna().all() and (raw >= 0).all()
    raw.index = raw.index.map(lambda g: aliases.get(g, g))
    raw = raw.groupby(level=0).sum()
    assert set(ref.columns) <= set(raw.index)
    case = raw.reindex(ref.columns)
    allx = pd.concat([ref, case.to_frame('CASE').T])
    logs = np.log2(allx + 1)
    ts = tead(allx, positive, negative)
    independent = pairwise(allx, positive, negative)
    assert np.allclose(ts, independent, rtol=0, atol=1e-12)
    assert np.allclose(ts, tead(logs, positive, negative), rtol=0, atol=1e-12)
    previous = json.loads((ROOT / 'results/gene-audit/validation.json').read_text())
    assert np.isclose(ts['CASE'], previous['TCGA']['TEAD_case'], atol=1e-12, rtol=0)
    # Reference-only feature selection for an explicit alternate mapping sensitivity.
    dominant = features.mean().groupby(mapping.canonical).idxmax()
    alt = features[dominant.tolist()].copy()
    alt.columns = dominant.index
    alt_all = pd.concat([alt, case.to_frame('CASE').T])
    alt_scores = tead(alt_all, positive, negative)
    hallmarks = {}
    for line in (ROOT / 'references/h.all.v2025.1.Hs.symbols.gmt').read_text().splitlines():
        name, _, *genes = line.split('\t')
        hallmarks[name] = {aliases.get(g, g) for g in genes}
    removed_programs = set.union(*(hallmarks[k] for k in
        ['HALLMARK_E2F_TARGETS', 'HALLMARK_G2M_CHECKPOINT', 'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION']))
    score_rows, summaries, sensitivities, evidence, contributions = [], [], [], [], []
    weight = pd.Series({**{g: 1/len(positive) for g in positive}, **{g: -1/len(negative) for g in negative}})
    ranks = allx[union].rank(axis=1, method='average', pct=True)
    for label in LABELS:
        ids = selected.index[selected.detailed_category == label]
        mu, sd = logs.loc[ids].mean(), logs.loc[ids].std(ddof=1)
        assert (sd[wang + sigs['core_targets']] > 0).all()
        z = (logs - mu) / sd.replace(0, np.nan)
        metrics = {'TEAD482': ts, 'Wang22_z': z[wang].mean(axis=1),
                   'core_targets_z': z[sigs['core_targets']].mean(axis=1)}
        for metric, values in metrics.items():
            v, a = float(values['CASE']), values.loc[ids]
            summaries.append(dict(cohort=label, metric=metric, n=len(ids), case_score=v,
                reference_mean=a.mean(), reference_median=a.median(), reference_q05=a.quantile(.05),
                reference_q95=a.quantile(.95), reference_min=a.min(), reference_max=a.max(),
                percentile=percentile(a, v), reference_below=int((a < v).sum()),
                reference_equal=int((a == v).sum()), reference_above=int((a > v).sum())))
            for sample in list(ids) + ['CASE']:
                score_rows.append(dict(cohort=label, sample=sample,
                    donor=selected.loc[sample, 'donor'] if sample != 'CASE' else 'CASE',
                    metric=metric, score=values[sample]))
        delta = (ranks.loc['CASE'] - ranks.loc[ids].mean()) * weight
        assert np.isclose(delta.sum(), ts['CASE'] - ts.loc[ids].mean(), atol=1e-12)
        for g in union:
            contributions.append(dict(cohort=label, gene=g, direction='positive' if g in positive else 'negative',
                                      contribution_vs_mean=delta[g]))
        for g in ref.columns:
            evidence.append(dict(cohort=label, gene=g, case_tpm=case[g], reference_median_tpm=ref.loc[ids,g].median(),
                reference_q05_tpm=ref.loc[ids,g].quantile(.05), reference_q95_tpm=ref.loc[ids,g].quantile(.95),
                percentile=percentile(ref.loc[ids,g],case[g]), z_log2tpm1=z.loc['CASE',g]))
        scenarios = [('none', set()), ('remove_top_5', set(delta.nlargest(5).index)),
                     ('remove_top_10', set(delta.nlargest(10).index)),
                     ('exclude_E2F_G2M_EMT', removed_programs)]
        for scenario, drop in scenarios:
            p, n = [g for g in positive if g not in drop], [g for g in negative if g not in drop]
            s = tead(allx, p, n)
            sensitivities.append(dict(cohort=label, scenario=scenario, n_positive=len(p), n_negative=len(n),
                dropped_genes=','.join(sorted(set(union) & drop)), case_score=s['CASE'],
                percentile=percentile(s.loc[ids],s['CASE'])))
        sensitivities.append(dict(cohort=label, scenario='dominant_Ensembl_feature', n_positive=249, n_negative=233,
            dropped_genes='', case_score=alt_scores['CASE'], percentile=percentile(alt_scores.loc[ids],alt_scores['CASE'])))
        rounded_case = linear_tpm(np.log2(case.to_frame('CASE').T + 0.001).round(3))
        rounded_score = tead(rounded_case, positive, negative).iloc[0]
        sensitivities.append(dict(cohort=label, scenario='case_log_rounded_3dp', n_positive=249, n_negative=233,
            dropped_genes='', case_score=rounded_score, percentile=percentile(ts.loc[ids],rounded_score)))
    tables = {'score_summary': pd.DataFrame(summaries), 'sample_scores': pd.DataFrame(score_rows),
              'sensitivity': pd.DataFrame(sensitivities), 'gene_evidence': pd.DataFrame(evidence),
              'contributions': pd.DataFrame(contributions)}
    for name, table in tables.items():
        table.to_csv(OUT / (name + '.tsv'), sep='\t', index=False)
    # Same donors provide a processing-consistency bridge, not independent replication.
    old = pd.read_csv(ROOT / 'results/hippo/sample_scores.tsv', sep='\t', index_col=0)
    old = old[old.disease.fillna('').str.contains('mesothelioma', case=False)].set_index('study_donor_id')
    bridge = selected[selected.detailed_category == 'Mesothelioma'][['donor']].copy()
    bridge['Toil_TEAD482'] = ts.reindex(bridge.index)
    bridge['Treehouse_TEAD482'] = bridge.donor.map(old.TEAD482)
    assert bridge.Treehouse_TEAD482.notna().all()
    bridge['difference'] = bridge.Toil_TEAD482 - bridge.Treehouse_TEAD482
    bridge.to_csv(OUT / 'tcga_processing_bridge.tsv', sep='\t', index_label='sample')
    brain = selected[selected['_study'] == 'GTEX']
    overlap = len(set(brain[brain.detailed_category == LABELS[0]].donor) &
                  set(brain[brain.detailed_category == LABELS[1]].donor))
    compatibility = {
        'status': 'Usable for exploratory reference comparisons; NOT batch-harmonized patient vs normal',
        'reference': 'UCSC Toil RSEM, expression release 2016-09-03, GENCODE v23 probemap',
        'case': 'Existing vendor symbol-level TPM, July 13 left-cerebellar resection; exact aliquot/region unresolved',
        'case_matrix_unchanged': True, 'reference_transformation': 'log2(TPM+0.001) inverted before symbol sums and log2(TPM+1)',
        'duplicate_symbols': mapping[mapping.canonical.duplicated(False)].canonical.unique().tolist(),
        'symbol_policy': 'Sum multiple reference Ensembl features on linear TPM; alternate dominant-feature sensitivity retained',
        'source_precision': 'Logged public values have limited precision; -9.966 is treated as the encoded zero floor. Patient log rounding to 3 decimals is tested separately.',
        'coverage': {'TEAD_positive':249, 'TEAD_negative':233, 'Wang22':22, 'panel':len(ref.columns)},
        'samples_before_selection': metadata.groupby('detailed_category').size().to_dict(),
        'samples_after_selection': selected.groupby('detailed_category').size().to_dict(),
        'unique_normal_donors_across_categories': int(brain.donor.nunique()),
        'normal_donors_shared_between_categories': overlap,
        'missing_covariates': ['Patient library selection/capture and quantifier/annotation',
            'Matched preservation/FFPE and RNA quality', 'Reference age/RIN/postmortem interval in downloaded phenotype',
            'Exact patient aliquot brain layer/gray-white composition'],
        'limits': ['Normal categories are from one GTEx project, with overlapping donors; not independent replications',
            'Normal-reference score is not a calibrated TEAD activation assay in brain',
            'No single-cell localization, deconvolution, cell fractions, diagnostic inference or drug-response estimate',
            'No patient-batch correction attempted: single-case assay and biology are confounded',
            'No FASTQs or Yuga Bio/Modal used; only public processed reference slice downloaded'],
    }
    validation = {'all_checks_passed': True, 'case_TEAD482':float(ts['CASE']),
        'case_matches_existing_result': True, 'all_samples_pairwise_max_error':float(np.max(np.abs(ts.to_numpy()-independent))),
        'TPM_log_rank_invariance':True, 'finite_complete_signatures':True, 'donor_unique_within_category':True,
        'tcga_bridge_n':len(bridge), 'tcga_bridge_spearman':float(spearmanr(bridge.Toil_TEAD482,bridge.Treehouse_TEAD482).statistic),
        'tcga_bridge_median_absolute_difference':float(bridge.difference.abs().median()),
        'duplicate_mapping_max_absolute_score_change':float((alt_scores-ts).abs().max())}
    for name, obj in [('compatibility',compatibility),('validation',validation)]:
        (OUT/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
    plot_distributions(tables['sample_scores'], ts['CASE'])
    plot_genes(tables['gene_evidence'])
    inputs = [ROOT/'inputs/RNA_CASE.geneTPM_nodup.csv',ROOT/'references/signatures.json',
        ROOT/'results/hippo/provenance.json',ROOT/'results/gene-audit/validation.json',ROOT/'results/hippo/sample_scores.tsv',
        ROOT/'references/h.all.v2025.1.Hs.symbols.gmt',Path(__file__)] + list(REF.iterdir())
    manifest = {'date':'2026-12-06', 'python':sys.version, 'numpy':np.__version__, 'pandas':pd.__version__,
        'network_during_analysis':False, 'reference_fetch_manifest':'references/normal-cerebellum/fetch_manifest.json',
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in inputs if p.is_file()},
        'output_sha256':{str(p.relative_to(ROOT)):sha(p) for p in OUT.iterdir() if p.name!='manifest.json'}}
    (OUT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(tables['score_summary'].to_string(index=False))
    print(json.dumps(validation,indent=2));print(json.dumps(compatibility,indent=2))


def plot_distributions(scores, case):
    fig, axes = plt.subplots(3,1,figsize=(10,8),sharex=True)
    lo, hi = min(scores.loc[scores.metric=='TEAD482','score'].min(),case)-.025, max(scores.loc[scores.metric=='TEAD482','score'].max(),case)+.025
    bins = np.linspace(lo,hi,25)
    for ax,label in zip(axes,LABELS):
        vals=scores[(scores.cohort==label)&(scores.metric=='TEAD482')&(scores['sample']!='CASE')].score
        ax.hist(vals,bins=bins,color='#688b9f',edgecolor='white',linewidth=.4)
        ax.axvline(case,color='#a13f30',linewidth=2,label=f'Case {case:.4f}')
        ax.set_title(f'{label} · {len(vals)} donors · case percentile {percentile(vals,case):.1f}',loc='left')
        ax.set_ylabel('Donors');ax.legend(frameon=False)
    axes[-1].set_xlabel('TEAD482 signed rank score (identical definition in all samples)')
    fig.suptitle('Normal cerebellum comparison and same-pipeline tumor context\nGTEx categories overlap in donors; vendor patient remains a separate assay',fontsize=12)
    fig.tight_layout(rect=[0,0,1,.94]);fig.savefig(OUT/'tead_distributions.png',dpi=170);plt.close(fig)


def plot_genes(evidence):
    genes=['YAP1','WWTR1','ANKRD1','AXL','CTGF','CYR61','AMOTL2','NUAK2','RBMS3','DOCK5','PTPN14','ASAP1','GFAP','AQP4','RBFOX3','PTPRC','CD68','COL1A1']
    grid=evidence[evidence.gene.isin(genes)].pivot(index='gene',columns='cohort',values='percentile').reindex(index=genes,columns=LABELS)
    fig,ax=plt.subplots(figsize=(8,8));im=ax.imshow(grid,vmin=0,vmax=100,cmap='coolwarm',aspect='auto')
    ax.set_xticks(range(3),['Normal\ncerebellum','Normal cerebellar\nhemisphere','TCGA MESO\nToil']);ax.set_yticks(range(len(genes)),genes)
    for i in range(len(genes)):
        for j in range(3):ax.text(j,i,f'{grid.iloc[i,j]:.1f}',ha='center',va='center',fontsize=9)
    ax.set_title('Gene-level context: case percentile in each reference\nNot cell fractions or tumor-localized activity')
    fig.colorbar(im,ax=ax,label='Empirical reference percentile');fig.tight_layout();fig.savefig(OUT/'gene_context.png',dpi=170);plt.close(fig)


if __name__ == '__main__':
    main()
