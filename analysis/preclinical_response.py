"""Preclinical drug-response evidence for TEAD and MTA-cooperative PRMT5 inhibitors.

PUBLIC DATA ONLY. Research support. Cell-line dependency is not patient response.

Run from the project root:   .venv/bin/python analysis/preclinical_response.py
Re-fetch DepMap on the DGX:  .venv/bin/python analysis/preclinical_response.py --spark

Inputs
  references/preclinical/                 cached public downloads (manifest-checked)
  references/preclinical/depmap-24q4/     compact per-gene extracts cut from the full
                                          DepMap 24Q4 release on the DGX (see spark_step)
  references/preclinical/geo/             verified GEO supplementary files
  references/caris-panel/caris_720_genes.txt
  results/requant/salmon_gencode_v23_gene_tpm.tsv    patient (off-panel genes only)
Outputs
  results/preclinical-response/*.tsv, *.png, manifest.json
"""
from __future__ import annotations
import argparse, csv as _csv, gzip, hashlib, json, os, re, subprocess, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import mannwhitneyu, rankdata, ttest_ind

RNG = np.random.default_rng(20261228)
REF = 'references/preclinical/'
DM = REF + 'depmap-24q4/'
GEO = REF + 'geo/'
PANEL = REF + 'panels/'
OUT = 'results/preclinical-response/'
TODAY = '2026-12-28'
for d in (OUT, REF, GEO, PANEL):
    os.makedirs(d, exist_ok=True)

# --------------------------------------------------------------------------- downloads
# Every URL below was fetched and verified on 2026-12-28.
DOWNLOADS = {
    # DepMap 24Q4 Public, figshare article 27993248, DOI 10.25452/figshare.plus.27993248.v1
    'Model.csv': ('https://ndownloader.figshare.com/files/51065297', REF),
    'DepMap_24Q4_README.txt': ('https://ndownloader.figshare.com/files/51065795', REF),
    'CRISPRInferredCommonEssentials.csv': ('https://ndownloader.figshare.com/files/51064916', REF),
    # PRISM Repurposing Public 24Q2, figshare 25917643
    'Repurposing_Public_24Q2_Treatment_Meta_Data.csv': ('https://ndownloader.figshare.com/files/46631146', REF),
    'Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv': ('https://ndownloader.figshare.com/files/46630978', REF),
    'Repurposing_Public_24Q2_Readme.txt': ('https://ndownloader.figshare.com/files/46631143', REF),
    # GDSC release 8.5
    'GDSC2_fitted_dose_response_27Oct23.xlsx': ('https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx', REF),
    'screened_compounds_rel_8.5.csv': ('https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/screened_compounds_rel_8.5.csv', REF),
    'Cell_Lines_Details.xlsx': ('https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/Cell_Lines_Details.xlsx', REF),
    # GEO supplementary files (each record opened and verified 2026-12-28)
    'GSE262853_CountData.csv.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262853/suppl/GSE262853_CountData.csv.gz', GEO),
    'GSE262853_series_matrix.txt.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262853/matrix/GSE262853_series_matrix.txt.gz', GEO),
    'GSE215114_fpkm_genename.txt.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE215nnn/GSE215114/suppl/GSE215114_fpkm_genename.txt.gz', GEO),
    'GSE222960_H226_Counts.txt.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222960/suppl/GSE222960_H226_Counts.txt.gz', GEO),
    'GSE222960_ACHN_Counts.txt.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222960/suppl/GSE222960_ACHN_Counts.txt.gz', GEO),
    'GSE305224_NGS4277_counts.tsv.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305224/suppl/GSE305224_NGS4277_counts.tsv.gz', GEO),
    'GSE305224_NGS4406_counts.tsv.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305224/suppl/GSE305224_NGS4406_counts.tsv.gz', GEO),
    'GSE305224_NGS4463_counts.tsv.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305224/suppl/GSE305224_NGS4463_counts.tsv.gz', GEO),
    'GSE305224_NGS4967_counts.tsv.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305224/suppl/GSE305224_NGS4967_counts.tsv.gz', GEO),
    'GSE305224_series_matrix.txt.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305224/matrix/GSE305224_series_matrix.txt.gz', GEO),
    'GSE269899_H226_TEADivDMSO.txt.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269899/suppl/GSE269899_H226_TEADivDMSO.txt.gz', GEO),
    'GSE269899_H2052_sgNF1_TEADi_RNAseq.tsv.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269899/suppl/GSE269899_H2052_sgNF1_TEADi_RNAseq.tsv.gz', GEO),
    'GSE240145_expression_read_counts.csv.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE240nnn/GSE240145/suppl/GSE240145_expression_read_counts.csv.gz', GEO),
    'GSE273376_count_matrix.csv.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE273nnn/GSE273376/suppl/GSE273376_pancreas_cell_lines.AM9747.count_matrix.csv.gz', GEO),
    'GSE273376_colData.csv.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE273nnn/GSE273376/suppl/GSE273376_pancreas_cell_lines.AM9747.colData.csv.gz', GEO),
    # published per-line drug-response panels
    # MRTX1719 Supplementary Table S3 (Smith et al., Cancer Discov 2023, PMID 37552839)
    'MRTX1719_SuppTableS3.xlsx': ('https://ndownloader.figshare.com/files/43002701', PANEL),
    # FunGeST patient-derived pleural mesothelioma cell lines (Assie/Jean, PMID 40991303; Zenodo 15065200)
    'FunGeST_PM_cellline_annotation.xlsx': ('https://zenodo.org/api/records/15065200/files/Pleural%20mesothelioma%20cell%20lines%20annotation.xlsx/content', PANEL),
    'FunGeST_AACR_SuppTable7.xlsx': ('https://ndownloader.figshare.com/files/60748929', PANEL),
}
MANIFEST: dict = {}


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def fetch(name):
    url, d = DOWNLOADS[name]
    p = os.path.join(d, name)
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        print('  download', name)
        subprocess.run(['curl', '-sS', '-L', '--retry', '3', '--max-time', '900', '-o', p, url], check=True)
    if name not in MANIFEST:
        MANIFEST[name] = {'url': url, 'path': p, 'bytes': os.path.getsize(p),
                          'sha256': sha256(p), 'retrieved': TODAY}
    return p


# --------------------------------------------------------------- DGX (spark) heavy step
SPARK_FETCH = r'''
set -u; D=~/data/public-refs/depmap-24q4; mkdir -p "$D"; cd "$D"
while read -r n u; do [ -z "$n" ] && continue; [ -s "$n" ] && continue
  curl -sS -L --retry 3 -o "$n.part" "$u" && mv "$n.part" "$n"; done <<'U'
CRISPRGeneEffect.csv https://ndownloader.figshare.com/files/51064667
OmicsExpressionProteinCodingGenesTPMLogp1.csv https://ndownloader.figshare.com/files/51065489
OmicsCNGene.csv https://ndownloader.figshare.com/files/51065324
OmicsAbsoluteCNGene.csv https://ndownloader.figshare.com/files/51065303
OmicsLoH.csv https://ndownloader.figshare.com/files/51065717
OmicsSomaticMutations.csv https://ndownloader.figshare.com/files/51065732
Model.csv https://ndownloader.figshare.com/files/51065297
README.txt https://ndownloader.figshare.com/files/51065795
CRISPRInferredCommonEssentials.csv https://ndownloader.figshare.com/files/51064916
Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv https://ndownloader.figshare.com/files/46630984
Repurposing_Public_24Q2_LFC_COLLAPSED.csv https://ndownloader.figshare.com/files/46631056
Repurposing_Public_24Q2_Treatment_Meta_Data.csv https://ndownloader.figshare.com/files/46631146
Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv https://ndownloader.figshare.com/files/46630978
Repurposing_Public_24Q2_Readme.txt https://ndownloader.figshare.com/files/46631143
chronos26q3_gene_effect.csv https://ndownloader.figshare.com/files/72158995
U
ls -la "$D"
'''


def spark_step():
    """The 3.4 GB DepMap pull runs on the DGX; ~85 MB of per-gene extracts come back.

    Equivalent manual steps:
        ssh spark 'bash -s' <<< "$SPARK_FETCH"
        scp analysis/_spark_extract.py spark:~/
        ssh spark '~/code/mesothelioma/.venv/bin/python -I ~/_spark_extract.py'
        scp 'spark:~/data/public-refs/depmap-24q4/extract/*' references/preclinical/depmap-24q4/
    """
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), '_spark_extract.py')
    if not os.path.exists(src):
        sys.exit('missing %s (the DGX extraction script)' % src)
    subprocess.run(['ssh', 'spark', 'bash', '-s'], input=SPARK_FETCH.encode(), check=True)
    subprocess.run(['scp', '-q', src, 'spark:~/_spark_extract.py'], check=True)
    subprocess.run(['ssh', 'spark', '~/code/mesothelioma/.venv/bin/python -I ~/_spark_extract.py'], check=True)
    os.makedirs(DM, exist_ok=True)
    subprocess.run('scp -q "spark:~/data/public-refs/depmap-24q4/extract/*" ' + DM, shell=True, check=True)
    subprocess.run('scp -q "spark:~/data/public-refs/depmap-24q4/Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv" ' + DM,
                   shell=True, check=True)


# ------------------------------------------------------------------------------- stats
def boot_ci(a, b, n=4000):
    a, b = np.asarray(a, float), np.asarray(b, float)
    dm, dd = [], []
    for _ in range(n):
        x = RNG.choice(a, len(a), True); y = RNG.choice(b, len(b), True)
        dm.append(x.mean() - y.mean())
        sp = np.sqrt(((len(x) - 1) * x.var(ddof=1) + (len(y) - 1) * y.var(ddof=1)) / (len(x) + len(y) - 2))
        dd.append((x.mean() - y.mean()) / sp if sp > 0 else np.nan)
    return (np.nanpercentile(dm, 2.5), np.nanpercentile(dm, 97.5),
            np.nanpercentile(dd, 2.5), np.nanpercentile(dd, 97.5))


def contrast(vals, grp, gene, label, stratum, min_n=3):
    vals = pd.Series(vals).astype(float)
    grp = pd.Series(grp).reindex(vals.index).fillna(False).astype(bool)
    a = vals[grp.values].dropna(); b = vals[~grp.values].dropna()
    base = dict(gene=gene, comparison=label, stratum=stratum, n_alt=len(a), n_wt=len(b),
                mean_alt=round(a.mean(), 4) if len(a) else np.nan,
                mean_wt=round(b.mean(), 4) if len(b) else np.nan)
    if len(a) < min_n or len(b) < min_n:
        return {**base, 'diff': np.nan, 'diff_lo': np.nan, 'diff_hi': np.nan, 'cohen_d': np.nan,
                'd_lo': np.nan, 'd_hi': np.nan, 'mwu_p': np.nan, 'note': 'n too small'}
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    lo, hi, dlo, dhi = boot_ci(a.values, b.values)
    return {**base, 'diff': round(a.mean() - b.mean(), 4), 'diff_lo': round(lo, 4), 'diff_hi': round(hi, 4),
            'cohen_d': round((a.mean() - b.mean()) / sp, 3) if sp > 0 else np.nan,
            'd_lo': round(dlo, 3), 'd_hi': round(dhi, 3),
            'mwu_p': float('%.3g' % mannwhitneyu(a, b).pvalue), 'note': ''}


def alias_map():
    h = pd.read_csv('references/hgnc_complete_set.txt', sep='\t', low_memory=False)
    cur = set(h.symbol.dropna())
    m = {}
    for col in ['prev_symbol', 'alias_symbol']:
        for sym, al in zip(h.symbol, h[col].fillna('')):
            for a in str(al).split('|'):
                a = a.strip()
                if a and a not in cur and a not in m:
                    m[a] = sym
    e2s = dict(zip(h.ensembl_gene_id.dropna(), h.loc[h.ensembl_gene_id.notna(), 'symbol']))
    return m, e2s, cur


# =========================================================== Q1  DepMap dependency
DEL = 0.2            # relative CN threshold for a deep / homozygous deletion
TS_CUT = 0.3         # relative CN threshold used with LoF calls for tumour suppressors
PR_GENES = ['PRMT5', 'MAT2A', 'WDR77', 'RIOK1', 'CLNS1A', 'MTAP']
HIPPO = ['YAP1', 'WWTR1', 'TEAD1', 'TEAD2', 'TEAD3', 'TEAD4']


def q1_depmap():
    print('\n===== Q1  DepMap 24Q4 Public =====')
    ce = pd.read_csv(DM + 'crispr_gene_effect_24q4.tsv', sep='\t', index_col=0)
    cnr = pd.read_csv(DM + 'cn_relative.tsv', sep='\t', index_col=0)
    loh = pd.read_csv(DM + 'loh.tsv', sep='\t', index_col=0)
    ex = pd.read_csv(DM + 'expression_log2tpm1.tsv', sep='\t', index_col=0)
    mut = pd.read_csv(DM + 'mutations_genes_of_interest.tsv', sep='\t', low_memory=False)
    mod = pd.read_csv(fetch('Model.csv'), low_memory=False).set_index('ModelID')
    ce26 = pd.read_csv(DM + 'crispr_gene_effect_26q3.tsv', sep='\t', index_col=0)

    ov = ce.index
    meso = mod.OncotreePrimaryDisease.reindex(ov).astype(str).str.contains('Mesothelioma').fillna(False)
    sub = (mod.OncotreeSubtype.reindex(ov).astype(str)
           .str.replace('Pleural Mesothelioma, ', '', regex=False).str.replace(' Type', '', regex=False))

    lof_models = lambda g: set(mut.loc[(mut.HugoSymbol == g) & (mut.TumorSuppressorHighImpact == True), 'ModelID'])
    alt_models = lambda g: set(mut.loc[(mut.HugoSymbol == g) & (mut.VepImpact.isin(['HIGH', 'MODERATE'])), 'ModelID'])

    def call(g):
        dele = set(cnr.index[cnr[g] < TS_CUT]) if g in cnr else set()
        return (pd.Series(ov.isin(lof_models(g) | dele), index=ov),
                pd.Series(ov.isin(alt_models(g) | dele), index=ov))

    mtap_del = (cnr.MTAP.reindex(ov) < DEL).fillna(False)
    cdkn2a_del = (cnr.CDKN2A.reindex(ov) < DEL).fillna(False)
    NF2l, NF2a = call('NF2'); L1l, L1a = call('LATS1'); L2l, L2a = call('LATS2'); BAPl, _ = call('BAP1')
    L12l, L12a = L1l | L2l, L1a | L2a
    patient_cfg = L12l & ~NF2a
    patient_cfg_broad = L12a & ~NF2a

    mex = ex.MTAP.reindex(ov)
    qc = pd.DataFrame({'del': mtap_del, 'expr': mex}).dropna()
    print('MTAP call QC (CN<%.1f): deleted n=%d median log2(TPM+1) %.2f | intact n=%d median %.2f'
          % (DEL, qc['del'].sum(), qc.expr[qc['del']].median(), (~qc['del']).sum(), qc.expr[~qc['del']].median()))

    # ---------------- Q1a  PRMT5 axis by MTAP status
    rows = []
    for g in PR_GENES:
        rows.append(contrast(ce[g], mtap_del, g, 'MTAP deep deletion vs intact', 'pan-cancer'))
        rows.append(contrast(ce[g][meso], mtap_del[meso], g, 'MTAP deep deletion vs intact', 'mesothelioma'))
        rows.append(contrast(ce[g][~meso], mtap_del[~meso], g, 'MTAP deep deletion vs intact', 'non-mesothelioma'))
        md = mtap_del
        rows.append(contrast(ce[g][md], BAPl[md], g, 'BAP1 loss vs intact, within MTAP-deleted', 'pan-cancer'))
        rows.append(contrast(ce[g][md], meso[md], g, 'mesothelioma vs other lineage, within MTAP-deleted', 'pan-cancer'))
        rows.append(contrast(ce[g][md], cdkn2a_del[md], g, 'CDKN2A co-deletion vs not, within MTAP-deleted', 'pan-cancer'))
    q1a = pd.DataFrame(rows)
    q1a.to_csv(OUT + 'q1a_prmt5_axis_by_mtap.tsv', sep='\t', index=False)
    print(q1a[q1a.comparison.str.startswith('MTAP')][
        ['gene', 'stratum', 'n_alt', 'n_wt', 'mean_alt', 'mean_wt', 'diff', 'cohen_d', 'd_lo', 'd_hi', 'mwu_p']
    ].to_string(index=False))

    # release robustness (26Q3 Chronos gene effect)
    rb = []
    ov26 = ce26.index.intersection(cnr.index)
    md26 = (cnr.MTAP.reindex(ov26) < DEL).fillna(False)
    for g in ['PRMT5', 'MAT2A', 'WDR77', 'RIOK1']:
        if g in ce26:
            rb.append({**contrast(ce26[g].reindex(ov26), md26, g, 'MTAP deep deletion vs intact', 'pan-cancer'),
                       'release': 'Chronos parameters, Public 26Q3'})
        rb.append({**contrast(ce[g], mtap_del, g, 'MTAP deep deletion vs intact', 'pan-cancer'),
                   'release': 'DepMap 24Q4 Public'})
    for g in ['YAP1', 'WWTR1', 'TEAD1']:
        if g in ce26:
            rb.append({**contrast(ce26[g].reindex(ov26), NF2l.reindex(ov26), g, 'NF2 loss vs wild type', 'pan-cancer'),
                       'release': 'Chronos parameters, Public 26Q3'})
        rb.append({**contrast(ce[g], NF2l, g, 'NF2 loss vs wild type', 'pan-cancer'),
                   'release': 'DepMap 24Q4 Public'})
    pd.DataFrame(rb).to_csv(OUT + 'q1_release_robustness.tsv', sep='\t', index=False)

    # ---------------- Q1b  Hippo effector dependency by genotype
    ce = ce.copy()
    ce['YAP1_or_WWTR1_min'] = ce[['YAP1', 'WWTR1']].min(axis=1)
    ce['TEAD1_4_mean'] = ce[['TEAD1', 'TEAD2', 'TEAD3', 'TEAD4']].mean(axis=1)
    groups = [('NF2 loss (LoF or deletion)', NF2l),
              ('NF2 any protein-altering or deletion', NF2a),
              ('LATS1 loss', L1l), ('LATS2 loss', L2l), ('LATS1 or LATS2 loss', L12l),
              ('LATS1 and LATS2 both altered', L1a & L2a),
              ('LATS1/2 loss AND NF2 intact  [patient configuration]', patient_cfg),
              ('LATS1/2 any-alteration AND NF2 intact', patient_cfg_broad),
              ('NF2 loss AND LATS1/2 loss', NF2l & L12l),
              ('BAP1 loss (LoF or deletion)', BAPl)]
    rows = []
    for g in HIPPO + ['YAP1_or_WWTR1_min', 'TEAD1_4_mean']:
        for lab, grp in groups:
            rows.append(contrast(ce[g], grp, g, lab, 'pan-cancer'))
            rows.append(contrast(ce[g][meso], grp[meso], g, lab, 'mesothelioma'))
    q1b = pd.DataFrame(rows)
    q1b.to_csv(OUT + 'q1b_hippo_by_genotype.tsv', sep='\t', index=False)
    print('\nQ1b headline (pan-cancer):')
    print(q1b[(q1b.stratum == 'pan-cancer') & q1b.gene.isin(['YAP1', 'WWTR1', 'TEAD1', 'YAP1_or_WWTR1_min'])][
        ['gene', 'comparison', 'n_alt', 'mean_alt', 'mean_wt', 'diff', 'cohen_d', 'd_lo', 'd_hi', 'mwu_p']
    ].to_string(index=False))

    # ---------------- Q1c  mesothelioma lines and patient-like lines
    ml = ov[meso]
    tab = pd.DataFrame({
        'line': mod.StrippedCellLineName.reindex(ml), 'histology': sub.reindex(ml),
        'site': mod.PrimaryOrMetastasis.reindex(ml),
        'BAP1_loss': BAPl.reindex(ml), 'NF2_altered': NF2a.reindex(ml),
        'LATS1_loss': L1l.reindex(ml), 'LATS2_loss': L2l.reindex(ml),
        'LATS1_any': L1a.reindex(ml), 'LATS2_any': L2a.reindex(ml),
        'MTAP_CN': cnr.MTAP.reindex(ml).round(3), 'CDKN2A_CN': cnr.CDKN2A.reindex(ml).round(3),
        'CDKN2B_CN': cnr.CDKN2B.reindex(ml).round(3), 'NF2_CN': cnr.NF2.reindex(ml).round(3),
        'MTAP_expr_log2TPM1': ex.MTAP.reindex(ml).round(2),
        'BAP1_LoH': loh.BAP1.reindex(ml).round(2) if 'BAP1' in loh.columns else np.nan})
    for g in PR_GENES + HIPPO + ['YAP1_or_WWTR1_min', 'TEAD1_4_mean']:
        tab['dep_' + g] = ce[g].reindex(ml).round(3)
    tab['f_BAP1_loss'] = tab.BAP1_loss.astype(int)
    tab['f_9p21_del'] = ((tab.MTAP_CN < DEL) & (tab.CDKN2A_CN < DEL)).astype(int)
    tab['f_LATS_alt'] = (tab.LATS1_any | tab.LATS2_any).astype(int)
    tab['f_NF2_intact'] = (~tab.NF2_altered).astype(int)
    tab['patient_config_score'] = tab[['f_BAP1_loss', 'f_9p21_del', 'f_LATS_alt', 'f_NF2_intact']].sum(axis=1)
    tab = tab.sort_values(['patient_config_score', 'line'], ascending=[False, True])
    tab.to_csv(OUT + 'q1c_mesothelioma_lines.tsv', sep='\t')
    print('\nQ1c mesothelioma lines ordered by resemblance to the patient DNA configuration (max 4):')
    print(tab[['line', 'histology', 'f_BAP1_loss', 'f_9p21_del', 'f_LATS_alt', 'f_NF2_intact',
               'patient_config_score', 'dep_PRMT5', 'dep_WDR77', 'dep_YAP1', 'dep_TEAD1']].to_string())

    allt = pd.DataFrame({
        'line': mod.StrippedCellLineName.reindex(ov), 'lineage': mod.OncotreeLineage.reindex(ov),
        'disease': mod.OncotreePrimaryDisease.reindex(ov),
        'f_BAP1_loss': BAPl.astype(int),
        'f_9p21_del': ((cnr.MTAP.reindex(ov) < DEL) & (cnr.CDKN2A.reindex(ov) < DEL)).fillna(False).astype(int),
        'f_LATS_alt': L12a.astype(int), 'f_NF2_intact': (~NF2a).astype(int)})
    allt['patient_config_score'] = allt[['f_BAP1_loss', 'f_9p21_del', 'f_LATS_alt', 'f_NF2_intact']].sum(axis=1)
    for g in ['PRMT5', 'WDR77', 'MAT2A', 'RIOK1', 'YAP1', 'WWTR1', 'TEAD1', 'YAP1_or_WWTR1_min']:
        allt['dep_' + g] = ce[g].reindex(ov).round(3)
    m4 = allt.patient_config_score == 4
    allt[m4].sort_values('dep_PRMT5').to_csv(OUT + 'q1c_patient_like_lines_pancancer.tsv', sep='\t')
    print('\nLines matching all four patient DNA features: n=%d pan-cancer, %d mesothelioma'
          % (int(m4.sum()), int((tab.patient_config_score == 4).sum())))
    rows = []
    for g in ['PRMT5', 'WDR77', 'MAT2A', 'YAP1', 'WWTR1', 'TEAD1', 'YAP1_or_WWTR1_min']:
        rows.append(contrast(ce[g].reindex(ov), m4, g, '4/4 patient-config match vs all other lines', 'pan-cancer'))
        rows.append(contrast(ce[g][meso], (m4 & meso)[meso], g, '4/4 patient-config match vs other mesothelioma lines', 'mesothelioma'))
        rows.append(contrast(ce[g].reindex(ov), allt.patient_config_score >= 3, g,
                             '>=3/4 patient-config match vs rest', 'pan-cancer'))
    pd.DataFrame(rows).to_csv(OUT + 'q1c_patient_config_dependency.tsv', sep='\t', index=False)

    counts = pd.DataFrame(
        [{'group': lab, 'n_pan_cancer': int(g.sum()), 'n_mesothelioma': int((g & meso).sum())} for lab, g in groups]
        + [{'group': 'MTAP deep deletion (CN<0.2)', 'n_pan_cancer': int(mtap_del.sum()), 'n_mesothelioma': int((mtap_del & meso).sum())},
           {'group': '9p21 deep deletion (MTAP+CDKN2A)', 'n_pan_cancer': int((mtap_del & cdkn2a_del).sum()), 'n_mesothelioma': int((mtap_del & cdkn2a_del & meso).sum())},
           {'group': 'all four patient DNA features', 'n_pan_cancer': int(m4.sum()), 'n_mesothelioma': int((tab.patient_config_score == 4).sum())},
           {'group': 'CRISPR-screened lines (all)', 'n_pan_cancer': len(ov), 'n_mesothelioma': int(meso.sum())}])
    counts.to_csv(OUT + 'q1_group_sizes.tsv', sep='\t', index=False)
    print('\n' + counts.to_string(index=False))

    return dict(ce=ce, ce26=ce26, cnr=cnr, ex=ex, mod=mod, meso=meso, mtap_del=mtap_del,
                NF2l=NF2l, NF2a=NF2a, L12l=L12l, L12a=L12a, BAPl=BAPl, patient_cfg=patient_cfg,
                tab=tab, q1a=q1a, q1b=q1b, ov=ov)


# =========================================================== Q1d  drug screens
def q1d_drugs(D):
    print('\n===== Q1d  public drug screens =====')
    ce, cnr, mod, meso = D['ce'], D['cnr'], D['mod'], D['meso']
    NF2a, L12a, BAPl = D['NF2a'], D['L12a'], D['BAPl']
    rows, avail = [], []

    tm = pd.read_csv(fetch('Repurposing_Public_24Q2_Treatment_Meta_Data.csv'), low_memory=False)
    gd = pd.read_csv(fetch('screened_compounds_rel_8.5.csv'))
    WANT = {
        'TEAD inhibitor (any)': r'\btead\b|vt-?3989|vt-?10[37]|k-?975|iag ?933|gne-?7883|gne-?8025|ism6331|swtx|verteporfin',
        'MTA-cooperative PRMT5 inhibitor': r'mrtx1719|bms-?986504|tng ?908|tng ?462|tng ?456|amg ?193|bay ?3713372',
        'PRMT5 inhibitor (SAM-competitive)': r'gsk3326595|gsk ?591|jnj-?64619178|pf-?06939999|epz015|onametostat|pemrametostat',
        'MAT2A inhibitor': r'ag-?270|mat2a|idf-?11774',
        'CDK4/6 inhibitor': r'abemaciclib|palbociclib|ribociclib|trilaciclib',
        'antifolate': r'pemetrexed|methotrexate|pralatrexate',
        'platinum': r'cisplatin|carboplatin|oxaliplatin'}
    for cls, pat in WANT.items():
        pn = sorted({x for x in tm['name'].dropna().astype(str).unique() if re.search(pat, x, re.I)})
        gn = sorted({x for x in gd.DRUG_NAME.dropna().astype(str).unique() if re.search(pat, x, re.I)})
        avail.append({'class': cls, 'in_PRISM_Repurposing_24Q2': '; '.join(pn) or 'NONE',
                      'in_GDSC_release_8.5': '; '.join(gn) or 'NONE'})
    av = pd.DataFrame(avail)
    av.to_csv(OUT + 'q1d_compound_availability.tsv', sep='\t', index=False)
    print(av.to_string(index=False))

    GENO = lambda idx: [
        ('MTAP deep deletion', (cnr.MTAP.reindex(idx) < DEL).fillna(False)),
        ('NF2 altered', NF2a.reindex(idx).fillna(False)),
        ('LATS1/2 altered', L12a.reindex(idx).fillna(False)),
        ('LATS1/2 altered & NF2 intact', (L12a & ~NF2a).reindex(idx).fillna(False)),
        ('BAP1 loss', BAPl.reindex(idx).fillna(False)),
        ('mesothelioma lineage', meso.reindex(idx).fillna(False))]

    pm = DM + 'Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv'
    if os.path.exists(pm):
        m = pd.read_csv(pm, index_col=0, low_memory=False)
        m.index = [str(i).replace('BRD:', '') for i in m.index]
        bid = dict(tm[['broad_id', 'name']].dropna().drop_duplicates().itertuples(index=False, name=None))
        sel = {b: n for b, n in bid.items() if b in m.index and re.search(
            r'gsk3326595|jnj-64619178|palbociclib|ribociclib|abemaciclib|pemetrexed|cisplatin|carboplatin|verteporfin',
            str(n), re.I)}
        for b, n in sorted(sel.items(), key=lambda x: str(x[1])):
            row = m.loc[b]
            if isinstance(row, pd.DataFrame):
                row = row.iloc[0]
            row = row.dropna()
            for lab, grp in GENO(row.index):
                r = contrast(row, grp, n, lab + ' vs rest', 'PRISM Repurposing 24Q2 primary, log2FC @2.5uM')
                r['screen'] = 'PRISM Repurposing 24Q2'
                r['readout'] = 'log2 fold change (more negative = more killing)'
                rows.append(r)
    else:
        print('  PRISM matrix not cached locally (lives on the DGX); skipping PRISM contrasts')

    g2 = pd.read_excel(fetch('GDSC2_fitted_dose_response_27Oct23.xlsx'))
    cos = mod.COSMICID.dropna()
    c2m = pd.Series(cos.index.values, index=cos.astype('int64').values)
    g2 = g2[g2.DRUG_NAME.isin(['Pemetrexed', 'Cisplatin', 'Palbociclib', 'Ribociclib', 'GSK591'])].copy()
    g2['ModelID'] = g2.COSMIC_ID.astype('int64').map(c2m)
    g2 = g2.dropna(subset=['ModelID'])
    for dn, sdf in g2.groupby('DRUG_NAME'):
        s = sdf.groupby('ModelID').LN_IC50.mean()
        for lab, grp in GENO(s.index):
            r = contrast(s, grp, dn, lab + ' vs rest', 'GDSC2 release 8.5, ln(IC50) uM')
            r['screen'] = 'GDSC2 8.5'
            r['readout'] = 'ln IC50 (more negative = more sensitive)'
            rows.append(r)
    # --- published per-line panel for an actual MTA-cooperative PRMT5 inhibitor (MRTX1719)
    mx = pd.read_excel(fetch('MRTX1719_SuppTableS3.xlsx'), header=2)
    mx.columns = ['line', 'disease', 'subtype', 'rel_IC50_uM', 'rel_IC50_log_uM', 'AUC', 'max_inhibition', 'MTAP_call']
    mx = mx.dropna(subset=['line'])
    mx['MTAP_call'] = mx.MTAP_call.astype(str).str.strip()
    mx['key'] = mx.line.astype(str).str.upper().str.replace(r'[^A-Z0-9]', '', regex=True)
    name2id = {str(v).upper().replace('-', '').replace(' ', ''): k
               for k, v in mod.StrippedCellLineName.dropna().items()}
    mx['ModelID'] = mx.key.map(name2id)
    mx['dep_PRMT5'] = mx.ModelID.map(ce.PRMT5)
    mx['DepMap_MTAP_CN'] = mx.ModelID.map(cnr.MTAP)
    mx['mesothelioma'] = mx.ModelID.map(meso).fillna(False) | mx.disease.astype(str).str.contains('esotheli', case=False)
    mx.to_csv(OUT + 'q1d_mrtx1719_111line_panel.tsv', sep='\t', index=False)
    # the call column mixes assay provenance: HomDel, 'HomDel Crown', 'HomDel -Monoceros', 'Null via Agios'
    hom = mx.MTAP_call.str.contains('HomDel|Null', case=False, na=False)
    for col, lab in [('AUC', 'MRTX1719 AUC'), ('rel_IC50_log_uM', 'MRTX1719 log10 relative IC50 (uM)'),
                     ('max_inhibition', 'MRTX1719 maximum inhibition')]:
        r = contrast(pd.to_numeric(mx.set_index('line')[col], errors='coerce'),
                     pd.Series(hom.values, index=mx.line), lab, 'MTAP homozygous deletion vs intact',
                     'Mirati 111-line 5-day viability panel')
        r['screen'] = 'MRTX1719 Supplementary Table S3 (PMID 37552839)'
        r['readout'] = lab
        rows.append(r)
    print('\nMRTX1719 111-line panel: MTAP calls %s' % mx.MTAP_call.value_counts().to_dict())
    print('  mesothelioma lines in that panel: %s'
          % ', '.join('%s (%s, AUC %.0f)' % (a, b, c) for a, b, c in
                      zip(mx.line[mx.mesothelioma], mx.MTAP_call[mx.mesothelioma], mx.AUC[mx.mesothelioma])))
    print('  AUC  MTAP-HomDel n=%d mean %.0f | intact n=%d mean %.0f'
          % (hom.sum(), mx.AUC[hom].mean(), (~hom).sum(), mx.AUC[~hom].mean()))

    # --- FunGeST 48-line patient-derived mesothelioma panel (platinum / pemetrexed and 18 others)
    ann = pd.read_excel(fetch('FunGeST_PM_cellline_annotation.xlsx'), header=2)
    ann = ann.rename(columns={ann.columns[0]: 'line'}).dropna(subset=['line']).set_index('line')
    ann.columns = [str(c).replace('\n', ' ').strip() for c in ann.columns]
    ic = pd.read_excel(fetch('FunGeST_AACR_SuppTable7.xlsx'), sheet_name='Table S7.4', header=2)
    auc = pd.read_excel(fetch('FunGeST_AACR_SuppTable7.xlsx'), sheet_name='Table S7.3', header=2)
    for df in (ic, auc):
        df.rename(columns={df.columns[0]: 'drug'}, inplace=True)
    lines = [c for c in auc.columns if str(c).startswith('MPM_')]
    mu = lambda s: s.astype(str).str.upper().str.strip().eq('M')
    FG = {'NF2 mutated': mu(ann.NF2), 'LATS2 mutated': mu(ann.LATS2), 'BAP1 mutated': mu(ann.BAP1),
          'CDKN2A altered': mu(ann.CDKN2A),
          'LATS2 mutated & NF2 wild type  [patient configuration]': mu(ann.LATS2) & ~mu(ann.NF2),
          'NF2_Hippo_core altered': mu(ann['NF2_Hippo_core'])}
    frows = []
    # does LATS2 loss with intact NF2 raise the published YAP/TAZ target score?
    for lab, grp in FG.items():
        r = contrast(pd.to_numeric(ann['YAP_TAZ target score'], errors='coerce'), grp,
                     'YAP_TAZ target score', lab + ' vs rest', 'FunGeST 58 patient-derived PM lines')
        r['screen'] = 'FunGeST annotation (Zenodo 15065200)'; r['readout'] = 'YAP/TAZ target score (higher = more output)'
        frows.append(r)
    for df, kind, direction in [(auc, 'AUC', 'lower = more sensitive'), (ic, 'IC50 (uM)', 'lower = more sensitive')]:
        d = df.set_index('drug')[lines].apply(pd.to_numeric, errors='coerce')
        for drug in d.index.dropna():
            s = d.loc[drug].dropna()
            for lab, grp in FG.items():
                r = contrast(s, grp.reindex(s.index).fillna(False), drug, lab + ' vs rest',
                             'FunGeST extension screen, %s' % kind)
                r['screen'] = 'FunGeST 48-line PM panel (PMID 40991303 Table S7)'; r['readout'] = '%s, %s' % (kind, direction)
                frows.append(r)
    fg = pd.DataFrame(frows)
    fg.to_csv(OUT + 'q4_fungest_pm_panel_by_genotype.tsv', sep='\t', index=False)
    print('\nFunGeST patient-derived PM panel, %d lines with drug data, genotype group sizes:' % len(lines))
    print('  ' + ', '.join('%s n=%d' % (k, int(v.reindex(lines).fillna(False).sum())) for k, v in FG.items()))
    print(fg[(fg.gene == 'YAP_TAZ target score')][
        ['gene', 'comparison', 'n_alt', 'n_wt', 'mean_alt', 'mean_wt', 'diff', 'cohen_d', 'd_lo', 'd_hi', 'mwu_p']
    ].to_string(index=False))
    sel = fg[fg.gene.isin(['Cisplatin', 'Pemetrexed', 'Cisplatin-Pemetrexed'])
             & fg.comparison.str.contains('patient configuration|BAP1|CDKN2A|NF2 mutated') & fg.note.eq('')]
    print('\nFunGeST platinum/pemetrexed response by genotype:')
    print(sel[['gene', 'comparison', 'stratum', 'n_alt', 'n_wt', 'diff', 'cohen_d', 'd_lo', 'd_hi', 'mwu_p']].to_string(index=False))

    q1d = pd.DataFrame(rows)
    q1d.to_csv(OUT + 'q1d_drug_sensitivity_by_genotype.tsv', sep='\t', index=False)
    print('\nQ1d contrasts with n>=5 in the altered arm:')
    print(q1d[q1d.note.eq('') & (q1d.n_alt >= 5)][
        ['gene', 'comparison', 'screen', 'n_alt', 'n_wt', 'diff', 'cohen_d', 'd_lo', 'd_hi', 'mwu_p']
    ].to_string(index=False))
    return q1d, av, fg, mx


# =========================================================== Q2  TEAD signature
def read_gz(path, **kw):
    with gzip.open(path, 'rt') as f:
        return pd.read_csv(f, **kw)


def to_symbol(df, kind, amap, e2s):
    idx = ([e2s.get(str(i).split('.')[0]) for i in df.index] if kind == 'ensg'
           else [amap.get(str(i), str(i)) for i in df.index])
    df = df.copy(); df.index = pd.Index(idx)
    df = df[pd.notna(df.index)]
    return df.apply(pd.to_numeric, errors='coerce').groupby(level=0).sum()


def logfc(mat, ctl, trt, pseudo=1.0, cpm=True, min_mean=1.0):
    m = mat[list(ctl) + list(trt)].apply(pd.to_numeric, errors='coerce').fillna(0.0)
    if cpm:
        m = m / m.sum() * 1e6
    keep = (m[list(ctl)].mean(axis=1) > min_mean) | (m[list(trt)].mean(axis=1) > min_mean)
    m = m[keep]
    return np.log2(m[list(trt)].mean(axis=1) + pseudo) - np.log2(m[list(ctl)].mean(axis=1) + pseudo)


def parse_series_matrix(path):
    md = {}
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('!Sample_'):
                k, _, rest = line.rstrip('\n').partition('\t')
                md.setdefault(k, []).append(next(_csv.reader([rest], delimiter='\t')))
    return md


def q2_signature():
    print('\n===== Q2  empirical TEAD-inhibition signature =====')
    amap, e2s, _ = alias_map()
    contrasts, meta = {}, []

    # --- GSE262853: K-975, four parental mesothelioma lines + two resistant derivatives
    d = read_gz(fetch('GSE262853_CountData.csv.gz'), index_col=0)
    d = to_symbol(d, 'ensg', amap, e2s)
    md = parse_series_matrix(fetch('GSE262853_series_matrix.txt.gz'))
    chars = md['!Sample_characteristics_ch1']
    line_c = [x.split(': ', 1)[1] for x in next(c for c in chars if str(c[0]).startswith('cell line:'))]
    treat_c = [x.split(': ', 1)[1] for x in next(c for c in chars if str(c[0]).startswith('treatment:'))]
    cols = [x.strip() for x in md['!Sample_description'][0]]
    smap = pd.DataFrame({'cell_line': line_c, 'treatment': treat_c, 'col': cols})
    smap.to_csv(OUT + 'q2_gse262853_sample_map.tsv', sep='\t', index=False)
    for line, g in smap.groupby('cell_line'):
        c = g.col[g.treatment == 'control'].tolist(); t = g.col[g.treatment == 'K-975'].tolist()
        key = 'GSE262853|K-975|' + line
        contrasts[key] = logfc(d, c, t)
        meta.append(dict(key=key, accession='GSE262853', compound='K-975', model=line, n_ctl=len(c), n_trt=len(t),
                         role='resistance-control' if line.endswith('-KR') else 'signature',
                         assay='RNA-seq counts', note='mesothelioma line, 1uM 48h'))

    # --- GSE215114: three TEAD inhibitors in NCI-H226 (FPKM)
    f = read_gz(fetch('GSE215114_fpkm_genename.txt.gz'), sep='\t', low_memory=False).set_index('gene_name')
    dmso = [f'DMSO_{i}' for i in (1, 2, 3)]
    for comp in ['TM2', 'K975', 'VT103']:
        t = [f'{comp}_{i}' for i in (1, 2, 3)]
        m = f[dmso + t].apply(pd.to_numeric, errors='coerce').groupby(level=0).sum()
        key = 'GSE215114|%s|NCI-H226' % comp
        contrasts[key] = logfc(m, dmso, t, cpm=False)
        meta.append(dict(key=key, accession='GSE215114', compound=comp, model='NCI-H226', n_ctl=3, n_trt=3,
                         role='signature', assay='FPKM', note='mesothelioma line, 1uM 24h'))

    # --- GSE222960: SWTX-143 in NCI-H226 and ACHN (hg19 symbols, raw counts)
    for fn, line, nt in [('GSE222960_H226_Counts.txt.gz', 'NCI-H226', 'mesothelioma line'),
                         ('GSE222960_ACHN_Counts.txt.gz', 'ACHN', 'NF2-null renal line')]:
        m = read_gz(fetch(fn), sep='\t', index_col=0, low_memory=False)
        m = to_symbol(m, 'symbol', amap, e2s)
        c = [x for x in m.columns if 'DMSO' in x]; t = [x for x in m.columns if 'SWTX' in x]
        key = 'GSE222960|SWTX-143|' + line
        contrasts[key] = logfc(m, c, t)
        meta.append(dict(key=key, accession='GSE222960', compound='SWTX-143', model=line, n_ctl=len(c), n_trt=len(t),
                         role='signature', assay='counts (hg19 symbols)', note=nt))

    # --- GSE305224: covalent pan-TEAD GNE-8025 + MAPK-inhibitor-only specificity controls
    md = parse_series_matrix(fetch('GSE305224_series_matrix.txt.gz'))
    chars = md['!Sample_characteristics_ch1']
    titles = md['!Sample_title'][0]
    desc = md['!Sample_description'][0]
    smap = pd.DataFrame({
        'title': titles,
        'cell_line': [x.split(': ', 1)[1] for x in next(c for c in chars if str(c[0]).startswith('cell line:'))],
        'treatment': [x.split(': ', 1)[1] for x in next(c for c in chars if str(c[0]).startswith('treatment:'))],
        'batch': [x.split(': ', 1)[1] for x in next(c for c in chars if str(c[0]).startswith('batch:'))],
        'sam': [re.search(r'SAM\d+', x).group(0) for x in desc],
        'lib': [int(re.search(r'LIB(\d+)', t).group(1)) for t in titles]})
    TEADI = {'G03498025': 'GNE-8025 (covalent pan-TEAD)'}
    MAPKI = {'G03427947': 'G03427947 (MAPK-pathway inhibitor)', 'G02925614': 'G02925614 (MAPK-pathway inhibitor)'}
    ALLC = list(TEADI) + list(MAPKI)
    # the arm is named inside the treatment string, not at its start; a combo names two compounds
    def arm(tx):
        hits = [c for c in ALLC if c in tx]
        if len(hits) == 1:
            return hits[0]
        return 'DMSO' if not hits else 'combo'
    smap['arm'] = [arm(t) for t in smap.treatment]
    smap = smap.sort_values(['batch', 'cell_line', 'arm', 'lib']).reset_index(drop=True)
    # titles repeat "Replicate 1..3" within a batch; contiguous LIB runs of 3 are one experimental block
    smap['block'] = smap.groupby(['batch', 'cell_line', 'arm']).cumcount() // 3
    smap.to_csv(OUT + 'q2_gse305224_sample_map.tsv', sep='\t', index=False)
    cnt = {b: read_gz(fetch(f'GSE305224_{b}_counts.tsv.gz'), sep='\t', index_col=0, low_memory=False)
           for b in ['NGS4277', 'NGS4406', 'NGS4463', 'NGS4967']}
    for (b, cell), g in smap.groupby(['batch', 'cell_line']):
        mat = cnt[b]
        for cid, cname in {**TEADI, **MAPKI}.items():
            ct = g[g.arm == 'DMSO']; tr = g[g.arm == cid]
            if tr.empty:
                continue
            # average the block-level log2FC, so DMSO and treated are paired inside a block
            per_block, nc, nt = [], 0, 0
            for blk in sorted(set(ct.block) & set(tr.block)):
                cc = [s for s in ct.sam[ct.block == blk] if s in mat.columns]
                tt = [s for s in tr.sam[tr.block == blk] if s in mat.columns]
                if len(cc) < 3 or len(tt) < 3:
                    continue
                m = to_symbol(mat[cc + tt], 'ensg', amap, e2s)
                per_block.append(logfc(m, cc, tt)); nc += len(cc); nt += len(tt)
            if not per_block:
                continue
            key = 'GSE305224|%s|%s' % (cname.split(' (')[0], cell)
            contrasts[key] = pd.concat(per_block, axis=1).mean(axis=1)
            meta.append(dict(key=key, accession='GSE305224', compound=cname, model=cell,
                             n_ctl=nc, n_trt=nt,
                             role='signature' if cid in TEADI else 'specificity-control',
                             assay='RNA-seq counts', note='batch %s, 1uM 48h, %d paired blocks' % (b, len(per_block))))

    # --- GSE269899: VT107 in NCI-H226 and NCI-H2052 (+sgNF1); hg19 symbols
    h226 = read_gz(fetch('GSE269899_H226_TEADivDMSO.txt.gz'), sep='\t', low_memory=False).set_index('Probe')
    c = [x for x in h226.columns if re.search(r'DMSO', x)]
    t = [x for x in h226.columns if re.search(r'TEAD', x)]
    m = to_symbol(h226[c + t], 'symbol', amap, e2s)
    contrasts['GSE269899|VT107|NCI-H226'] = logfc(m, c, t)
    meta.append(dict(key='GSE269899|VT107|NCI-H226', accession='GSE269899', compound='VT107', model='NCI-H226',
                     n_ctl=len(c), n_trt=len(t), role='signature', assay='counts (hg19 symbols)', note='1uM 24h'))
    h52 = read_gz(fetch('GSE269899_H2052_sgNF1_TEADi_RNAseq.tsv.gz'), sep='\t', low_memory=False).set_index('Probe')
    for ctag, ttag, name in [(r'H2052-DMSO', r'H2052-TEADi', 'NCI-H2052'),
                             (r'NF1-DMSO|NF1-Veh', r'NF1-TEADi', 'NCI-H2052 sgNF1')]:
        c = [x for x in h52.columns if re.search(ctag, x)]
        t = [x for x in h52.columns if re.search(ttag, x)]
        if len(c) < 2 or len(t) < 2:
            continue
        m = to_symbol(h52[c + t], 'symbol', amap, e2s)
        key = 'GSE269899|VT107|' + name
        contrasts[key] = logfc(m, c, t)
        meta.append(dict(key=key, accession='GSE269899', compound='VT107', model=name, n_ctl=len(c), n_trt=len(t),
                         role='signature', assay='counts (hg19 symbols)', note='1uM 24h'))

    MD = pd.DataFrame(meta)
    MD.to_csv(OUT + 'q2_datasets_used.tsv', sep='\t', index=False)
    print(MD[['accession', 'compound', 'model', 'n_ctl', 'n_trt', 'role']].to_string(index=False))

    L = pd.DataFrame(contrasts)
    L.to_csv(OUT + 'q2_per_contrast_log2fc.tsv.gz', sep='\t', compression='gzip')
    ctrl_keys = MD.key[MD.role == 'specificity-control'].tolist()
    res_keys = MD.key[MD.role == 'resistance-control'].tolist()
    indep = MD[MD.role == 'signature'].groupby(['accession', 'model']).key.apply(list)
    unit = pd.DataFrame({f'{a}|{m}': L[ks].mean(axis=1) for (a, m), ks in indep.items()})
    nU = unit.shape[1]
    print('\nindependent study x model units contributing to the signature: %d' % nU)

    present = unit.notna().sum(axis=1)
    ctrl = L[ctrl_keys].mean(axis=1) if ctrl_keys else pd.Series(0.0, index=L.index)
    sigdf = pd.DataFrame({
        'n_units_tested': present,
        'n_units_down_gt0.5': (unit < -0.5).sum(axis=1),
        'n_units_up_gt0.5': (unit > 0.5).sum(axis=1),
        'mean_log2FC': unit.mean(axis=1).round(3),
        'median_log2FC': unit.median(axis=1).round(3),
        'mapki_control_log2FC': ctrl.reindex(unit.index).round(3)})
    sigdf = sigdf[sigdf.n_units_tested >= nU - 1]
    sigdf['n_units_down_gt0.25'] = (unit < -0.25).sum(axis=1).reindex(sigdf.index)
    thr = max(5, int(np.ceil(0.7 * nU)))
    notctrl = sigdf.mapki_control_log2FC > -0.3
    sigdf['in_down_signature'] = (sigdf['n_units_down_gt0.5'] >= thr) & notctrl
    sigdf['in_down_broad'] = (sigdf['n_units_down_gt0.25'] >= thr) & (sigdf.mean_log2FC < -0.3) & notctrl
    sigdf['in_up_signature'] = (sigdf['n_units_up_gt0.5'] >= thr) & (sigdf.mapki_control_log2FC < 0.3)
    panel = set(pd.read_csv('references/caris-panel/caris_720_genes.txt', header=None)[0].astype(str))
    sigdf['on_caris_panel'] = sigdf.index.isin(panel)
    sigdf.sort_values('mean_log2FC').to_csv(OUT + 'q2_tead_signature.tsv', sep='\t')
    print('units=%d; core rule = down >0.5 log2 in >=%d units AND not down under the MAPK-inhibitor control' % (nU, thr))
    print('core down n=%d (%d off-panel) | broad down n=%d (%d off-panel) | up n=%d'
          % (int(sigdf.in_down_signature.sum()), int((sigdf.in_down_signature & ~sigdf.on_caris_panel).sum()),
             int(sigdf.in_down_broad.sum()), int((sigdf.in_down_broad & ~sigdf.on_caris_panel).sum()),
             int(sigdf.in_up_signature.sum())))
    print('strongest down:', ', '.join(sigdf[sigdf.in_down_broad].sort_values('mean_log2FC').index[:30]))

    # --- baseline sensitive vs insensitive (GSE262853 control arms only) -- hypothesis-grade
    cpm = np.log2(d / d.sum() * 1e6 + 1)
    SENS = ['MSTO-211H', 'NCI-H2052']
    INS = ['ACC-MESO-1', 'Y-MESO-27']
    sm = pd.read_csv(OUT + 'q2_gse262853_sample_map.tsv', sep='\t')
    sens = sm.col[(sm.cell_line.isin(SENS)) & (sm.treatment == 'control')].tolist()
    ins = sm.col[(sm.cell_line.isin(INS)) & (sm.treatment == 'control')].tolist()
    X = cpm.loc[cpm[sens + ins].mean(axis=1) > 1]
    t = ttest_ind(X[sens], X[ins], axis=1)
    base = pd.DataFrame({'mean_sensitive': X[sens].mean(axis=1).round(3),
                         'mean_insensitive': X[ins].mean(axis=1).round(3),
                         'log2_diff': (X[sens].mean(axis=1) - X[ins].mean(axis=1)).round(3),
                         't': np.round(t.statistic, 2), 'p_nominal': t.pvalue}, index=X.index)
    base['on_caris_panel'] = base.index.isin(panel)
    base.sort_values('log2_diff').to_csv(OUT + 'q2_baseline_sensitivity_genes.tsv.gz', sep='\t', compression='gzip')
    up_s = base[(base.log2_diff > 1.5) & (base.p_nominal < 0.01) & ~base.on_caris_panel].index.tolist()
    dn_s = base[(base.log2_diff < -1.5) & (base.p_nominal < 0.01) & ~base.on_caris_panel].index.tolist()
    print('baseline sensitivity contrast: %s vs %s, 2 LINES per arm (%d vs %d samples) -> %d up, %d down'
          % ('+'.join(SENS), '+'.join(INS), len(sens), len(ins), len(up_s), len(dn_s)))
    pd.DataFrame({'gene': up_s + dn_s,
                  'direction': ['higher_in_sensitive'] * len(up_s) + ['higher_in_insensitive'] * len(dn_s)}
                 ).to_csv(OUT + 'q2_baseline_sensitivity_signature.tsv', sep='\t', index=False)

    # MYC: the paper's stated resistance mechanism, checked in the deposited data
    mrow = []
    for line, g in sm.groupby('cell_line'):
        c = g.col[g.treatment == 'control'].tolist(); t_ = g.col[g.treatment == 'K-975'].tolist()
        for gene in [x for x in ['MYC', 'MYCN', 'MYCL'] if x in cpm.index]:
            mrow.append({'line': line, 'gene': gene, 'ctl_log2CPM': round(cpm.loc[gene, c].mean(), 2),
                         'K975_log2CPM': round(cpm.loc[gene, t_].mean(), 2),
                         'log2FC': round(cpm.loc[gene, t_].mean() - cpm.loc[gene, c].mean(), 2)})
    pd.DataFrame(mrow).to_csv(OUT + 'q2_gse262853_myc_check.tsv', sep='\t', index=False)

    # line-identity QC (this is what flagged the KR labelling problem)
    ctl_cols = sm.col[sm.treatment == 'control'].tolist()
    names = [f'{l}_{i}' for l, i in zip(sm.cell_line[sm.treatment == 'control'],
                                        sm.groupby('cell_line').cumcount()[sm.treatment == 'control'])]
    Xq = cpm[ctl_cols]; Xq = Xq[Xq.mean(axis=1) > 1]
    pd.DataFrame(np.corrcoef(Xq.T.values).round(3), names, names).to_csv(
        OUT + 'q2_gse262853_line_identity_corr.tsv', sep='\t')

    # --- PRMT5-inhibitor model datasets, for completeness (on-target PRMT5 signature)
    try:
        p1 = read_gz(fetch('GSE240145_expression_read_counts.csv.gz'), low_memory=False)
        p1 = p1.set_index('Gene_name').drop(columns=['Gene_stable_ID'], errors='ignore')
        c = [x for x in p1.columns if 'DMSO' in x]; t = [x for x in p1.columns if 'MRTX1719' in x]
        s1 = logfc(p1.groupby(level=0).sum(), c, t)
        p2 = read_gz(fetch('GSE273376_count_matrix.csv.gz'), index_col=0, low_memory=False)
        p2 = p2.groupby(level=0).sum()
        cd = read_gz(fetch('GSE273376_colData.csv.gz'))
        cd['sample_name'] = cd.sample_name.astype(str)
        rows2 = {}
        for cl, g in cd.groupby('cell_line'):
            c = [x for x in g.sample_name[g.treatment.str.contains('vehicle', case=False)] if x in p2.columns]
            t = [x for x in g.sample_name[~g.treatment.str.contains('vehicle', case=False)] if x in p2.columns]
            if len(c) >= 2 and len(t) >= 2:
                rows2['GSE273376|AM-9747|' + cl] = logfc(p2, c, t)
        P5 = pd.DataFrame({'GSE240145|MRTX1719|LU99': s1, **rows2})
        P5['n_down_gt0.5'] = (P5 < -0.5).sum(axis=1)
        P5.sort_values('n_down_gt0.5', ascending=False).to_csv(OUT + 'q2_prmt5i_model_log2fc.tsv.gz',
                                                              sep='\t', compression='gzip')
        print('PRMT5-inhibitor model contrasts: %s' % ', '.join(c for c in P5.columns if c != 'n_down_gt0.5'))
    except Exception as e:
        print('  PRMT5-inhibitor datasets skipped:', e)

    return sigdf, unit, MD, L


# =========================================================== Q2b  score the cohorts
def q2_score(sigdf):
    print('\n===== Q2b  scoring the patient and the mesothelioma cohorts =====')
    R = 'references/'
    h = pd.read_csv(R + 'hgnc_complete_set.txt', sep='\t', low_memory=False).dropna(subset=['ensembl_gene_id'])
    e2s = dict(zip(h.ensembl_gene_id, h.symbol))
    T = pd.read_csv(R + 'tcga-umap/reference_log2tpm1.tsv.gz', sep='\t', index_col=0)
    sel = pd.read_csv(R + 'tcga-umap/sample_selection.tsv', sep='\t').set_index('th_dataset_id')
    T = T.loc[sel.index[sel.project.eq('TCGA-MESO')]]
    tc = pd.read_csv(R + 'TCGA_MESO_clinical.tsv', sep='\t').set_index('sampleID').histological_type.reindex(T.index)
    tlab = tc.map({'Epithelioid mesothelioma': 'Epithelioid', 'Biphasic mesothelioma': 'Biphasic',
                   'Sarcomatoid mesothelioma': 'Sarcomatoid'}).fillna('Not specified')
    mat = pd.concat([pd.read_csv(R + f'MESOMICS_gene_FPKM_matrix_{x}.csv', index_col=0)
                     for x in ['1_50', '51_100', '101_129']], axis=1)
    mat.columns = mat.columns.str.replace('FPKM.', '', regex=False)
    clin = pd.read_excel(R + 'MESOMICS_TableS2-3_SamplesOverview.xlsx', header=2).set_index('Sample')
    ids = [v for v in clin.index if v in mat and v != 'MESO_054_T']

    def tosym(df):
        df = df.copy(); df['s'] = [e2s.get(g.split('.')[0]) for g in df.index]
        return df.dropna(subset=['s']).groupby('s').sum()
    M = np.log2(tosym(mat[ids].div(mat[ids].sum(0), axis=1) * 1e6).T + 1)
    mlab = clin.loc[ids, 'Type'].map({'MME': 'Epithelioid', 'MMB': 'Biphasic', 'MMS': 'Sarcomatoid'})
    G = np.log2(tosym(pd.read_csv(R + 'meso-extra/GSE327166_bulkRNA_TPM_matrix.tsv.gz', sep='\t', index_col=0)).T + 1)
    gm = pd.read_csv(R + 'meso-extra/GSE327166_bulkRNA_sample_metadata.tsv.gz', sep='\t').set_index('dbgap_id').reindex(G.index)
    keep = gm.index[gm.case_diagnosis.str.startswith('Mesothelioma', na=False)
                    & gm.prox_slide_histology.isin(['Epithelioid', 'Biphasic', 'Sarcomatoid'])]
    G = G.loc[keep]; glab = gm.loc[keep, 'prox_slide_histology']

    pat = pd.read_csv('results/requant/salmon_gencode_v23_gene_tpm.tsv', sep='\t', index_col=0).iloc[:, 0]
    pat = pat.groupby(level=0).sum()
    panel = set(pd.read_csv('references/caris-panel/caris_720_genes.txt', header=None)[0].astype(str))
    shared = set(M.columns) & set(T.columns) & set(G.columns) & set(pat.index)
    g = sorted(shared - panel)
    print('shared genes %d; Caris panel genes removed %d; off-panel genes used %d'
          % (len(shared), len(shared & panel), len(g)))

    rk = lambda A: rankdata(A, axis=1) / A.shape[1]
    C = {'TCGA MESO': (pd.DataFrame(rk(T[g].values), T.index, g), tlab),
         'MESOMICS': (pd.DataFrame(rk(M[g].values), M.index, g), mlab),
         'GSE327166': (pd.DataFrame(rk(G[g].values), G.index, g), glab)}
    P = pd.Series(rk(np.log2(pat[g].values + 1)[None])[0], g)

    sets = {'TEADi_down core (YAP-TEAD transcriptional output)': [x for x in sigdf.index[sigdf.in_down_signature] if x in g],
            'TEADi_down broad (YAP-TEAD transcriptional output)': [x for x in sigdf.index[sigdf.in_down_broad] if x in g]}
    upg = [x for x in sigdf.index[sigdf.in_up_signature] if x in g]
    if len(upg) >= 10:
        sets['TEADi_up'] = upg
    bs = pd.read_csv(OUT + 'q2_baseline_sensitivity_signature.tsv', sep='\t')
    hs = [x for x in bs.gene[bs.direction == 'higher_in_sensitive'] if x in g]
    hi = [x for x in bs.gene[bs.direction == 'higher_in_insensitive'] if x in g]
    if len(hs) >= 10 and len(hi) >= 10:
        sets['baseline_K975-sensitive minus insensitive (2 vs 2 lines, hypothesis-grade)'] = (hs, hi)

    rows, scores, sc_cache = [], {}, {}
    for name, sg in sets.items():
        if isinstance(sg, tuple):
            a, b = sg
            sc = {k: v[0][a].mean(axis=1) - v[0][b].mean(axis=1) for k, v in C.items()}
            ps = float(P[a].mean() - P[b].mean()); ng = '%d up / %d down' % (len(a), len(b))
        else:
            sc = {k: v[0][sg].mean(axis=1) for k, v in C.items()}
            ps = float(P[sg].mean()); ng = str(len(sg))
        scores[name] = (sc, ps)
        for k in C:
            sc_cache[(name, k)] = sc[k]
        for k, (Xr, lab) in C.items():
            for s in ['Epithelioid', 'Biphasic', 'Sarcomatoid', 'ALL']:
                v = sc[k] if s == 'ALL' else sc[k][lab == s]
                if len(v) == 0:
                    continue
                rows.append({'signature': name, 'n_genes': ng, 'cohort': k, 'histology': s, 'n': len(v),
                             'cohort_median': round(float(np.median(v)), 4), 'patient_score': round(ps, 4),
                             'patient_percentile': round(100 * float((v < ps).mean()), 1)})
    q2s = pd.DataFrame(rows)
    q2s.to_csv(OUT + 'q2_cohort_scores.tsv', sep='\t', index=False)
    print(q2s.to_string(index=False))

    # ---- null test: is a high patient percentile specific to this gene set, or does any gene set
    #      of the same size put this capture-assay sample at the top?
    nulls = []
    for name, sg in sets.items():
        if isinstance(sg, tuple):
            continue
        k_ = len(sg)
        for ck, (Xr, lab) in C.items():
            obs = 100 * float((sc_cache[(name, ck)] < scores[name][1]).mean())
            draws = []
            for _ in range(500):
                pick = list(RNG.choice(g, k_, replace=False))
                v = Xr[pick].mean(axis=1)
                draws.append(100 * float((v < P[pick].mean()).mean()))
            draws = np.array(draws)
            nulls.append({'signature': name, 'n_genes': k_, 'cohort': ck, 'patient_percentile_observed': round(obs, 1),
                          'random_sets_median_percentile': round(float(np.median(draws)), 1),
                          'random_sets_p95_percentile': round(float(np.percentile(draws, 95)), 1),
                          'frac_random_sets_at_or_above_observed': round(float((draws >= obs).mean()), 3)})
    nl = pd.DataFrame(nulls)
    nl.to_csv(OUT + 'q2_signature_null_test.tsv', sep='\t', index=False)
    print('\nNull test — random off-panel gene sets of the same size:')
    print(nl.to_string(index=False))
    return q2s, scores, C, sets


# =========================================================== figures
def figures(D, sigdf, unit, MD, q2s, scores, C, sets, fg, mx):
    ce, meso, tab, ov = D['ce'], D['meso'], D['tab'], D['ov']
    mtap_del, q1a, q1b = D['mtap_del'], D['q1a'], D['q1b']

    # Fig 1 -- PRMT5 axis by MTAP status
    fig, axs = plt.subplots(1, 4, figsize=(15, 5.4), sharey=True)
    for ax, g in zip(axs, ['PRMT5', 'WDR77', 'MAT2A', 'RIOK1']):
        data, labs, cols = [], [], []
        for lab, mask, col in [('MTAP del\npan-cancer', mtap_del, '#c0392b'),
                               ('MTAP intact\npan-cancer', ~mtap_del, '#8fa8bf'),
                               ('MTAP del\nmeso', mtap_del & meso, '#7b1f14'),
                               ('MTAP intact\nmeso', (~mtap_del) & meso, '#39597a')]:
            v = ce.loc[mask[mask].index, g].dropna()
            data.append(v.values); labs.append('%s\nn=%d' % (lab, len(v))); cols.append(col)
        bp = ax.boxplot(data, patch_artist=True, widths=.6, showfliers=False)
        for p, c in zip(bp['boxes'], cols):
            p.set_facecolor(c); p.set_alpha(.75)
        for m in bp['medians']:
            m.set_color('k')
        for i, v in enumerate(data, 1):
            if len(v) <= 25:
                ax.scatter(np.full(len(v), i) + RNG.uniform(-.17, .17, len(v)), v, s=15, c='k', alpha=.75, zorder=3)
        ax.set_xticklabels(labs, fontsize=7.5)
        ax.axhline(0, color='#999', lw=.8); ax.axhline(-1, color='#999', lw=.8, ls=':')
        r = q1a[(q1a.gene == g) & q1a.comparison.str.startswith('MTAP') & (q1a.stratum == 'pan-cancer')].iloc[0]
        ax.set_title('%s\npan-cancer d=%+.2f [%.2f, %.2f]' % (g, r.cohen_d, r.d_lo, r.d_hi), fontsize=10)
    axs[0].set_ylabel('CRISPR gene effect (Chronos)\nmore negative = stronger dependency')
    fig.suptitle('Q1a  PRMT5-axis dependency by MTAP deep deletion — DepMap 24Q4 Public, %d CRISPR-screened lines' % len(ov), fontsize=12)
    fig.text(.5, .005, 'Cell-line dependency is not patient response. Dotted line at −1 marks the common-essential reference level.',
             ha='center', fontsize=8.5, color='#555')
    fig.tight_layout(rect=(0, .035, 1, .94)); fig.savefig(OUT + 'fig1_prmt5_axis_by_mtap.png', dpi=160); plt.close(fig)

    # Fig 2 -- forest plot by genotype
    show_g = ['YAP1', 'WWTR1', 'YAP1_or_WWTR1_min', 'TEAD1']
    show_c = ['NF2 loss (LoF or deletion)', 'LATS1 or LATS2 loss',
              'LATS1/2 loss AND NF2 intact  [patient configuration]',
              'LATS1/2 any-alteration AND NF2 intact', 'NF2 loss AND LATS1/2 loss', 'BAP1 loss (LoF or deletion)']
    fig, axs = plt.subplots(1, len(show_g), figsize=(16.5, 5.8), sharey=True)
    for ax, g in zip(axs, show_g):
        s = q1b[(q1b.gene == g) & (q1b.stratum == 'pan-cancer')].set_index('comparison').reindex(show_c)
        y = np.arange(len(show_c))[::-1]
        ok = s.cohen_d.notna().values
        ax.errorbar(s.cohen_d[ok], y[ok],
                    xerr=[(s.cohen_d - s.d_lo)[ok].values, (s.d_hi - s.cohen_d)[ok].values],
                    fmt='o', color='#1f4e79', ecolor='#1f4e79', capsize=3, ms=7)
        ax.axvline(0, color='#c0392b', lw=1.2)
        ax.set_yticks(y)
        ax.set_yticklabels(['%s\n(n=%d)' % (c.split('  [')[0], int(s.loc[c, 'n_alt'])) for c in show_c], fontsize=8)
        ax.set_title(g, fontsize=11); ax.set_xlabel("Cohen's d (altered − wild type)")
        ax.grid(axis='x', alpha=.25)
    fig.suptitle('Q1b  Hippo-effector dependency by genotype — negative d means the altered lines are more dependent', fontsize=12)
    fig.text(.5, .005, 'NF2 loss raises YAP/TAZ/TEAD1 dependency. The patient configuration (LATS1/2 altered with NF2 intact) does not. '
             '95% CI from 4,000 bootstrap resamples.', ha='center', fontsize=8.5, color='#555')
    fig.tight_layout(rect=(0, .04, 1, .94)); fig.savefig(OUT + 'fig2_hippo_dependency_by_genotype.png', dpi=160); plt.close(fig)

    # Fig 3 -- mesothelioma line heatmap
    t = tab.copy()
    deps = ['dep_PRMT5', 'dep_WDR77', 'dep_MAT2A', 'dep_RIOK1', 'dep_YAP1', 'dep_WWTR1', 'dep_TEAD1', 'dep_TEAD3']
    fig, axs = plt.subplots(1, 2, figsize=(15, 7.8), gridspec_kw={'width_ratios': [1.0, 1.7], 'wspace': .3})
    gf = t[['f_BAP1_loss', 'f_9p21_del', 'f_LATS_alt', 'f_NF2_intact']]
    axs[0].imshow(gf.values, aspect='auto', cmap='Blues', vmin=0, vmax=1.4)
    axs[0].set_xticks(range(4))
    axs[0].set_xticklabels(['BAP1 loss', '9p21 deletion\n(MTAP+CDKN2A)', 'LATS1/2 altered', 'NF2 intact'],
                           fontsize=8, rotation=30, ha='right')
    axs[0].set_yticks(range(len(t)))
    axs[0].set_yticklabels(['%s  (%s)' % (a, b[:4]) for a, b in zip(t.line, t.histology)], fontsize=8)
    for i in range(len(t)):
        for j in range(4):
            axs[0].text(j, i, int(gf.values[i, j]), ha='center', va='center', fontsize=7,
                        color='w' if gf.values[i, j] else '#333')
    axs[0].set_title('Patient DNA features present\n(score = row sum, maximum 4)', fontsize=10)
    V = t[deps].values.astype(float)
    im = axs[1].imshow(V, aspect='auto', cmap='RdBu', norm=TwoSlopeNorm(vcenter=-1.0, vmin=-2.4, vmax=0.4))
    axs[1].set_xticks(range(len(deps)))
    axs[1].set_xticklabels([x[4:] for x in deps], fontsize=9, rotation=45, ha='right')
    axs[1].set_yticks([]); axs[1].set_title('CRISPR gene effect (blue = stronger dependency)', fontsize=10)
    for i in range(V.shape[0]):
        for j in range(V.shape[1]):
            if np.isfinite(V[i, j]):
                axs[1].text(j, i, '%.1f' % V[i, j], ha='center', va='center', fontsize=6.5, color='#222')
    plt.colorbar(im, ax=axs[1], fraction=.03, label='gene effect')
    fig.suptitle('Q1c  The %d DepMap mesothelioma lines with CRISPR screens, ordered by resemblance to the patient DNA configuration' % len(t), fontsize=11.5)
    fig.text(.5, .01, 'No mesothelioma line carries all four features. Matching four DNA features is not matching the biology, and dependency is not drug response.',
             ha='center', fontsize=8.5, color='#555')
    fig.tight_layout(rect=(0, .035, 1, .94)); fig.savefig(OUT + 'fig3_mesothelioma_lines.png', dpi=160); plt.close(fig)

    # Fig 4 -- signature derivation
    dn = sigdf.index[sigdf.in_down_broad]
    LL = pd.read_csv(OUT + 'q2_per_contrast_log2fc.tsv.gz', sep='\t', index_col=0)
    fig, axs = plt.subplots(1, 3, figsize=(17, 5.8))
    ax = axs[0]
    vals = [unit.loc[dn, c].dropna().values for c in unit.columns]
    bp = ax.boxplot(vals, patch_artist=True, showfliers=False, widths=.6)
    for p in bp['boxes']:
        p.set_facecolor('#1f4e79'); p.set_alpha(.7)
    ax.set_xticklabels([c.replace('|', '\n') for c in unit.columns], fontsize=7, rotation=90)
    ax.axhline(0, color='#c0392b'); ax.set_ylabel('log2 fold change (treated / control)')
    ax.set_title('A. The %d signature genes across the\n%d independent study × model units' % (len(dn), unit.shape[1]), fontsize=10)
    ax = axs[1]
    ck = MD.key[MD.role == 'specificity-control'].tolist()
    rk_ = MD.key[MD.role == 'resistance-control'].tolist()
    series = [('TEAD inhibitors\n(signature units)', unit.loc[dn].mean(axis=1).dropna(), '#1f4e79')]
    if ck:
        series.append(('MAPK-pathway inhibitor\nalone, same study', LL.loc[LL.index.intersection(dn), ck].mean(axis=1).dropna(), '#e6a117'))
    if rk_:
        series.append(('K-975 in K-975-resistant\nderivatives', LL.loc[LL.index.intersection(dn), rk_].mean(axis=1).dropna(), '#7f8c8d'))
    bp = ax.boxplot([s[1].values for s in series], patch_artist=True, showfliers=False, widths=.55)
    for p, s in zip(bp['boxes'], series):
        p.set_facecolor(s[2]); p.set_alpha(.78)
    ax.set_xticklabels(['%s\nn=%d' % (s[0], len(s[1])) for s in series], fontsize=8)
    ax.axhline(0, color='#c0392b'); ax.set_ylabel('log2 fold change of the signature genes')
    ax.set_title('B. Specificity: the same genes under a non-TEAD\ndrug, and in resistant cells', fontsize=10)
    ax = axs[2]
    top = sigdf[sigdf.in_down_broad].sort_values('mean_log2FC').head(28)
    y = np.arange(len(top))[::-1]
    ax.barh(y, top.mean_log2FC.values, color=['#7b1f14' if p else '#1f4e79' for p in top.on_caris_panel])
    ax.set_yticks(y); ax.set_yticklabels(top.index, fontsize=7.5)
    ax.set_xlabel('mean log2 fold change'); ax.axvline(0, color='k', lw=.8)
    ax.set_title('C. Strongest down-regulated genes\n(red = on the Caris panel, excluded from scoring)', fontsize=10)
    fig.suptitle('Q2  Empirical on-target TEAD-inhibition signature, derived from public model data only', fontsize=12)
    fig.tight_layout(rect=(0, .01, 1, .94)); fig.savefig(OUT + 'fig4_tead_signature.png', dpi=160); plt.close(fig)

    # Fig 5 -- cohort scores
    name = [k for k in scores if k.startswith('TEADi_down broad')][0]
    sc, ps = scores[name]
    col = {'Epithelioid': '#2a78b5', 'Biphasic': '#e6a117', 'Sarcomatoid': '#c0392b'}
    fig, ax = plt.subplots(figsize=(11.5, 6.2))
    x = 0; ticks = []; centers = []
    for k, (Xr, lab) in C.items():
        start = x
        for s in ['Epithelioid', 'Biphasic', 'Sarcomatoid']:
            v = sc[k][lab == s].values
            pc = q2s[(q2s.signature == name) & (q2s.cohort == k) & (q2s.histology == s)].patient_percentile
            if len(v):
                ax.scatter(x + RNG.uniform(-.25, .25, len(v)), v, s=19, c=col[s], alpha=.85, edgecolor='none')
                ax.hlines(np.median(v), x - .32, x + .32, color='k', lw=1.6)
            ticks.append((x, '%s\nn=%d\npct %.0f' % (s[:4], len(v), pc.iloc[0] if len(pc) else np.nan)))
            x += 1
        centers.append(((start + x - 1) / 2, k))
        x += .6
    ax.axhline(ps, color='#111', ls='--', lw=1.5)
    ax.text(ax.get_xlim()[1], ps, '  Patient', va='center', fontweight='bold')
    for cx, k in centers:
        ax.text(cx, ax.get_ylim()[1], k, ha='center', va='bottom', fontsize=10, fontweight='bold')
    ax.set_xticks([p for p, _ in ticks]); ax.set_xticklabels([l for _, l in ticks], fontsize=8)
    ax.set_ylabel('mean within-sample rank of the TEAD-inhibition down-signature\n(higher = more YAP/TEAD transcriptional output)')
    nsig = len(sets[name])
    ax.set_title('Q2b  Patient against public mesothelioma cohorts on the empirical TEAD-inhibition signature\n'
                 '(%d off-panel signature genes; Caris panel genes excluded)' % nsig, fontsize=11, pad=22)
    fig.text(.5, .01, '"pct" is the patient percentile inside that histology group. One metastatic specimen on a capture assay against pleural primaries on polyA / total-RNA assays.',
             ha='center', fontsize=8.5, color='#555')
    fig.tight_layout(rect=(0, .035, 1, 1)); fig.savefig(OUT + 'fig5_cohort_signature_scores.png', dpi=160); plt.close(fig)

    # Fig 6 -- the two published per-line panels
    fig, axs = plt.subplots(1, 3, figsize=(16, 5.4))
    ax = axs[0]
    hom = mx.MTAP_call.str.contains('HomDel|Null', case=False, na=False)
    a = pd.to_numeric(mx.AUC[hom], errors='coerce').dropna()
    b = pd.to_numeric(mx.AUC[~hom], errors='coerce').dropna()
    bp = ax.boxplot([a.values, b.values], patch_artist=True, showfliers=False, widths=.55)
    for p, c in zip(bp['boxes'], ['#c0392b', '#8fa8bf']):
        p.set_facecolor(c); p.set_alpha(.75)
    for i, v in enumerate([a, b], 1):
        ax.scatter(np.full(len(v), i) + RNG.uniform(-.18, .18, len(v)), v.values, s=14, c='k', alpha=.45, zorder=3)
    mm = mx[mx.mesothelioma]
    for _, r in mm.iterrows():
        xi = 1 if str(r.MTAP_call).upper().startswith(('HOMDEL', 'NULL')) else 2
        ax.scatter([xi], [r.AUC], s=110, marker='*', c='#f1c40f', edgecolor='k', zorder=5)
        ax.annotate(r.line, (xi, r.AUC), xytext=(8, 0), textcoords='offset points', fontsize=8, fontweight='bold')
    ax.set_xticklabels(['MTAP null\nn=%d' % len(a), 'MTAP intact\nn=%d' % len(b)])
    ax.set_ylabel('MRTX1719 area under the curve\n(lower = more growth inhibition)')
    ax.set_title('A. MRTX1719, the only published per-line panel for\nan MTA-cooperative PRMT5 inhibitor (111 lines)', fontsize=10)
    ax = axs[1]
    yk = [k for k in fg.comparison.unique() if True]
    sel = fg[(fg.gene == 'YAP_TAZ target score') & fg.note.eq('')].set_index('comparison')
    order = [c for c in ['NF2 mutated vs rest', 'LATS2 mutated vs rest',
                         'LATS2 mutated & NF2 wild type  [patient configuration] vs rest',
                         'NF2_Hippo_core altered vs rest', 'BAP1 mutated vs rest'] if c in sel.index]
    y = np.arange(len(order))[::-1]
    ax.errorbar(sel.loc[order, 'cohen_d'], y,
                xerr=[(sel.loc[order, 'cohen_d'] - sel.loc[order, 'd_lo']).values,
                      (sel.loc[order, 'd_hi'] - sel.loc[order, 'cohen_d']).values],
                fmt='o', color='#1f4e79', ecolor='#1f4e79', capsize=3, ms=7)
    ax.axvline(0, color='#c0392b')
    ax.set_yticks(y)
    ax.set_yticklabels(['%s\n(n=%d)' % (c.split(' vs rest')[0].split('  [')[0], int(sel.loc[c, 'n_alt'])) for c in order], fontsize=8)
    ax.set_xlabel("Cohen's d for the published YAP/TAZ target score")
    ax.set_title('B. 58 patient-derived mesothelioma lines (FunGeST):\nwhich genotypes actually raise YAP/TAZ output?', fontsize=10)
    ax.grid(axis='x', alpha=.25)
    ax = axs[2]
    sel2 = fg[(fg.stratum == 'FunGeST extension screen, AUC') & fg.note.eq('')
              & fg.comparison.str.startswith('BAP1')].set_index('gene')
    sel2 = sel2.sort_values('cohen_d')
    y = np.arange(len(sel2))[::-1]
    ax.barh(y, sel2.cohen_d.values, color=['#c0392b' if p < .05 else '#b8c4d0' for p in sel2.mwu_p])
    ax.set_yticks(y); ax.set_yticklabels(sel2.index, fontsize=7.5)
    ax.axvline(0, color='k', lw=.8)
    ax.set_xlabel("Cohen's d, BAP1-mutant vs wild type\n(positive = BAP1-mutant lines LESS sensitive)")
    ax.set_title('C. Same panel: drug response by BAP1 status\n(red = nominal p<0.05, uncorrected)', fontsize=10)
    fig.suptitle('Published per-line panels — the only mesothelioma-specific drug-response data that are open and joinable', fontsize=12)
    fig.text(.5, .01, 'Panel C is 21 drugs without multiplicity correction. No TEAD inhibitor and no MTA-cooperative PRMT5 inhibitor appears in any mesothelioma line panel.',
             ha='center', fontsize=8.5, color='#555')
    fig.tight_layout(rect=(0, .03, 1, .93)); fig.savefig(OUT + 'fig6_published_line_panels.png', dpi=160); plt.close(fig)
    print('\nfigures written to', OUT)


# =========================================================================== main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--spark', action='store_true', help='re-run the DGX download + extraction step')
    a = ap.parse_args()
    if a.spark:
        spark_step()
    missing = [f for f in ['crispr_gene_effect_24q4.tsv', 'cn_relative.tsv', 'mutations_genes_of_interest.tsv',
                           'crispr_gene_effect_26q3.tsv'] if not os.path.exists(DM + f)]
    if missing:
        sys.exit('missing DepMap extracts %s — rerun with --spark (see spark_step docstring)' % missing)

    D = q1_depmap()
    q1d, av, fg, mx = q1d_drugs(D)
    sigdf, unit, MD, L = q2_signature()
    q2s, scores, C, sets = q2_score(sigdf)
    figures(D, sigdf, unit, MD, q2s, scores, C, sets, fg, mx)

    if os.path.exists(DM + 'raw_checksums.json'):
        MANIFEST['_depmap_full_files_on_dgx'] = json.load(open(DM + 'raw_checksums.json'))
    MANIFEST['_notes'] = {
        'depmap_release_used': 'DepMap 24Q4 Public — figshare article 27993248, DOI 10.25452/figshare.plus.27993248.v1',
        'depmap_current_release': '26Q3 Public is the current portal release (forum.depmap.org announcement, '
                                 '5 Oct 2026). Of 26Q3, only the Chronos parameters are on figshare '
                                 '(article 35199892, gene_effect.csv) and that file is used here as a release '
                                 'robustness check. The 26Q3 portal download page sits behind a bot challenge '
                                 'which was not circumvented, so the matched 26Q3 omics were not obtained.',
        'prism': 'PRISM Repurposing Public 24Q2 — figshare article 25917643',
        'gdsc': 'GDSC release 8.5 — cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5',
        'heavy_step': 'The 3.4 GB DepMap pull and the per-gene extraction run on the DGX (spark); only the '
                      'compact extracts in references/preclinical/depmap-24q4/ are held locally.',
        'date': TODAY,
        'disclaimer': 'Public preclinical data only. Cell-line dependency and model transcriptomes are not '
                      'patient response. No treatment recommendation.'}
    json.dump(MANIFEST, open(OUT + 'manifest.json', 'w'), indent=1, sort_keys=True)
    print('manifest: %d downloaded files recorded in %smanifest.json'
          % (len([k for k in MANIFEST if not k.startswith('_')]), OUT))


if __name__ == '__main__':
    main()
