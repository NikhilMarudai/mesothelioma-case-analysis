"""Can samples of known behaviour be used to normalise the patient's capture RNA so that gene-set scores become readable?

0  same-vendor tumours of known type on the TCGA neighbour map (control for the patient's placement)
1  per-gene assay corrections learned from public paired and known-type cohorts
2  validation on held-out cohorts and on same-vendor samples of known type
3  patient scores, only if the validation rule passes
4  a within-sample score that needs no cohort, and whether it has any power
5  how many same-assay tumours a percentile needs

Rules are in results/assay-normalisation/protocol.txt, written before the first correction was computed. The patient chooses
nothing. Research support only; RNA pathway activity is not drug sensitivity.
    .venv/bin/python analysis/assay_normalisation.py            (network only if references/assay-normalisation is incomplete)
"""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import hashlib, io, json, time
sys.path.insert(0, str(Path(__file__).resolve().parent))
import outlier_decomposition as OD
import capture_robust_map as CR
import numpy as np, pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import rankdata, norm, spearmanr, pearsonr, mannwhitneyu, ttest_ind

ROOT, R, CC, SEED = OD.ROOT, OD.R, CR.CC, 41
D, O = R / 'assay-normalisation', ROOT / 'results/assay-normalisation'
NDRAW, HI, LO, NDIR = 5000, 95, 5, 10
GEO, CBIO, GDC = 'https://ftp.ncbi.nlm.nih.gov/geo/', 'https://www.cbioportal.org/api/', 'https://api.gdc.cancer.gov/'
FILES = {'GSE313117_clinical.csv.gz': GEO + 'series/GSE313nnn/GSE313117/suppl/GSE313117_deidentified_clinical_data_final.csv.gz',
         'GSE313117_tpm_exome_capture.csv.gz': GEO + 'series/GSE313nnn/GSE313117/suppl/GSE313117_tpm_exome_capture.csv.gz',
         'GSE313117_tpm_whole_transcriptome.csv.gz': GEO + 'series/GSE313nnn/GSE313117/suppl/GSE313117_tpm_whole_transcriptome.csv.gz',
         'GSE205154_TPM.txt.gz': GEO + 'series/GSE205nnn/GSE205154/suppl/GSE205154_Gene_Level_TPM_Estimates.txt.gz',
         'GSM8146597_caris_lung_TPM.csv.gz': GEO + 'samples/GSM8146nnn/GSM8146597/suppl/GSM8146597_DR-5399_TPM_Results.csv.gz'}
NOT_OBTAINED = [('NCI-MATCH arms (GDC)', '472 FFPE hybrid-selection RNA profiles, 3 of them labelled mesothelioma, one arm selected for NF2 loss', 'expression files are controlled access (dbGaP); not requested'),
                ('MET500 raw capture values', '372 paired tumours', 'open matrix was already adjusted by its authors to look like polyA; used only as a negative control elsewhere'),
                ('EGAS00001005255', 'FFPE on three capture kits with matched frozen RNA', 'controlled access'),
                ('SU2C 2019 bulk download', 'cBioPortal datahub folder returned 404 and the S3 mirror 403', 'obtained through the public cBioPortal API instead'),
                ('Any open mesothelioma on the Caris hybrid RNA assay', 'the ideal reference', 'none found'),
                ('Any open Caris hybrid-assay RNA beyond the pancreatic and rectal cases', 'same-assay reference', 'none found; the lung, thyroid and prostate Caris files are the older RNA-only assay')]
t0 = time.time(); INPUTS, S = [], {}
def track(p): INPUTS.append(Path(p)); return p
def save(df, n): df.to_csv(O / f'{n}.tsv', sep='\t', index=False, float_format='%.5g'); return df
def say(*a): print(f'[{time.time() - t0:5.0f}s]', *a, flush=True)


# ================================================================ stage 1: public files
def fetch():
    import requests
    D.mkdir(parents=True, exist_ok=True); mf = D / 'manifest.json'; man = json.loads(mf.read_text()) if mf.exists() else {}
    def note(n, u): b = (D / n).read_bytes(); man[n] = dict(url=u, bytes=len(b), sha256=hashlib.sha256(b).hexdigest(), retrieved_utc=pd.Timestamp(( D / n).stat().st_mtime, unit='s', tz='UTC').isoformat()); mf.write_text(json.dumps(man, indent=1))
    gz = dict(method='gzip', mtime=0)
    for n, u in FILES.items():
        if not (D / n).exists(): r = requests.get(u, timeout=300); r.raise_for_status(); (D / n).write_bytes(r.content)
        if n not in man: note(n, u)
    prof = 'prad_su2c_2019'
    if not all((D / f'{prof}_fpkm_{k}_paired.tsv.gz').exists() for k in ['capture', 'polya']):
        ids = {k: requests.get(CBIO + f'sample-lists/{prof}_{k}/sample-ids').json() for k in ['capture', 'polya']}; both = sorted(set(ids['capture']) & set(ids['polya']))
        h = pd.read_csv(R / 'hgnc_complete_set.txt', sep='\t', low_memory=False); e = h[h.locus_group.eq('protein-coding gene')].entrez_id.dropna().astype(int).tolist()
        for k in ids:
            rows = []
            for i in range(0, len(e), 400):
                r = requests.post(CBIO + f'molecular-profiles/{prof}_mrna_seq_fpkm_{k}/molecular-data/fetch', params=dict(projection='SUMMARY'), json=dict(entrezGeneIds=e[i:i + 400], sampleIds=both), timeout=300); r.raise_for_status(); rows += [(x['entrezGeneId'], x['sampleId'], x['value']) for x in r.json()]
            pd.DataFrame(rows, columns=['entrez', 's', 'v']).pivot(index='entrez', columns='s', values='v').to_csv(D / f'{prof}_fpkm_{k}_paired.tsv.gz', sep='\t', compression=gz)
    for k in ['capture', 'polya']:
        if f'{prof}_fpkm_{k}_paired.tsv.gz' not in man: note(f'{prof}_fpkm_{k}_paired.tsv.gz', CBIO + f'molecular-profiles/{prof}_mrna_seq_fpkm_{k}/molecular-data/fetch (samples run both ways, protein-coding genes)')
    st = 'meso_tcga_pan_can_atlas_2018'
    if not (D / 'tcga_meso_hippo_calls.tsv').exists():
        G = {'NF2': 4771, 'LATS1': 9113, 'LATS2': 26524, 'BAP1': 8314, 'MTAP': 4507}; inv = {v: k for k, v in G.items()}; body = dict(entrezGeneIds=list(G.values()), sampleListId=st + '_all'); post = lambda p, w: requests.post(CBIO + f'molecular-profiles/{st}_{p}/{w}/fetch', params=dict(projection='SUMMARY'), json=body).json()
        a = [dict(kind='mutation', sample=x['sampleId'], gene=inv[x['entrezGeneId']], value=x.get('proteinChange'), type=x['mutationType']) for x in post('mutations', 'mutations')] + [dict(kind='gistic', sample=x['sampleId'], gene=inv[x['entrezGeneId']], value=x['value'], type='') for x in post('gistic', 'molecular-data')]
        s = requests.get(CBIO + f'sample-lists/{st}_sequenced/sample-ids').json(); pd.concat([pd.DataFrame(a), pd.DataFrame(dict(kind='sequenced', sample=s, gene='', value='', type=''))]).to_csv(D / 'tcga_meso_hippo_calls.tsv', sep='\t', index=False)
    if 'tcga_meso_hippo_calls.tsv' not in man: note('tcga_meso_hippo_calls.tsv', CBIO + f'molecular-profiles/{st}_mutations and _gistic')
    if not (D / 'gdc_star_tpm.tsv.gz').exists():
        eq = lambda f, v: {'op': 'in', 'content': {'field': f, 'value': v}}; base = [eq('data_type', ['Gene Expression Quantification']), eq('analysis.workflow_type', ['STAR - Counts']), eq('access', ['open'])]
        fields = 'file_id,md5sum,file_size,cases.submitter_id,cases.project.project_id,cases.primary_site,cases.disease_type,cases.diagnoses.primary_diagnosis,cases.samples.sample_type,cases.samples.preservation_method,cases.samples.submitter_id'
        q = lambda c: requests.post(GDC + 'files', json=dict(filters={'op': 'and', 'content': base + c}, fields=fields, size=5000), timeout=120).json()['data']['hits']
        cases = sorted({x['cases'][0]['submitter_id'] for x in q([eq('cases.project.program.name', ['TCGA']), eq('cases.samples.preservation_method', ['FFPE'])])}); rows = []
        for grp, hh in [('TCGA_pair', q([eq('cases.submitter_id', cases)])), ('ER', q([eq('cases.project.project_id', ['EXCEPTIONAL_RESPONDERS-ER'])])), ('CMI', q([eq('cases.project.project_id', ['CMI-MBC', 'CMI-MPC', 'CMI-ASC'])]))]:
            for x in hh: c = x['cases'][0]; s = c['samples'][0]; rows.append(dict(group=grp, file_id=x['file_id'], md5=x['md5sum'], size=x['file_size'], case=c['submitter_id'], project=c['project']['project_id'], sample=s['submitter_id'], sample_type=s['sample_type'], preservation=s.get('preservation_method'), site=c.get('primary_site'), disease=c.get('disease_type'), diagnosis=(c.get('diagnoses') or [{}])[0].get('primary_diagnosis')))
        F = pd.DataFrame(rows).sort_values(['group', 'project', 'sample', 'file_id']); F = F[F.sample_type.str.contains('Primary|Metastatic|Recurrent', na=False)]; m = F.project == 'CMI-MBC'; F = pd.concat([F[~m], F[m].sample(60, random_state=SEED)])
        out, ids, ses = [], list(F.itertuples()), requests.Session()      # one polite connection; parallel requests were refused
        for i in ids:
            for a in range(5):
                try: b = ses.get(GDC + 'data/' + i.file_id, timeout=(10, 60)).content; assert hashlib.md5(b).hexdigest() == i.md5; break
                except Exception:
                    if a == 4: raise
                    time.sleep(5); ses = requests.Session()
            t = pd.read_csv(io.BytesIO(b), sep='\t', comment='#'); t = t[t.gene_id.str.startswith('ENSG')].set_index('gene_id'); out.append((i.file_id, t.tpm_unstranded, hashlib.sha256(b).hexdigest(), t.gene_name))
            if len(out) % 25 == 0: say('GDC files', len(out), 'of', len(ids))
        assert len(out) == len(ids)
        M = pd.DataFrame({i: s for i, s, _, _ in out}).astype('float32'); M.insert(0, 'gene_name', out[0][3]); M.to_csv(D / 'gdc_star_tpm.tsv.gz', sep='\t', compression=gz); F['sha256'] = F.file_id.map({i: h for i, _, h, _ in out}); F.to_csv(D / 'gdc_files.tsv', sep='\t', index=False)
    for n in ['gdc_star_tpm.tsv.gz', 'gdc_files.tsv']:
        if n not in man: note(n, GDC + 'data/<file_id>, tpm_unstranded; ids and hashes per source file in gdc_files.tsv')
    # gene table of the two same-vendor FASTQ sets, made on the Spark by run.sh with the flags used for the patient; see the note
    assert (D / 'same_vendor_salmon_v23.tsv.gz').exists(), 'run ~/data/open-patients/youngcrc-caris-primary/run.sh on spark, then aggregate quant.sf with tx2gene_v23.tsv'
    if 'same_vendor_salmon_v23.tsv.gz' not in man: note('same_vendor_salmon_v23.tsv.gz', 'youngcrc.com release 2026-10-07 m-raw-007/008 (rectal primary, Caris RNA) and github.com/popvax/yash (pancreatic, Caris RNA); Salmon 2.14.0, GENCODE v23')
    for n, u in [('caris_older_assay_salmon_v23.tsv.gz', 'SRA PRJNA692614 (thyroid, 9 runs) and PRJNA1163704 (prostate, 3 runs), Caris older RNA-only assay; Salmon, GENCODE v23, run on the Spark, see ~/data/open-patients/caris-refs-provenance'), ('PMC9975319_TableS3_expression.xlsx', 'https://pmc-oa-opendata.s3.amazonaws.com/PMC9975319.1/mmc4.xlsx (CC BY-NC-ND, local analysis only)'), ('PMC9975319_TableS4_phenotypes.xlsx', 'https://pmc-oa-opendata.s3.amazonaws.com/PMC9975319.1/mmc5.xlsx (CC BY-NC-ND, local analysis only)')]:
        assert (D / n).exists(), n
        if n not in man: note(n, u)


# ================================================================ stage 2: load everything on one gene set
def normal_score(v):
    """within-sample normal score; NaN genes (absent from a dataset) stay NaN"""
    out = np.full(v.shape, np.nan); ok = ~np.isnan(v).any(0) | ~np.isnan(v).all(0)
    m = ~np.isnan(v[0]); out[:, m] = norm.ppf((rankdata(v[:, m], axis=1) - .5) / m.sum()); return out


OLDN = 'Caris older assay: '                # RNA-only assay without the 720-gene boost; never used to estimate the hybrid assay's bias
THY = {'05_1': ['13448227'], '05_2': ['13448229'], '09_2': ['13448235'], '10': ['13448233', '13448234'], '11_1': ['13448224'], '11_2': ['13448222'], '12_1': ['13448218'], '12_2': ['13448220']}      # run 10 was sequenced on two lanes
PRO = {'primary': '30758321', 'brain neuroendocrine metastasis': '30758319', 'dural metastasis': '30758317'}
def load_nci(align, byens):
    """NCI mesothelioma cohort, PMC9975319 Tables S3 and S4: raw counts to length-normalised values"""
    rd = lambda n, k: (lambda x: x.iloc[k + 1:].set_axis([str(v).strip() for v in x.iloc[k]], axis=1))(pd.read_excel(track(D / n), header=None))
    c = rd('PMC9975319_TableS3_expression.xlsx', 3).set_index('Ensembl_gene_ID'); ph = rd('PMC9975319_TableS4_phenotypes.xlsx', 2).set_index('Patient_ID'); v = c.drop(columns='common_gene_name').astype(float); assert v.shape[1] == 100 and v.columns.is_unique
    y = align(v, byens, True); y = y / np.nansum(y, 1, keepdims=True) * 1e6; ph = ph.reindex(v.columns)[['Site of Disease', 'Histology', 'Prior treatment']].apply(lambda q: q.astype(object).where(q.notna(), 'not given').str.strip()); ph.columns = ['site', 'histology', 'prior_treatment']; return y, ph, (v, c.common_gene_name)


def load():
    meta, labels, genes, T, Pv, ts, N, ext, absent, pm, al, raw = OD.load(); del N
    INPUTS.extend(OD.INPUTS)
    h = pd.read_csv(R / 'hgnc_complete_set.txt', sep='\t', low_memory=False); prev = {}
    fl = pd.read_csv(track(ROOT / 'results/capture-robust-map/gene_filters.tsv.gz'), sep='\t').set_index('gene')
    sal = pd.read_csv(track(ROOT / 'results/requant/salmon_gencode_v23_gene_tpm.tsv'), sep='\t').set_index('sym').salmon_v23_TPM; sal = sal.groupby([al(g) for g in sal.index]).sum()
    sv = pd.read_csv(track(D / 'same_vendor_salmon_v23.tsv.gz'), sep='\t').set_index('sym'); sv = sv.groupby([al(g) for g in sv.index]).sum()
    gone = set(absent['MESOMICS (MESO)']) | set(absent['GSE327166 (MESO)']); ok = np.array([g in sal.index and g in sv.index and g in fl.index and g not in gone for g in genes])
    genes, T, Pv = genes[ok], T[:, ok], Pv[:, ok]; mids = {k: list(ext[k + ' (MESO)'].index) for k in ['MESOMICS', 'GSE327166']}; men = {k.split()[0]: v.loc[:, ok].to_numpy() for k, v in ext.items() if 'meningioma' in k}; ext = {k: v.loc[:, ok].to_numpy() for k, v in ext.items() if '(MESO)' in k}; gs = set(genes); fl = fl.loc[genes]
    for c in ['alias_symbol', 'prev_symbol']:
        for s, q in zip(h.symbol, h[c].fillna('')): prev.update({x: al(s) for x in q.split('|') if x})
    bysym = lambda s: al(s) if al(s) in gs else (prev[s] if prev.get(s) in gs else None)
    e2s = {e: al(s) for e, s in zip(h.ensembl_gene_id, h.symbol) if isinstance(e, str)}; byens = lambda e: e2s.get(str(e).split('.')[0]); n2s = {int(e): al(s) for e, s in zip(h.entrez_id, h.symbol) if e == e}; byentrez = lambda e: n2s.get(int(e))
    panel = np.isin(genes, [bysym(g) or g for g in track(R / 'caris-panel/caris_720_genes.txt').read_text().split()])
    robust = ~panel & ~(fl.histone | fl.mitochondrial | fl.short_exon_union | fl.silent_in_TCGA | fl.capture_shifted).to_numpy(bool)
    cov = OD.covariates(genes, pm, al); L = cov.exon_union.to_numpy()
    def align(df, mapper, counts=False):
        g = pd.Series([mapper(i) for i in df.index], index=df.index); v = df[g.notna().values].groupby(g.dropna().values).sum().reindex(genes).T.to_numpy(float)
        return v / np.where(np.isnan(L), np.nanmedian(L), L) if counts else v
    C, P = {}, {}                      # C: name -> values, TCGA type(s) of each sample, vendor group, kind;  P: paired partner values
    def add(n, v, typ, group, kind, ids, partner=None): C[n] = dict(v=v, type=np.array(typ, object), group=group, kind=kind, ids=np.array(ids, object)); P.update({n: partner} if partner is not None else {})
    rd = lambda n, **k: pd.read_csv(track(D / n), low_memory=False, **k)
    a, b = rd('GSE313117_tpm_exome_capture.csv.gz', index_col=0), rd('GSE313117_tpm_whole_transcriptome.csv.gz', index_col=0); k = [c.split('_')[1] for c in a]; b = b[[f'rnaseq_{i}' for i in k]]
    add('Tempus paired pancreas', align(a, bysym), ['PAAD'] * len(k), 'Tempus', 'capture', k, align(b, bysym))
    a, b = [rd(f'prad_su2c_2019_fpkm_{x}_paired.tsv.gz', sep='\t', index_col=0) for x in ['capture', 'polya']]; add('SU2C paired prostate', align(a, byentrez), ['PRAD'] * a.shape[1], 'SU2C', 'capture', a.columns, align(b[a.columns], byentrez))
    F = rd('gdc_files.tsv', sep='\t'); X = rd('gdc_star_tpm.tsv.gz', sep='\t', index_col=0).drop(columns='gene_name'); X = pd.DataFrame(align(X, byens), index=X.columns)
    tp = {'TCGA-COAD': 'COAD', 'TCGA-LUAD': 'LUAD', 'TCGA-BRCA': 'BRCA', 'TCGA-KIRC': 'KIRC', 'TCGA-PRAD': 'PRAD', 'TCGA-BLCA': 'BLCA', 'TCGA-UCEC': 'UCEC'}; q = F[(F.group == 'TCGA_pair') & F.project.isin(tp)].drop_duplicates(['case', 'preservation']); isf = q.preservation.eq('FFPE')
    f, z = q[isf].set_index('case'), q[~isf & q['sample'].str.endswith('01A')].set_index('case'); k = sorted(set(f.index) & set(z.index)); add('TCGA FFPE paired', X.loc[f.file_id[k]].to_numpy(), f.project[k].map(tp), 'TCGA-FFPE', 'ribo-depleted FFPE', k, X.loc[z.file_id[k]].to_numpy())
    site = {'Breast': 'BRCA', 'Colon': 'COAD/READ', 'Rectum': 'COAD/READ', 'Rectosigmoid junction': 'COAD/READ', 'Bronchus and lung': 'LUAD/LUSC', 'Pancreas': 'PAAD', 'Kidney': 'KIRC/KIRP/KICH', 'Esophagus': 'ESCA/STAD', 'Stomach': 'STAD/ESCA', 'Skin': 'SKCM', 'Brain': 'GBM/LGG', 'Ovary': 'OV', 'Bladder': 'BLCA', 'Prostate gland': 'PRAD', 'Uterus, NOS': 'UCEC', 'Corpus uteri': 'UCEC', 'Cervix uteri': 'CESC', 'Liver and intrahepatic bile ducts': 'CHOL/LIHC', 'Thyroid gland': 'THCA'}
    q = F[(F.group == 'ER') & F.site.isin(site)].drop_duplicates('case'); add('Exceptional Responders', X.loc[q.file_id].to_numpy(), q.site.map(site), 'ER', 'capture', q['case'])
    for n, p, ty in [('CMI breast', 'CMI-MBC', 'BRCA'), ('CMI prostate', 'CMI-MPC', 'PRAD')]: q = F[F.project == p].drop_duplicates('case'); add(n, X.loc[q.file_id].to_numpy(), [ty] * len(q), 'CMI', 'FFPE, Broad', q['case'])
    a = rd('GSE205154_TPM.txt.gz', sep='\t').set_index('ensembl_gene_id').iloc[:, 4:]; add('Tempus pancreas (GSE205154)', align(a.apply(pd.to_numeric), byens), ['PAAD'] * a.shape[1], 'Tempus', 'capture', a.columns)
    rc = lambda n, **k: pd.read_csv(track(CC / n), sep='\t', low_memory=False, **k)
    a = np.exp2(rc(CR.HC, index_col=0)) - 1; add('Treehouse capture', align(a, lambda g: al(g) if al(g) in gs else None), ['GBM/LGG'] * a.shape[1], 'Treehouse', 'capture', a.columns)
    a = rc('Vareslija2019_brainMetPairs.salmon.cts.txt', index_col=0); add('Vareslija breast', align(a, byens, True), ['BRCA'] * a.shape[1], 'Vareslija', 'capture', a.columns)
    a = rc('GSE345865_BCBM_RNAseq_TPM.txt.gz').set_index('Gene_Symbol').iloc[:, 8:]; add('GSE345865 breast', align(a, bysym), ['BRCA'] * a.shape[1], 'GSE345865', 'capture', a.columns)
    a = pd.read_excel(track(CC / 'GSE271259_processed_data.xlsx'), sheet_name='Table2').set_index('Gene'); add('GSE271259 lung', align(np.exp2(a), lambda g: byens(g.split('!')[1]), True), ['LUAD'] * a.shape[1], 'GSE271259', 'capture', a.columns)
    a = pd.read_excel(track(CC / 'GSE245467_Brainmets_raw_counts.xlsx')).set_index('#NAME'); add('GSE245467 brain mets', align(a, bysym, True), [{'BRE': 'BRCA', 'LUN': 'LUAD/LUSC', 'MEL': 'SKCM', 'RCC': 'KIRC/KIRP/KICH'}[c[:3]] for c in a.columns], 'GSE245467', 'ribo-depleted FFPE', a.columns)
    lg = rd('GSM8146597_caris_lung_TPM.csv.gz').set_index('Gene')[['TPM']]
    V = {'Caris hybrid: pancreatic (TN25)': (sv.pancreatic_TN25.reindex(genes).to_numpy()[None], 'PAAD'), 'Caris hybrid: rectal (youngcrc)': (sv.rectal_youngcrc.reindex(genes).to_numpy()[None], 'READ/COAD')}
    ol = pd.read_csv(track(D / 'caris_older_assay_salmon_v23.tsv.gz'), sep='\t').set_index('sym'); ol = ol.groupby([al(g) for g in ol.index]).sum().reindex(genes); two = lambda *k: ol[[c for c in ol if c.split('SRR')[-1] in k]].mean(axis=1).to_numpy()[None]
    OLD = {OLDN + 'lung (GSM8146597)': (align(lg, bysym), 'LUAD')}; OLD.update({OLDN + f'thyroid {n}': (two(*k), 'THCA') for n, k in THY.items()}); OLD.update({OLDN + f'prostate {n}': (two(k), 'PRAD') for n, k in PRO.items()})
    PT = {'salmon': sal.reindex(genes).to_numpy()[None], 'vendor': Pv}; M = {'TCGA': T[labels == 'MESO'], 'MESOMICS': ext['MESOMICS (MESO)'], 'GSE327166': ext['GSE327166 (MESO)']}
    say('loaded', len(genes), 'genes;', {k: (len(v['v']), int(np.isnan(v['v'][0]).sum())) for k, v in C.items()}, {k: int(np.isnan(v[0]).sum()) for k, v in {**V, **OLD}.items()})
    NCI, npheno, nraw = load_nci(align, byens)
    return dict(NCI=NCI, npheno=npheno, nraw=nraw, OLD=OLD, men=men, mids=mids, genes=genes, labels=labels, T=T, C=C, P=P, V=V, PT=PT, M=M, robust=robust, panel=panel, fl=fl, cov=cov, al=al, bysym=bysym, byens=byens, align=align, meta=meta)


# ================================================================ corrections and measures
def rk(x): return (rankdata(x, axis=1) / x.shape[1]).astype(np.float32)


def draws(rng, m, a, b, n=NDRAW):
    """n random (a positive, b negative) sets over m genes, as a sparse matrix whose product with ranks is mean(pos) - mean(neg)"""
    idx = CR.draw(rng, np.arange(m), a + b, n); w = np.tile(np.r_[np.full(a, 1 / a), np.full(b, -1 / b)], n)
    return csr_matrix((w, idx.ravel(), np.arange(0, n * (a + b) + 1, a + b)), shape=(n, m))


def place(test, ref):
    """mid-rank percentile of each test score within ref, column by column (samples x draws)"""
    out = np.empty(test.shape, np.float32); s = np.sort(ref, 0)
    for j in range(test.shape[1]): out[:, j] = 50 * (np.searchsorted(s[:, j], test[:, j], 'left') + np.searchsorted(s[:, j], test[:, j], 'right')) / len(s)
    return out


def loo_place(ref): return 100 * (rankdata(ref, axis=0) - 1) / (len(ref) - 1)
def extreme(p): return ((p >= HI) | (p <= LO)).mean(1)


class Bench:
    def __init__(self, W, sig):
        self.__dict__.update(W); u = self.u = np.flatnonzero(self.robust); self.g = self.genes[u]; ix = {g: i for i, g in enumerate(self.g)}
        self.pos, self.neg = [np.array([ix[g] for g in dict.fromkeys(sig[k]) if g in ix]) for k in ['Calvet_positive', 'Calvet_negative']]
        self.xT = normal_score(self.T[:, u]); self.projects = sorted(set(self.labels)); self.cen = {c: self.xT[self.labels == c].mean(0) for c in self.projects}; self.mu0 = np.mean(list(self.cen.values()), 0)
        self.x = {n: normal_score(c['v'][:, u]) for n, c in self.C.items()}; self.xp = {n: normal_score(v[:, u]) for n, v in self.P.items()}
        self.xV = {n: normal_score(v[:, u]) for n, (v, _) in self.V.items()}; self.xO = {n: normal_score(v[:, u]) for n, (v, _) in self.OLD.items()}; self.xN = normal_score(self.NCI[:, u]); self.xPT = {n: normal_score(v[:, u]) for n, v in self.PT.items()}; self.xM = {n: normal_score(v[:, u]) for n, v in self.M.items()}
        self.group = {n: c['group'] for n, c in self.C.items()}; self.capture = [n for n, c in self.C.items() if c['kind'] == 'capture']
        self.shift = {}
        for n, c in self.C.items():
            d = self.x[n] - (self.xp[n] if n in self.xp else np.array([self.tmean(t) for t in c['type']])); self.shift[n] = d.mean(0)
        self.resid = {n: np.nan_to_num(self.x[n] - self.xp[n] - self.shift[n]) / np.sqrt(len(self.x[n])) for n in self.xp}
    def tmean(self, t): return np.mean([self.cen[k] for k in t.split('/')], 0)
    def ref(self, t): return np.isin(self.labels, t.split('/'))
    def learn(self, how, leave=()):
        """(shift, directions) learned without any dataset whose vendor group is in `leave`"""
        import warnings
        if how == 'C0 none': return np.zeros(len(self.u)), None
        use = [n for n in self.C if self.group[n] not in leave]
        if how.startswith('C1'): use = [n for n in use if n in self.xp and n in self.capture]
        by = {}
        for n in use: by.setdefault(self.group[n], []).append(self.shift[n])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore'); Q = np.array([np.nanmean(v, 0) for v in by.values()]); d = np.nanmean(Q, 0); se2 = np.nanvar(Q, 0, ddof=1) / np.maximum((~np.isnan(Q)).sum(0), 1) if len(Q) > 1 else 0 * d
        d, se2 = np.nan_to_num(d), np.nan_to_num(se2)
        if how[:2] in ('C3', 'C4'): d = d * d ** 2 / (d ** 2 + se2 + 1e-9)
        V = None
        if how.startswith('C4'): _, _, vt = np.linalg.svd(np.vstack([self.resid[n] for n in self.resid if self.group[n] not in leave]), full_matrices=False); V = vt[:NDIR].T
        return d, V
    def apply(self, x, cor, m, reference=False):
        """corrected ranks on gene mask m. A reference cohort gets the direction removal but no shift."""
        d, V = cor; y = x[:, m] - (0 if reference else d[m])
        if V is not None: q, _ = np.linalg.qr(V[m]); r = y - self.mu0[m]; y = y - (r @ q) @ q.T
        return rk(y)
    def mask(self, x): return ~np.isnan(x[0])
    def rates(self, x, types, cor, rng, base=False):
        """extreme rate of each sample against TCGA tumours of its type; base=True adds the leave-one-out rates of those tumours"""
        m = self.mask(x); a, b = m[self.pos].sum(), m[self.neg].sum(); Q = draws(rng, m.sum(), a, b); s = (Q @ self.apply(x, cor, m).T).T; out = np.empty(len(x)); B = {}
        for t in sorted(set(types)):
            r = (Q @ self.apply(self.xT[self.ref(t)], cor, m, True).T).T; i = types == t; out[i] = extreme(place(s[i], r))
            if base: B[t] = extreme(loo_place(r))
        return (out, B) if base else out
    def tead(self, r, m):
        loc = np.cumsum(m) - 1; return r[:, loc[self.pos[m[self.pos]]]].mean(1) - r[:, loc[self.neg[m[self.neg]]]].mean(1)
    def neighbours(self, x, cor):
        m = self.mask(x); d = OD.sqd(self.apply(x, cor, m), self.apply(self.xT, cor, m, True)); o = np.argsort(d, 1)[:, :15]; L = self.labels[o]
        return L, np.sqrt(np.take_along_axis(d, o, 1)[:, -1])


CORS = ['C0 none', 'C1 paired-capture shift', 'C2 mean shift, all cohorts', 'C3 shrunken shift', 'C4 shrunken shift + 10 directions']
top = lambda L: [pd.Series(l).value_counts().index[0] for l in L]
FAMILY = {'PAAD': {'PAAD', 'CHOL', 'STAD', 'ESCA', 'COAD', 'READ'}, 'READ/COAD': {'READ', 'COAD', 'STAD', 'ESCA'}, 'LUAD': {'LUAD', 'LUSC'}, 'THCA': {'THCA'}, 'PRAD': {'PRAD'}}


def validate(B):
    rng = lambda *k: np.random.default_rng([SEED, *k]); rows, per, pair = [], [], []
    for i, (n, c) in enumerate(B.C.items()):
        partner = n in B.xp
        for j, how in enumerate(CORS):
            cor = B.learn(how, (c['group'],)); e, base = B.rates(B.x[n], c['type'], cor, rng(1, i), True); L, d15 = B.neighbours(B.x[n], cor); ok = np.array([a in t.split('/') for a, t in zip(top(L), c['type'])]); o = np.concatenate(list(base.values()))
            rows.append(dict(cohort=n, vendor_group=c['group'], kind=c['kind'], correction=how, n=len(e), genes=int(B.mask(B.x[n]).sum()), median_extreme_rate=np.median(e), q25=np.quantile(e, .25), q75=np.quantile(e, .75), share_at_or_below_15pct=np.mean(e <= .15), ordinary_TCGA_median=np.median(o), ordinary_TCGA_q95=np.quantile(o, .95), label_correct=ok.mean(), median_d15=np.median(d15), any_MESO_majority=int(((L == 'MESO').sum(1) >= 8).sum())))
            per.append(pd.DataFrame(dict(cohort=n, sample=c['ids'].astype(str), type=c['type'], correction=how, extreme_rate=e, top_label=top(L), label_correct=ok, d15=d15)))
            if partner:
                m = B.mask(B.x[n]) & B.mask(B.xp[n]); y = lambda x, r: B.apply(x, cor, m, r); a, b = B.tead(y(B.x[n], False), m), B.tead(y(B.xp[n], True), m); pb = 100 * (rankdata(b) - 1) / (len(b) - 1); pa = place(a[:, None], b[:, None])[:, 0]
                Q = draws(rng(2, i), m.sum(), m[B.pos].sum(), m[B.neg].sum(), 2000); ra, rb = (Q @ y(B.x[n], False).T).T, (Q @ y(B.xp[n], True).T).T
                pair.append(dict(cohort=n, correction=how, pairs=len(a), TEAD_spearman=spearmanr(a, b)[0], TEAD_percentile_MAE=np.abs(pa - pb).mean(), TEAD_median_shift=np.median(a - b), TEAD_polyA_sd=b.std(ddof=1), random_set_median_abs_shift_in_sd=np.median(np.abs((ra - rb).mean(0)) / rb.std(0, ddof=1)), random_set_median_within_pair_sd_ratio=np.median((ra - rb).std(0, ddof=1) / rb.std(0, ddof=1)), partner_polyA_extreme_rate_vs_TCGA=np.median(B.rates(B.xp[n], c['type'], (0 * cor[0], cor[1]), rng(1, i)))))
        say(n, [(r['correction'][:2], round(r['median_extreme_rate'], 3), round(r['label_correct'], 2)) for r in rows[-len(CORS):]])
    H, PR = save(pd.DataFrame(rows), 'heldout_validation'), save(pd.DataFrame(pair), 'paired_truth'); pd.concat(per).to_csv(O / 'heldout_samples.tsv.gz', sep='\t', index=False, float_format='%.5g', compression=dict(method='gzip', mtime=0))
    med = H.pivot(index='cohort', columns='correction', values='median_extreme_rate').loc[list(B.C)]; sel = med[CORS[1:]].median().idxmin(); S['selected_correction'] = sel; S['median_of_cohort_medians'] = med.median().round(4).to_dict()
    # Caris tumours of known type, corrected from public data only. Only the two hybrid-assay ones count towards the rules
    rows = []
    for i, (n, (v, t)) in enumerate({**B.V, **B.OLD}.items()):
        for how in CORS:
            cor = B.learn(how); e, base = B.rates({**B.xV, **B.xO}[n], np.array([t], object), cor, rng(3, i), True); L, d15 = B.neighbours({**B.xV, **B.xO}[n], cor); b = np.concatenate(list(base.values()))
            rows.append(dict(sample=n, assay='hybrid' if n in B.V else 'older', type=t, correction=how, extreme_rate=e[0], ordinary_median=np.median(b), ordinary_q95=np.quantile(b, .95), ordinary_max=b.max(), within_ordinary_q95=bool(e[0] <= np.quantile(b, .95)), neighbours_15=OD.counts(L[0]), family_neighbours=int(np.isin(L[0], list(FAMILY[t])).sum()), n_MESO=int((L[0] == 'MESO').sum()), d15=d15[0]))
    SV = save(pd.DataFrame(rows), 'same_vendor_validation'); print(SV.drop(columns=['neighbours_15']).to_string(), flush=True)
    c0, cs = med['C0 none'], med[sel]; hi = c0 >= .15; removed = (c0 - cs) / (c0 - .10); lab = H.pivot(index='cohort', columns='correction', values='label_correct').loc[list(B.C)]; w = pd.Series({n: len(c['v']) for n, c in B.C.items()}); acc = lambda k: float((lab[k] * w).sum() / w.sum()); s_ = SV[(SV.correction == sel) & (SV.assay == 'hybrid')]; pp = PR[PR.cohort.isin(B.capture)].set_index(['cohort', 'correction'])
    S['validation'] = dict(V1=dict(median_before=float(c0.median()), median_after=float(cs.median()), cohorts_starting_at_15pct=int(hi.sum()), of_those_half_excess_removed=int((removed[hi] >= .5).sum()), passed=bool(cs.median() <= .15 and (removed[hi] >= .5).mean() >= .8)),
        V2=dict(samples={r['sample']: [round(r.extreme_rate, 3), round(r.ordinary_q95, 3)] for _, r in s_.iterrows()}, passed=bool(s_.within_ordinary_q95.all())),
        V3=dict(label_accuracy_before=acc('C0 none'), label_accuracy_after=acc(sel), same_vendor_family_neighbours=dict(zip(s_['sample'], s_.family_neighbours.astype(int))), passed=bool(acc('C0 none') - acc(sel) <= .03 and (s_.family_neighbours >= 8).all())),
        V4=dict(rows={n: {k: [round(pp.loc[(n, k), 'TEAD_percentile_MAE'], 1), round(pp.loc[(n, k), 'TEAD_spearman'], 3)] for k in ['C0 none', sel]} for n in B.xp if n in B.capture}, passed=bool(all(pp.loc[(n, sel), 'TEAD_percentile_MAE'] <= pp.loc[(n, 'C0 none'), 'TEAD_percentile_MAE'] and pp.loc[(n, sel), 'TEAD_spearman'] >= pp.loc[(n, 'C0 none'), 'TEAD_spearman'] - .005 for n in B.xp if n in B.capture))))
    S['valid'] = all(v['passed'] for v in S['validation'].values()); print(json.dumps(S, indent=1, default=float)); print(PR.to_string(), flush=True)
    return H, SV, PR, sel


# ================================================================ same-assay references: how many are needed?
def eb_offset(B, x, types, prior, m=None):
    """offset learned from n same-assay tumours of known type: public prior plus an empirical-Bayes share of the mean residual"""
    r = np.nan_to_num(x - np.array([B.tmean(t) for t in types]) - prior); n = len(r)
    sig2 = np.mean([B.xT[B.labels == c].var(0, ddof=1).mean() for c in B.projects]); tau2 = np.mean([np.nanvar(v - prior) for v in B.shift.values()])
    return prior + r.mean(0) * n * tau2 / (n * tau2 + sig2)


class Fast:
    """extreme rates for one cohort with a fixed set of draws and cached reference scores (shift-only corrections)"""
    def __init__(self, B, name, n=2000):
        self.B, self.x, self.ty = B, B.x[name], B.C[name]['type']; self.m = m = B.mask(self.x); self.Q = draws(np.random.default_rng([SEED, 51]), m.sum(), m[B.pos].sum(), m[B.neg].sum(), n); self.R = {t: np.sort((self.Q @ rk(B.xT[B.ref(t)][:, m]).T).T, 0) for t in set(self.ty)}
    def __call__(self, j, offset):
        s = (self.Q @ rk(self.x[j][:, self.m] - offset[self.m]).T).T; out = np.empty(len(j))
        for t in set(self.ty[j]): i = np.flatnonzero(self.ty[j] == t); out[i] = extreme(place(s[i], self.R[t]))
        return out


def power(B):
    rng = np.random.default_rng([SEED, 50]); rows, prec = [], []; NS = [1, 2, 3, 5, 10, 20, 40, 80, 150]; REP = 8
    for n in ['Tempus pancreas (GSE205154)', 'SU2C paired prostate', 'Tempus paired pancreas', 'CMI breast', 'Treehouse capture', 'GSE345865 breast', 'Vareslija breast', 'GSE271259 lung']:
        x, ty = B.x[n], B.C[n]['type']; prior = B.learn('C3 shrunken shift', (B.group[n],))[0]; F = Fast(B, n); all_ = np.arange(len(x)); rows.append(dict(design='same assay, same tumour type', cohort=n, references=0, repeats=1, median_extreme_rate=np.median(F(all_, prior))))
        for k in NS:
            if k > len(x) - 15: continue
            e = []
            for r in range(REP): p = rng.permutation(len(x)); a, t = p[:k], p[k:k + 25]; e.append(np.median(F(t, eb_offset(B, x[a], ty[a], prior))))
            rows.append(dict(design='same assay, same tumour type', cohort=n, references=k, repeats=REP, median_extreme_rate=np.mean(e), lowest=min(e), highest=max(e)))
        say('power', n, [(r['references'], round(float(r['median_extreme_rate']), 3)) for r in rows if r['cohort'] == n])
    for n in ['Exceptional Responders', 'TCGA FFPE paired', 'GSE245467 brain mets']:   # same assay, but the references are other tumour types
        x, ty = B.x[n], B.C[n]['type']; prior = B.learn('C3 shrunken shift', (B.group[n],))[0]; F = Fast(B, n); rows.append(dict(design='same assay, other tumour types', cohort=n, references=0, repeats=1, median_extreme_rate=np.median(F(np.arange(len(x)), prior))))
        for k in [1, 2, 3, 5, 10, 20, 30]:
            e = []
            for r in range(REP):
                p = rng.permutation(len(x)); v = []
                for j in p[:15]:
                    pool = np.array([q for q in p if ty[q] != ty[j]])
                    if len(pool) >= k: a = pool[:k]; v.append(F(np.array([j]), eb_offset(B, x[a], ty[a], prior))[0])
                if v: e.append(np.median(v))
            if e: rows.append(dict(design='same assay, other tumour types', cohort=n, references=k, repeats=len(e), median_extreme_rate=np.mean(e), lowest=min(e), highest=max(e)))
        say('power', n, [(r['references'], round(float(r['median_extreme_rate']), 3)) for r in rows if r['cohort'] == n])
    PW = save(pd.DataFrame(rows), 'references_needed_for_offset')
    # does the offset make the TEAD percentile right, not just less extreme? same tumour, standard library, both against TCGA tumours of the type
    acc = []
    for n in ['Tempus paired pancreas', 'SU2C paired prostate', 'TCGA FFPE paired']:
        x, xp, ty = B.x[n], B.xp[n], B.C[n]['type']; m = B.mask(x) & B.mask(xp); prior = B.learn('C3 shrunken shift', (B.group[n],))[0]; refs = {t: B.tead(rk(B.xT[B.ref(t)][:, m]), m) for t in set(ty)}
        pc = lambda y, j: np.array([place(np.array([[v]]), refs[ty[i]][:, None])[0, 0] for v, i in zip(B.tead(rk(y), m), j)])
        # the standard library also carries a lab offset against TCGA; it is removed with all other tumours of the cohort, so the target is the tumour, not the lab
        zero = np.zeros(len(B.u)); lab = eb_offset(B, xp, ty, zero); al_ = np.arange(len(x)); truth = pc(xp[:, m] - lab[m], al_)
        for k in ['none', 'public only', 1, 2, 3, 5, 10, 20, 40]:
            if isinstance(k, str): e = pc(x[:, m] - (prior if k != 'none' else zero)[m], al_); acc.append(dict(cohort=n, offset=k, mean_abs_error=np.abs(e - truth).mean(), spearman=spearmanr(e, truth)[0], share_off_by_more_than_20=np.mean(np.abs(e - truth) > 20))); continue
            if k > len(x) - 15: continue
            v, z = [], []
            for r in range(REP): p = rng.permutation(len(x)); a, t = p[:k], p[k:k + 25]; e = pc(x[t][:, m] - eb_offset(B, x[a], ty[a], prior)[m], t); v.append(np.abs(e - truth[t]).mean()); z.append(np.mean(np.abs(e - truth[t]) > 20))
            acc.append(dict(cohort=n, offset=f'{k} same-assay tumours', mean_abs_error=np.mean(v), share_off_by_more_than_20=np.mean(z)))
    print(save(pd.DataFrame(acc), 'offset_percentile_accuracy').to_string(), flush=True)
    # a percentile taken directly inside a same-assay cohort: error against the same tumour's polyA percentile
    for n in ['SU2C paired prostate', 'Tempus paired pancreas']:
        m = B.mask(B.x[n]) & B.mask(B.xp[n]); a, b = B.tead(rk(B.x[n][:, m]), m), B.tead(rk(B.xp[n][:, m]), m); pb = 100 * (rankdata(b) - 1) / (len(b) - 1)
        for k in [3, 5, 10, 20, 40, 60, 78 if len(a) < 100 else 100, 140]:
            if k >= len(a): continue
            v = []
            for r in range(200): j = rng.integers(len(a)); q = rng.choice(np.setdiff1d(np.arange(len(a)), j), k, replace=False); v.append(abs(100 * np.mean(a[q] < a[j]) - pb[j]))
            prec.append(dict(cohort=n, same_assay_references=k, mean_abs_error_in_percentile_points=np.mean(v), share_off_by_more_than_20=np.mean(np.array(v) > 20)))
    save(pd.DataFrame(prec), 'same_assay_percentile_error'); print(pd.DataFrame(prec).to_string())
    k = np.arange(1, 400); S['binomial'] = dict(tumours_needed_to_exclude_below_95th_if_patient_tops_all=int(np.ceil(np.log(.05) / np.log(.95))), tumours_needed_below_90th=int(np.ceil(np.log(.05) / np.log(.90))), half_width_95pct_CI_at_95th={int(n): round(196 * (.95 * .05 / n) ** .5, 1) for n in [10, 20, 40, 60, 100, 200]})
    return PW


# ================================================================ within-sample score, no reference cohort at test time
def tead_models(B, W):
    """per-library expression of TEAD-inhibitor experiments already held in references/preclinical/geo"""
    G = R / 'preclinical/geo'; rd = lambda n, **k: pd.read_csv(track(G / n), low_memory=False, **k); al, bysym, byens, align = W['al'], W['bysym'], W['byens'], W['align']; out = []
    def add(study, model, drug, df, mapper, ctl, trt, counts=True): v = align(df[list(ctl) + list(trt)].apply(pd.to_numeric, errors='coerce').fillna(0), mapper, counts); out.append((study, model, drug, v[:len(ctl)], v[len(ctl):]))
    d = rd('GSE262853_CountData.csv.gz', index_col=0); sm = pd.read_csv(track(ROOT / 'results/preclinical-response/q2_gse262853_sample_map.tsv'), sep='\t')
    for l, g in sm.groupby('cell_line'): add('GSE262853', l, 'K-975', d, byens, g.col[g.treatment == 'control'], g.col[g.treatment == 'K-975'])
    d = rd('GSE215114_fpkm_genename.txt.gz', sep='\t', index_col=0)
    for c in ['TM2', 'K975', 'VT103']: add('GSE215114', 'NCI-H226', c, d, byens, [f'DMSO_{i}' for i in (1, 2, 3)], [f'{c}_{i}' for i in (1, 2, 3)], False)
    for f, l in [('GSE222960_H226_Counts.txt.gz', 'NCI-H226'), ('GSE222960_ACHN_Counts.txt.gz', 'ACHN')]: d = rd(f, sep='\t', index_col=0); add('GSE222960', l, 'SWTX-143', d, bysym, [c for c in d if 'DMSO' in c], [c for c in d if 'SWTX' in c])
    d = rd('GSE269899_H226_TEADivDMSO.txt.gz', sep='\t').set_index('Probe'); add('GSE269899', 'NCI-H226', 'VT107', d, bysym, [c for c in d if 'DMSOR' in c], [c for c in d if '-TEADR' in c])
    d = rd('GSE269899_H2052_sgNF1_TEADi_RNAseq.tsv.gz', sep='\t').set_index('Probe'); add('GSE269899', 'NCI-H2052', 'VT107', d, bysym, [c for c in d if 'H2052-DMSO' in c], [c for c in d if 'H2052-TEADi' in c])
    sm = pd.read_csv(track(ROOT / 'results/preclinical-response/q2_gse305224_sample_map.tsv'), sep='\t')
    for (b, l), g in sm.groupby(['batch', 'cell_line']):
        d = rd(f'GSE305224_{b}_counts.tsv.gz', sep='\t', index_col=0); z = lambda a: [s for s in g.sam[g.arm == a] if s in d]
        if len(z('DMSO')) >= 2:
            for a, nm in [('G03498025', 'GNE-8025'), ('G03427947', 'MAPK inhibitor (control)'), ('G02925614', 'MAPK inhibitor (control)')]:
                if len(z(a)) >= 2: add('GSE305224', l, nm, d, byens, z('DMSO'), z(a))
    return out


def within(B, W, sel):
    """mean normal score of TEAD positive effectors minus matched control genes in the same sample, standardised by matched random sets"""
    u = B.u; g = len(u); ref = np.concatenate(list(B.xM.values())); cov = W['cov'].iloc[u]; sh = np.nan_to_num(np.nanmedian(list(B.shift.values()), 0)); z = lambda v: (lambda a: (a - a.mean()) / a.std())(np.nan_to_num(v, nan=np.nanmedian(v)))
    F = np.column_stack([2 * z(ref.mean(0)), z(np.log(ref.std(0))), z(cov.gc.to_numpy(float)), z(np.log(cov.exon_union.to_numpy(float))), z(sh)]); free = np.setdiff1d(np.arange(g), np.r_[B.pos, B.neg]); rng = np.random.default_rng([SEED, 60])
    near = {k: free[np.argsort(((F[free][None] - F[s][:, None]) ** 2).sum(2), 1)[:, :20]] for k, s in [('pos', B.pos), ('neg', B.neg)]}
    pick = {k: v[np.arange(len(v))[None], rng.integers(0, 20, (NDRAW, len(v)))] for k, v in near.items()}
    mat = lambda idx: csr_matrix((np.full(idx.size, 1 / idx.shape[1]), idx.ravel(), np.arange(0, idx.size + 1, idx.shape[1])), shape=(len(idx), g)); N = {k: mat(v) for k, v in pick.items()}
    B.F, B.free, B.wref, B.wscore = F, free, ref, None
    S['within_sample_matching'] = {k: dict(genes=len(s), mean_covariate_gap=dict(zip(['expression', 'variability', 'GC', 'length', 'capture shift'], np.round(F[near[k]].mean((0, 1)) - F[s].mean(0), 3).tolist()))) for k, s in [('pos', B.pos), ('neg', B.neg)]}
    def score(x):
        """z and one-sided p for the positive half (high), and z for positive minus negative; missing genes take the reference mean"""
        x = np.where(np.isnan(x), ref.mean(0), x); a, b = x[:, B.pos].mean(1), x[:, B.neg].mean(1); na, nb = (N['pos'] @ x.T).T, (N['neg'] @ x.T).T
        return pd.DataFrame(dict(z=(a - na.mean(1)) / na.std(1), p=(1 + (na >= a[:, None]).sum(1)) / (1 + NDRAW), z_posneg=((a - b) - (na - nb).mean(1)) / (na - nb).std(1), p_posneg=(1 + ((na - nb) >= (a - b)[:, None]).sum(1)) / (1 + NDRAW)))
    B.wscore, B.wN, B.wpick = score, N, pick
    # power 1: TCGA mesothelioma by Hippo genotype
    c = pd.read_csv(track(D / 'tcga_meso_hippo_calls.tsv'), sep='\t'); seq = sorted(set(c[c.kind == 'sequenced']['sample'])); mut = c[c.kind == 'mutation']; trunc = mut[~mut.type.str.contains('Missense|In_Frame', na=False)]; deep = c[(c.kind == 'gistic') & (pd.to_numeric(c.value, errors='coerce') == -2)]
    hit = lambda gg: set(trunc[trunc.gene.isin(gg)]['sample']) | set(deep[deep.gene.isin(gg)]['sample']); anyh = hit(['NF2', 'LATS1', 'LATS2']) | set(mut[mut.gene.isin(['NF2', 'LATS1', 'LATS2'])]['sample'])
    mi = B.meta.index[B.labels == 'MESO']; ids = pd.Series(mi, index=mi).astype(str).str.extract(r'(TCGA-\w\w-\w{4})')[0].to_numpy(); Tm = score(B.xM['TCGA']); r = rk(B.xM['TCGA']); Tm['rank_score'] = r[:, B.pos].mean(1) - r[:, B.neg].mean(1); Tm['rank_positive_half'] = r[:, B.pos].mean(1)
    f = lambda st: np.array([i + '-01' in st for i in ids]); sq, rows = f(set(seq)), []; hist = B.HL
    Tm['case'], Tm['NF2_lost'], Tm['NF2_or_LATS_lost'], Tm['any_alteration'], Tm['sequenced'], Tm['histology'] = ids, f(hit(['NF2'])), f(hit(['NF2', 'LATS1', 'LATS2'])), f(anyh), sq, hist; save(Tm, 'within_sample_tcga_meso')
    br = np.random.default_rng([SEED, 61]); auc = lambda p, q: mannwhitneyu(p, q).statistic / (len(p) * len(q))
    for nm, a in [('NF2 truncated or deeply deleted', Tm.NF2_lost), ('NF2 / LATS1 / LATS2 truncated or deeply deleted', Tm.NF2_or_LATS_lost)]:
        for sub, w in [('all', np.ones(len(Tm), bool)), ('epithelioid only', hist == 'Epithelioid')]:
            for s in ['z', 'z_posneg', 'rank_score', 'rank_positive_half']:
                p, q = Tm[s][a & sq & w].to_numpy(), Tm[s][~Tm.any_alteration & sq & w].to_numpy(); bs = [auc(br.choice(p, len(p)), br.choice(q, len(q))) for _ in range(2000)]; sd = np.sqrt((p.var(ddof=1) + q.var(ddof=1)) / 2)
                rows.append(dict(contrast=nm, tumours=sub, score={'z': 'within-sample, positive half', 'z_posneg': 'within-sample, positive minus negative', 'rank_score': 'cohort score (mean rank, positive minus negative)', 'rank_positive_half': 'cohort score, positive half'}[s], n_altered=len(p), n_wild_type=len(q), AUC=auc(p, q), lo=np.quantile(bs, .025), hi=np.quantile(bs, .975), cohens_d=(p.mean() - q.mean()) / sd,
                                 share_altered_p05=np.mean(Tm.p[a & sq & w] <= .05) if s == 'z' else np.mean(Tm.p_posneg[a & sq & w] <= .05) if s == 'z_posneg' else np.nan, share_wild_type_p05=np.mean(Tm.p[~Tm.any_alteration & sq & w] <= .05) if s == 'z' else np.mean(Tm.p_posneg[~Tm.any_alteration & sq & w] <= .05) if s == 'z_posneg' else np.nan))
    PW = save(pd.DataFrame(rows), 'within_sample_power_genotype'); print(PW.to_string(), flush=True)
    # power 2: TEAD inhibitors in cell lines
    rows = []
    for st, l, dr, a, b in tead_models(B, W): a, b = score(normal_score(a[:, u])), score(normal_score(b[:, u])); rows.append(dict(study=st, model=l, drug=dr, control_n=len(a), treated_n=len(b), control_z=a.z.mean(), treated_z=b.z.mean(), change=b.z.mean() - a.z.mean(), replicate_sd=np.sqrt((a.z.var() + b.z.var()) / 2), change_posneg=b.z_posneg.mean() - a.z_posneg.mean()))
    TI = save(pd.DataFrame(rows), 'within_sample_tead_inhibitors'); print(TI.to_string(), flush=True)
    # usable on capture RNA? tumours of known type, both preparations where available
    rows = []; q = lambda n, k, s, cor='none': rows.append(dict(group=n, preparation=k, correction=cor, n=len(s), median_z=s.z.median(), q05=s.z.quantile(.05), q95=s.z.quantile(.95), share_p05=(s.p <= .05).mean(), median_z_posneg=s.z_posneg.median(), share_p05_posneg=(s.p_posneg <= .05).mean()))
    for t in ['PAAD', 'PRAD', 'BRCA', 'LUAD', 'GBM', 'COAD', 'READ', 'MESO']: q(f'TCGA {t}', 'polyA', score(B.xT[B.labels == t]))
    for k, v in B.xM.items(): q(f'mesothelioma {k}', 'polyA / total', score(v))
    for n, v in B.x.items():
        a = score(v); q(n, B.C[n]['kind'], a); q(n, B.C[n]['kind'], score(v - np.nan_to_num(B.learn(sel, (B.group[n],))[0])), sel)
        if n in B.xp: b = score(B.xp[n]); q(n, 'same tumours, partner library', b); S.setdefault('within_sample_pairs', {})[n] = dict(spearman=float(spearmanr(a.z, b.z)[0]), median_shift=float((a.z - b.z).median()), sd_of_difference=float((a.z - b.z).std()), polyA_sd=float(b.z.std()))
    for n, v in B.xV.items(): q(n, 'Caris capture', score(v))
    for n, v in B.xO.items(): q(n, 'Caris older assay', score(v))
    for n, v in B.xPT.items(): q(f'patient, {n} table', 'Caris capture', score(v))
    WS = save(pd.DataFrame(rows), 'within_sample_groups'); print(WS.to_string(), flush=True); S['patient_within_sample'] = {n: score(v).iloc[0].round(4).to_dict() for n, v in B.xPT.items()}
    return PW, TI, WS


# ================================================================ attempts to break the within-sample result (protocol addendum, W1-W6)
def stress(B, W):
    g = len(B.u); score, N = B.wscore, B.wN; pt = B.xPT; Tm = pd.read_csv(O / 'within_sample_tcga_meso.tsv', sep='\t'); PZ = {t: score(v).iloc[0] for t, v in pt.items()}; mz = {k: score(v) for k, v in B.xM.items()}; pct = lambda v, x: 100 * np.mean(np.asarray(v) < x); rows = []
    add = lambda test, item, table, value, unit, extra='': rows.append(dict(test=test, item=item, table=table, value=value, unit=unit, note=extra))
    # W1 deviation from the average mesothelioma, against matched random sets on the same deviation
    def dev(x, mu):
        d = x - mu; a, b = d[:, B.pos].mean(1), d[:, B.neg].mean(1); na, nb = (N['pos'] @ d.T).T, (N['neg'] @ d.T).T; n2 = na - nb
        return pd.DataFrame(dict(pos_z=(a - na.mean(1)) / na.std(1), pos_p=(1 + (na >= a[:, None]).sum(1)) / (1 + NDRAW), diff_z=((a - b) - n2.mean(1)) / n2.std(1), diff_p=(1 + (n2 >= (a - b)[:, None]).sum(1)) / (1 + NDRAW)))
    for k, X in B.xM.items():
        X = np.where(np.isnan(X), np.nanmean(X, 0), X); n, tot = len(X), X.sum(0); L = pd.concat([dev(X[[i]], (tot - X[i]) / (n - 1)) for i in range(n)], ignore_index=True)
        for c in ['pos', 'diff']: add('W1', f'{k}: reference tumours at p<=0.05, {c}', '', np.mean(L[c + '_p'] <= .05), 'share', f'n={n}; 0.05 if the gene-set null were a fair test of a tumour')
        for t, v in pt.items():
            r = dev(v, tot / n).iloc[0]
            for c in ['pos', 'diff']: add('W1', f'{k}: gene-set p, {c}', t, r[c + '_p'], 'p', f"z {r[c + '_z']:.2f}"); add('W1', f'{k}: tumour-level p, {c}', t, (1 + np.sum(L[c + '_z'] >= r[c + '_z'])) / (n + 1), 'p', 'share of reference tumours deviating at least as much')
    # W2 other tumour types and wild-type mesothelioma
    zt = np.concatenate([score(B.xT[i:i + 250]).z.to_numpy() for i in range(0, len(B.xT), 250)]); W2 = pd.DataFrame([dict(tumour_type=t, n=int((B.labels == t).sum()), median_z=np.median(zt[B.labels == t]), share_at_or_above_patient=np.mean(zt[B.labels == t] >= PZ['salmon'].z)) for t in B.projects]).sort_values('median_z', ascending=False); save(W2, 'within_sample_by_tumour_type')
    wt = Tm[Tm.sequenced & ~Tm.any_alteration]; mt = Tm[Tm.sequenced & Tm.NF2_or_LATS_lost]
    for t in pt:
        for c in ['z', 'z_posneg']:
            add('W2', f'percentile among Hippo wild-type TCGA mesotheliomas, {c}', t, pct(wt[c], PZ[t][c]), 'percentile', f'n={len(wt)}'); add('W2', f'percentile among NF2/LATS-lost TCGA mesotheliomas, {c}', t, pct(mt[c], PZ[t][c]), 'percentile', f'n={len(mt)}')
            for k in mz: add('W2', f'percentile in {k}, {c}', t, pct(mz[k][c], PZ[t][c]), 'percentile', f'n={len(mz[k])}')
    # W3 assay error of z
    err = {}
    for n in B.xp:
        a, b = score(B.x[n]), score(B.xp[n])
        for c in ['z', 'z_posneg']: d = (a[c] - b[c]).to_numpy(); err[n, c] = d; add('W3', f'{n}: same tumour, two libraries, {c}', '', np.quantile(np.abs(d), .9), '90th pct of |difference|', f'median difference {np.median(d):.2f}, largest upward {d.max():.2f}')
    for c in ['z', 'z_posneg']:
        for n, x in B.xV.items(): own = score(B.xT[B.ref(B.V[n][1])])[c]; v = score(x)[c].iloc[0]; add('W3', f'{n}: percentile in own type, {c}', 'same vendor', pct(own, v), 'percentile', f'z {v:.2f}, type median {own.median():.2f}')
        up = max(d.max() for (n, cc), d in err.items() if cc == c)
        for k in mz: add('W3', f'percentile in {k} after subtracting the largest upward error seen, {c}', 'salmon', pct(mz[k][c], PZ['salmon'][c] - up), 'percentile', f'error {up:.2f}')
    # W4 an independent target list: genes lowered by TEAD inhibitors in cell lines, Calvet genes removed
    q = pd.read_csv(track(ROOT / 'results/preclinical-response/q2_tead_signature.tsv'), sep='\t', index_col=0); ix = {x: i for i, x in enumerate(B.g)}; full = [W['al'](x) for x in q.index[q.in_down_broad]]; full = [x for x in dict.fromkeys(full) if x in ix]; indep = np.array([ix[x] for x in full if ix[x] not in set(B.pos) | set(B.neg)]); both = np.array([ix[x] for x in full])
    rng = np.random.default_rng([SEED, 70]); free = np.setdiff1d(B.free, both); W4 = {}
    for nm, s in [('without Calvet genes', indep), ('all', both)]:
        near = free[np.argsort(((B.F[free][None] - B.F[s][:, None]) ** 2).sum(2), 1)[:, :20]]; pk = near[np.arange(len(s))[None], rng.integers(0, 20, (NDRAW, len(s)))]; M = csr_matrix((np.full(pk.size, 1 / len(s)), pk.ravel(), np.arange(0, pk.size + 1, len(s))), shape=(NDRAW, g))
        def f(x): x = np.where(np.isnan(x), B.wref.mean(0), x); a = x[:, s].mean(1); n_ = (M @ x.T).T; return (a - n_.mean(1)) / n_.std(1)
        T_ = f(B.xM['TCGA']); p, r = T_[(Tm.sequenced & Tm.NF2_or_LATS_lost).to_numpy()], T_[(Tm.sequenced & ~Tm.any_alteration).to_numpy()]; br = np.random.default_rng([SEED, 71]); auc = lambda p, r: mannwhitneyu(p, r).statistic / len(p) / len(r); bs = [auc(br.choice(p, len(p)), br.choice(r, len(r))) for _ in range(2000)]
        e90 = {n: np.quantile(np.abs(f(B.x[n]) - f(B.xp[n])), .9) for n in B.xp}; add('W4', f'second target list ({nm}): AUC NF2/LATS lost vs wild type', '', auc(p, r), 'AUC', f'{len(s)} genes; 95% CI {np.quantile(bs, .025):.2f}-{np.quantile(bs, .975):.2f}'); W4[nm] = {}
        for t, v in pt.items():
            zv = f(v)[0]; W4[nm][t] = dict(z=float(zv), above_error=bool(zv - np.median(np.concatenate([f(B.xM[k]) for k in B.xM])) > max(e90.values()))); add('W4', f'second target list ({nm}): patient z', t, zv, 'z', f"largest 90% assay error {max(e90.values()):.2f}")
            for k in B.xM: add('W4', f'second target list ({nm}): percentile in {k}', t, pct(f(B.xM[k]), zv), 'percentile')
    # W5 trimmed: the most extreme tenth at each end dropped, in the target set and in every random set alike
    def trim(x, s, pk): k = int(round(.1 * len(s))); mt_ = lambda a: np.sort(a, -1)[..., k:len(s) - k].mean(-1); n_ = mt_(x[pk]); return (mt_(x[s]) - n_.mean()) / n_.std()
    W5 = {t: trim(v[0], B.pos, B.wpick['pos']) for t, v in pt.items()}
    for t, v in pt.items(): add('W5', 'positive half, trimmed', t, W5[t], 'z'); [add('W5', f'trimmed z, percentile in {k}', t, pct([trim(np.nan_to_num(r), B.pos, B.wpick['pos']) for r in X], W5[t]), 'percentile') for k, X in B.xM.items()]
    # W6 histology
    for k in mz:
        for h in ['Epithelioid', 'Biphasic', 'Sarcomatoid']:
            i = np.asarray(B.HLall[k]) == h
            if i.sum() >= 2:
                for c in ['z', 'z_posneg']: add('W6', f'{k} {h}, {c}', 'salmon', pct(mz[k][c][i], PZ['salmon'][c]), 'percentile', f'n={int(i.sum())}, median {mz[k][c][i].median():.2f}')
    R_ = save(pd.DataFrame(rows), 'within_sample_stress_tests'); print(R_.to_string(), flush=True); print(W2.head(12).to_string(), flush=True)
    w1 = max(R_[(R_.test == 'W1') & (R_.table == 'salmon') & R_.item.str.endswith('gene-set p, pos')].value); w1t = max(R_[(R_.test == 'W1') & (R_.table == 'salmon') & R_.item.str.endswith('tumour-level p, pos')].value)
    S['stress'] = dict(W1_weakest_gene_set_p=w1, W1_weakest_tumour_level_p=w1t, W4=W4, W5_z=W5, supported=bool(w1 <= .05 and W4['without Calvet genes']['salmon']['above_error'] and W5['salmon'] > 3)); say(json.dumps(S['stress'], default=float)); return R_


# ================================================================ patient: quality measure only, and same-vendor offsets
def rate_vs(B, x, xref, cor, key):
    m = B.mask(x); Q = draws(np.random.default_rng([SEED, *key]), m.sum(), m[B.pos].sum(), m[B.neg].sum()); return extreme(place((Q @ B.apply(x, cor, m).T).T, (Q @ B.apply(xref, cor, m, True).T).T))


def quality(B, sel):
    rows = []; prior = B.learn(sel)[0]
    X = {n: np.nan_to_num(B.xV[n], nan=0.) for n in B.xV}; ty = {n: B.V[n][1] for n in B.V}; stack = lambda ns: (np.vstack([X[n] for n in ns]), [ty[n] for n in ns])
    raw = lambda ns: (lambda x, t: (x - np.array([B.tmean(k) for k in t])).mean(0))(*stack(ns))                # plain mean difference, no prior and no shrinkage
    off = {'public + other same-vendor tumours (shrunken)': lambda ns: eb_offset(B, *stack(ns), prior), 'other same-vendor tumours only (plain difference)': raw}
    for n in B.xV:                                                    # each same-vendor tumour corrected by the others
        o = [k for k in B.xV if k != n]; T_ = B.xT[B.ref(ty[n])]
        rows.append(dict(sample=n, reference='TCGA ' + ty[n], correction='none', offset_from='', extreme_rate=rate_vs(B, B.xV[n], T_, B.learn('C0 none'), (3, 0))[0])); rows.append(dict(sample=n, reference='TCGA ' + ty[n], correction=sel, offset_from='public cohorts', extreme_rate=rate_vs(B, B.xV[n], T_, B.learn(sel), (3, 0))[0]))
        for k, f in off.items(): rows.append(dict(sample=n, reference='TCGA ' + ty[n], correction=k, offset_from=f'{len(o)} tumour', extreme_rate=rate_vs(B, B.xV[n], T_, (f(o), None), (3, 0))[0]))
    for t, x in B.xPT.items():
        for c, r in B.xM.items():
            for k in CORS: rows.append(dict(sample=f'patient, {t} table', reference=c, correction=k, offset_from='public cohorts', extreme_rate=rate_vs(B, x, r, B.learn(k), (4, 0))[0]))
            for k, f in off.items(): rows.append(dict(sample=f'patient, {t} table', reference=c, correction=k, offset_from='2 tumours', extreme_rate=rate_vs(B, x, r, (f(list(B.xV)), None), (4, 0))[0]))
    Q = save(pd.DataFrame(rows), 'patient_and_same_vendor_quality'); print(Q.to_string(), flush=True)
    rows = []                                                         # a fairer yardstick: ordinary mesotheliomas judged against somebody else's cohort
    for a, xa in B.xM.items():
        for b, xb in B.xM.items():
            e = extreme(loo_place((draws(np.random.default_rng([SEED, 5]), len(B.u), len(B.pos), len(B.neg)) @ rk(xb).T).T)) if a == b else rate_vs(B, xa, xb, B.learn('C0 none'), (5,)); rows.append(dict(tumours=a, judged_against=b, n=len(e), median_extreme_rate=np.median(e), q95=np.quantile(e, .95), share_as_extreme_as_patient=np.mean(e >= Q[(Q['sample'] == 'patient, salmon table') & (Q.reference == b) & (Q.correction == 'C0 none')].extreme_rate.iloc[0])))
    X_ = save(pd.DataFrame(rows), 'cross_cohort_baseline'); print(X_.to_string(), flush=True); return Q, X_


# ================================================================ same-vendor controls first: housekeeping anchor (A) and leave-one-out vendor bias (B); protocol addendum 2
HK11 = 'C1orf43 CHMP2A EMC7 GPI PSMB2 PSMB4 RAB7A REEP5 SNRPD3 VCP VPS29'.split()
SHORT = lambda n: n.replace(OLDN, 'older ') if n.startswith(OLDN) else 'pancreatic' if 'TN25' in n else 'rectal'
OGRP = lambda n: n.replace(OLDN, '').split(' ')[0]


class Vendor:
    """log-ratio space over the robust genes measured in every Caris sample. The patient is not read by any method until `patient` is called."""
    def __init__(self, B, W):
        self.B, V = B, W['V']; miss = np.any([np.isnan(v[0]) for v, _ in {**V, **W['OLD']}.values()], 0); self.u = u = np.flatnonzero(W['robust'] & ~miss); self.g = W['genes'][u]; ix = {g: i for i, g in enumerate(self.g)}; L = self.labels = W['labels']
        self.lg = lambda v: np.log2(np.asarray(v, float) + 1); Y = self.lg(W['T'][:, u]); types = sorted(set(L)); mu = np.array([Y[L == t].mean(0) for t in types]); within_ = np.sqrt(np.mean([Y[L == t].var(0, ddof=1) for t in types], 0)); m = mu.mean(0); q = rankdata(m) / len(m)
        c = np.flatnonzero((q >= .6) & (q <= .9)); self.h1 = c[np.argsort((within_ + mu.std(0))[c], kind='stable')[:100]]; self.h2 = np.array([ix[W['al'](x)] for x in HK11 if W['al'](x) in ix])
        self.raw = {SHORT(n): self.lg(v[:, u]) for n, (v, _) in V.items()}; self.type = {SHORT(n): t for n, (_, t) in V.items()}; self.Yraw = Y; self.Y = self.anchor(Y); self.y = {k: self.anchor(v) for k, v in self.raw.items()}
        self.med = {t: np.median(self.Y[self.ref(t)], 0) for t in set(self.type.values())}; self.medraw = {t: np.median(Y[self.ref(t)], 0) for t in set(self.type.values())}
        loc = {g: i for i, g in enumerate(self.g)}; self.pos, self.neg = [np.array([loc[B.g[i]] for i in s if B.g[i] in loc]) for s in (B.pos, B.neg)]; G = len(u)
        self.Q2 = draws(np.random.default_rng([SEED, 90]), G, len(self.pos), len(self.neg)); i1 = CR.draw(np.random.default_rng([SEED, 91]), np.arange(G), 160, NDRAW); self.Q1 = csr_matrix((np.full(i1.size, 1 / 160), i1.ravel(), np.arange(0, i1.size + 1, 160)), shape=(NDRAW, G)); self.cache = {}
        cov = W['cov'].iloc[u]; z = lambda v: np.nan_to_num(v, nan=np.nanmedian(v)); self.cov = [z(cov.gc.to_numpy(float)), z(np.log(cov.exon_union.to_numpy(float)))]
    def ref(self, t): return np.isin(self.labels, t.split('/'))
    def anchor(self, y, h=None): return y - np.median(y[:, self.h1 if h is None else h], 1, keepdims=True)
    def rate(self, x, t, space):
        """extreme rate against TCGA tumours of type t. space: ranks (pos-neg sets), diff (same sets in log), one / one_raw (one-direction sets, anchored / not)"""
        Q = self.Q1 if space.startswith('one') else self.Q2; f = rk if space == 'ranks' else (lambda v: v)
        if (t, space) not in self.cache: R_ = (Q @ f((self.Yraw if space == 'one_raw' else self.Y)[self.ref(t)]).T).T; self.cache[t, space] = (R_, float(np.quantile(extreme(loo_place(R_)), .95)))
        R_, lim = self.cache[t, space]; return extreme(place((Q @ f(x).T).T, R_)), lim
    def near(self, x, ranks, raw=False):
        T_ = self.Yraw if raw else self.Y
        if ranks: x, T_ = rk(x), self.cache.setdefault('rkT', rk(self.Y))
        d = OD.sqd(x, T_); return self.labels[np.argsort(d, 1)[:, :15]]
    def bias(self, r1, r2, how):
        """r1, r2: residuals of the two training tumours (one row per triple)"""
        m = (r1 + r2) / 2
        if how == 'B1 mean': return m
        if how == 'B3 agreeing genes': a, b = np.abs(r1), np.abs(r2); return np.where((r1 * r2 > 0) & (np.minimum(a, b) >= .5 * np.maximum(a, b)), m, 0)
        r = np.clip(np.array([pearsonr(a, b)[0] for a, b in zip(r1, r2)]), 0, None); return m * (2 * r / (1 + r))[:, None]


TIS = 'PSMB10 HLA-DQA1 HLA-DRB1 CMKLR1 HLA-E NKG7 CD8A CCL5 CXCL9 CD27 CXCR6 IDO1 STAT1 TIGIT LAG3 CD274 PDCD1LG2 CD276'.split()
BIAS = ['B1 mean', 'B2 shrunken (primary)', 'B3 agreeing genes']; BIAS1 = 'the other hybrid control (primary)'
def vendor_controls(B, W):
    A = Vendor(B, W); K = ['pancreatic', 'rectal']; out = {}; ms = lambda d: (d ** 2).mean(-1); ty = A.type; res = {k: A.y[k] - A.med[ty[k]] for k in K}; fam = lambda k, L: int(np.isin(L[0], list(FAMILY[ty[k]])).sum())
    # A
    rows = []
    for k in K:
        t = ty[k]; d = (A.raw[k] - A.medraw[t])[0]; a1, a2 = [float((np.median(A.raw[k][:, h]) - np.median(np.median(A.Yraw[A.ref(t)][:, h], 1)))) for h in (A.h1, A.h2)]; m = A.medraw[t]; o = np.ones_like(m); bins = lambda v: np.eye(10)[np.minimum((rankdata(v) - 1) * 10 // len(v), 9).astype(int)]; ordd = ms(A.Y[A.ref(t)] - A.med[t])
        r2 = lambda X: float(1 - ms(d - X @ np.linalg.lstsq(X, d, rcond=None)[0]) / ms(d)); lab = {False: A.near(A.raw[k], False, True), True: A.near(A.y[k], False)}; e0, l0 = A.rate(A.raw[k], t, 'one_raw'); e1, l1 = A.rate(A.y[k], t, 'one'); f0, f1 = fam(k, lab[False]), fam(k, lab[True]); d0, d1 = np.sqrt(ms(d)), np.sqrt(ms(res[k][0]))
        rows.append(dict(control=k, own_type=t, anchor_shift_H1=a1, anchor_shift_H2=a2, anchor_genes_residual_sd=float(res[k][0][A.h1].std()), extreme_rate_before=e0[0], limit_before=l0, extreme_rate_after=e1[0], limit_after=l1, neighbours_before=OD.counts(lab[False][0]), neighbours_after=OD.counts(lab[True][0]), family_before=f0, family_after=f1, distance_before=d0, distance_after=d1, ordinary_distance_median=float(np.sqrt(np.median(ordd))), ordinary_distance_q95=float(np.sqrt(np.quantile(ordd, .95))),
                         explained_by_anchor=float(1 - ms(d - a1) / ms(d)), explained_by_best_constant=float(d.mean() ** 2 / ms(d)), explained_by_line_on_level=r2(np.column_stack([o, m])), explained_plus_GC_length_level_bins=r2(np.column_stack([m, bins(m), bins(A.cov[0]), bins(A.cov[1])])), rank_extreme_rate_before=A.rate(A.raw[k], t, 'ranks')[0][0], rank_extreme_rate_after=A.rate(A.y[k], t, 'ranks')[0][0], passed=bool(e1[0] <= l1 and f1 >= f0 and d1 < d0)))
    HA = save(pd.DataFrame(rows), 'vendor_A_housekeeping_anchor'); print(HA.T.to_string(), flush=True)
    # residual agreement between controls, on several gene groups; residuals recomputed on all shared genes for the wider groups
    AV = {**W['V'], **W['OLD']}; allg = np.flatnonzero(~np.any([np.isnan(v[0]) for v, _ in AV.values()], 0)); Yall = A.lg(W['T'][:, allg]); Yall = Yall - np.median(Yall[:, np.searchsorted(allg, A.u[A.h1])], 1, keepdims=True); rall, by, tyg = {}, {}, {}
    for n, (v, t) in AV.items(): x = A.lg(v[0, allg]); g_ = SHORT(n) if n in W['V'] else 'older ' + OGRP(n); by.setdefault(g_, []).append(x - np.median(x[np.searchsorted(allg, A.u[A.h1])]) - np.median(Yall[A.ref(t)], 0)); tyg[g_] = t
    rall = {k: np.mean(v, 0) for k, v in by.items()}; pan = W['panel'][allg]; rob = np.isin(allg, A.u); rng = np.random.default_rng([SEED, 92]); IDX = {k: np.flatnonzero(A.ref(t)) for k, t in tyg.items()}; trip = {k: rng.choice(IDX[k], 300) for k in tyg}; N0 = {k: A.Y[trip[k]] - np.median(A.Y[A.ref(tyg[k])], 0) for k in tyg}; rows = []
    from itertools import combinations
    for a, b in combinations(rall, 2):
        base = np.array([spearmanr(x, y)[0] for x, y in zip(N0[a], N0[b])])
        for nm, m in [('assay-robust', rob), ('all shared genes', np.ones(len(allg), bool)), ('Caris panel genes', pan), ('off-panel genes', ~pan)]: rows.append(dict(pair=f'{a} / {b}', tumours=f'{len(by[a])} / {len(by[b])}', genes=nm, n=int(m.sum()), spearman=spearmanr(rall[a][m], rall[b][m])[0], pearson=pearsonr(rall[a][m], rall[b][m])[0], **(dict(ordinary_TCGA_pairs_median=np.median(base), ordinary_TCGA_pairs_q95=np.quantile(base, .95)) if nm == 'assay-robust' else {})))
    RC = save(pd.DataFrame(rows), 'vendor_B_residual_correlation'); print(RC.to_string(), flush=True)
    # B on the two hybrid controls, each corrected by the other, with the no-vendor baseline. The older-assay row is descriptive
    rows, base = [], []; oldm = np.mean([v for k, v in rall.items() if k.startswith('older')], 0)[np.searchsorted(allg, A.u)][None]
    for k in K:
        t = ty[k]; a = [j for j in K if j != k][0]; before = A.rate(A.y[k], t, 'ranks'); nb0 = A.near(A.y[k], True); d0 = ms(res[k][0]); r0 = 1 - ms(N0[k] - N0[a]) / ms(N0[k]); er0 = np.concatenate([A.rate((A.Y[trip[k]] - N0[a])[i:i + 50], t, 'ranks')[0] for i in range(0, 300, 50)]); base.append(dict(held_out_type=t, variant=BIAS1, pairs=300, removed_median=np.median(r0), removed_q95=np.quantile(r0, .95), extreme_rate_median=np.median(er0)))
        for how, src, bi in [(BIAS1, a, res[a]), ('older assay, mean of 3 tumour types (descriptive)', 'older assay', oldm)]:
            x = A.y[k] - bi; e, lim = A.rate(x, t, 'ranks'); nb = A.near(x, True); d1 = ms((res[k] - bi)[0]); rem = 1 - d1 / d0; f0, f1 = fam(k, nb0), fam(k, nb)
            rows.append(dict(held_out=k, bias_from=src, variant=how, extreme_rate_before=before[0][0], extreme_rate_after=e[0], limit=lim, log_space_extreme_rate_before=A.rate(A.y[k], t, 'diff')[0][0], log_space_extreme_rate_after=A.rate(x, t, 'diff')[0][0], neighbours_before=OD.counts(nb0[0]), neighbours_after=OD.counts(nb[0]), family_before=f0, family_after=f1, distance_before=np.sqrt(d0), distance_after=np.sqrt(d1), share_of_deviation_removed=rem, baseline_removed_median=np.median(r0), baseline_removed_q95=np.quantile(r0, .95), corr_bias_vs_heldout=pearsonr(bi[0], res[k][0])[0], P1=bool(e[0] <= lim), P2=bool(f1 >= f0), P3=bool(d1 < d0 and rem > np.quantile(r0, .95))))
    VB = pd.DataFrame(rows); VB['passed'] = VB.P1 & VB.P2 & VB.P3; save(VB, 'vendor_B_leave_one_out'); save(pd.DataFrame(base), 'vendor_B_no_vendor_baseline'); print(VB.T.to_string(), flush=True); print(base, flush=True)
    # N1: does the idea work where the kit is shared and references are plentiful?
    rows = []
    for n in ['Exceptional Responders', 'TCGA FFPE paired']:
        c = W['C'][n]; ts = c['type']; Z = A.anchor(A.lg(c['v'][:, A.u])); md = {t: np.median(A.Y[A.ref(t)], 0) for t in set(ts)}; R_ = Z - np.array([md[t] for t in ts]); rg = np.random.default_rng([SEED, 93])
        for _ in range(200):
            while True:
                i, a, b = rg.choice(len(ts), 3, replace=False)
                if len({ts[i], ts[a], ts[b]}) == 3: break
            bi = A.bias(R_[[a]], R_[[b]], BIAS[1]); e0, lim = A.rate(Z[[i]], ts[i], 'ranks'); e1 = A.rate(Z[[i]] - bi, ts[i], 'ranks')[0]; rows.append(dict(dataset=n, held_out_type=ts[i], extreme_rate_before=e0[0], extreme_rate_after=e1[0], limit=lim, removed=1 - ms(R_[i] - bi[0]) / ms(R_[i]), training_corr=pearsonr(R_[a], R_[b])[0], P1=bool(e1[0] <= lim), P1_before=bool(e0[0] <= lim)))
    N1 = save(pd.DataFrame(rows), 'vendor_N1_other_kits_triples'); print(N1.groupby('dataset')[['extreme_rate_before', 'extreme_rate_after', 'removed', 'training_corr', 'P1', 'P1_before']].agg('mean').to_string(), flush=True)
    # X2: added after the first failure
    (O / 'vendor_X1_single_control.tsv').unlink(missing_ok=True); rows = []       # that test is now B itself
    for n in ['Exceptional Responders', 'TCGA FFPE paired']:
        c = W['C'][n]; ts = c['type']; Z = A.anchor(A.lg(c['v'][:, A.u])); R_ = Z - np.array([np.median(A.Y[A.ref(t)], 0) for t in ts]); rg = np.random.default_rng([SEED, 94])
        for kk in [0, 2, 5, 10, 20, 30, 1]:
            for _ in range(1 if kk == 0 else 3):
                for i in range(len(ts)):
                    pool = np.flatnonzero(ts != ts[i])
                    if len(pool) < kk: continue
                    if kk: q = R_[rg.choice(pool, kk, replace=False)]; r_ = 1 if kk == 1 else max(float(np.corrcoef(q)[np.triu_indices(kk, 1)].mean()), 0); bi = q.mean(0) * kk * r_ / (1 + (kk - 1) * r_)
                    else: bi = 0
                    e, lim = A.rate(Z[[i]] - bi, ts[i], 'ranks'); rows.append(dict(dataset=n, controls=kk, extreme_rate=e[0], limit=lim, P1=bool(e[0] <= lim)))
    X2 = pd.DataFrame(rows).groupby(['dataset', 'controls']).agg(tests=('P1', 'size'), median_extreme_rate=('extreme_rate', 'median'), share_passing_P1=('P1', 'mean')).reset_index(); save(X2, 'vendor_X2_controls_needed'); print(X2.to_string(), flush=True)
    prim = VB[VB.variant == BIAS1]; S['vendor'] = dict(genes=len(A.u), anchors_H1=[str(x) for x in A.g[A.h1]], anchors_H2_found=len(A.h2), A_passed=bool(HA.passed.all()), B_passed=bool(prim.passed.all()), B_primary={r.held_out: dict(before=r.extreme_rate_before, after=r.extreme_rate_after, limit=r.limit, removed=r.share_of_deviation_removed, P1=r.P1, P2=r.P2, P3=r.P3) for r in prim.itertuples()}); say(json.dumps({k: v for k, v in S['vendor'].items() if k != 'anchors_H1'}, default=float))
    return A, HA, RC, VB, X2, res


def vendor_patient_quality(A, W, res):
    """after a failed validation: the extreme rate of the patient with the two-control bias, and nothing else"""
    R_ = np.vstack([res[k] for k in ('pancreatic', 'rectal')]); r = max(pearsonr(*R_)[0], 0); bi = R_.mean(0) * 2 * r / (1 + r); rows = []
    for t, v in W['PT'].items():
        y = A.anchor(A.lg(v[:, A.u]))
        for c, X in W['M'].items():
            ref = (A.Q2 @ rk(A.lg(X[:, A.u])).T).T; f = lambda x: extreme(place((A.Q2 @ rk(x).T).T, ref))[0]; rows.append(dict(table=t, reference=c, extreme_rate_before=f(y), extreme_rate_after=f(y - bi), ordinary_q95=np.quantile(extreme(loo_place(ref)), .95)))
    q = save(pd.DataFrame(rows), 'vendor_patient_quality'); print(q.to_string(), flush=True); return q


# ================================================================ SENSITIVITY ANALYSIS UNDER UNVALIDATED CORRECTIONS (protocol addendum 3)
CX1 = ['a anchor', 'b Caris hybrid', 'd1 pancreatic alone', 'd2 rectal alone', 'e generic capture', 'f level/GC/length', 'f-both', 'f2 control curve']
CXO = ['b x1.5', 'b x2', 'f x1.5', 'f x2', 's1 shuffled b', 's2 shuffled b', 's3 shuffled b', 'o older Caris']; CXA = ['none'] + CX1 + CXO; DECIDE = ['a anchor', 'b Caris hybrid', 'e generic capture', 'f level/GC/length', 'f-both', 'f2 control curve']
CTR = {'pancreatic': 'PAAD', 'rectal': 'READ/COAD'}


class Remap:
    """one gene set and one reference set. Queries arrive as raw TPM; every correction ends in within-sample ranks."""
    def __init__(self, B, A, W, U, name, extra=None, generic='C4'):
        self.B, self.A, self.W, self.U, self.name, self.generic = B, A, W, U, name, generic; self.lg = A.lg; self.anc = np.searchsorted(U, A.u[A.h1]); assert (U[self.anc] == A.u[A.h1]).all()
        Rw, lab = W['T'][:, U], W['labels'].astype(object)
        if extra is not None: Rw, lab = np.concatenate([Rw] + [v[:, U] for v, _ in extra]), np.concatenate([lab] + [l for _, l in extra])
        self.labels = lab; self.ref = self.an(self.lg(Rw)); T_ = self.ref[:len(W['T'])]; L0 = W['labels']; self.pan = np.mean([T_[L0 == t].mean(0) for t in sorted(set(L0))], 0); self.med = {k: np.median(T_[np.isin(L0, t.split('/'))], 0) for k, t in CTR.items()}
        self.cy = {SHORT(n): self.an(self.lg(v[:, U]))[0] for n, (v, _) in W['V'].items()}; self.res = {k: self.cy[k] - self.med[k] for k in CTR}; q = {}
        for n, (v, t) in W['OLD'].items(): q.setdefault(OGRP(n), []).append(self.an(self.lg(v[:, U]))[0] - np.median(T_[np.isin(L0, t.split('/'))], 0))
        self.old = {k: np.mean(v, 0) for k, v in q.items()}
        cov = W['cov'].iloc[U]; z = lambda v: np.nan_to_num(v, nan=np.nanmedian(v)); bins = lambda v: np.eye(10)[np.minimum((rankdata(v) - 1) * 10 // len(v), 9).astype(int)]; self.lev = np.minimum((rankdata(self.pan) - 1) * 10 // len(U), 9).astype(int)
        self.X = np.column_stack([self.pan, bins(self.pan), bins(z(cov.gc.to_numpy(float))), bins(z(np.log(cov.exon_union.to_numpy(float))))]); self.cache = {}; self.gshift = {}
    def an(self, y): return y - np.median(y[:, self.anc], 1, keepdims=True)
    def fit(self, d, m): X = self.X[m]; return (d @ X) @ np.linalg.pinv(X.T @ X) @ X.T
    def comb(self, ks, src=None):
        q = np.array([(src or self.res)[k] for k in ks]); n = len(q); c = np.corrcoef(q); r = max(float(c[np.triu_indices(n, 1)].mean()), 0) if n > 1 else 1; return q.mean(0) * n * r / (1 + (n - 1) * r)
    def bias(self, cor, leave, group):
        """per-gene amount to subtract, or None where the correction depends on the query itself or cannot be built"""
        K = [k for k in CTR if k != leave]; one = {'d1 pancreatic alone': 'pancreatic', 'd2 rectal alone': 'rectal'}; b = lambda: self.comb(K)
        if cor in ('none', 'a anchor'): return np.zeros(len(self.U))
        if cor.startswith('b'): return b() * {'b Caris hybrid': 1, 'b x1.5': 1.5, 'b x2': 2}[cor]
        if cor == 'o older Caris': return self.comb([k for k in self.old if k != leave], self.old)
        if cor in one: return None if one[cor] == leave else self.res[one[cor]]
        if cor == 'f2 control curve': return np.mean([self.fit(self.res[k][None], np.ones(len(self.U), bool))[0] for k in K], 0)
        if cor.startswith('s'):
            rng = np.random.default_rng([SEED, 100, int(cor[1])]); v = b().copy()
            for l in range(10): i = np.flatnonzero(self.lev == l); v[i] = v[rng.permutation(i)]
            return v
        if cor == 'e generic capture':                                    # all genes: mean over vendor groups of (sample minus own-type mean)
            if not self.gshift:
                T_ = self.ref[:len(self.W['T'])]; L0 = self.W['labels']; cen = {t: T_[L0 == t].mean(0) for t in set(L0)}
                for n, c in self.W['C'].items(): self.gshift[n] = (c['group'], (self.an_nan(self.lg(c['v'][:, self.U])) - np.array([np.mean([cen[q] for q in t.split('/')], 0) for t in c['type']])).mean(0))
            by = {}; [by.setdefault(g, []).append(v) for g, v in self.gshift.values() if g != group]; return np.nan_to_num(np.nanmean([np.nanmean(v, 0) for v in by.values()], 0))
        raise KeyError(cor)
    def an_nan(self, y): return y - np.nanmedian(y[:, self.anc], 1, keepdims=True)
    def pair(self, raw, cor, leave=None, group=None):
        """(query ranks, reference ranks, key of the reference, gene mask), or None"""
        m = ~np.isnan(raw[0]); y = self.an_nan(self.lg(raw)); key = (m.tobytes() if not m.all() else 'full', 'plain')
        if cor == 'e generic capture' and self.generic == 'C4':
            B = self.B; loc = np.searchsorted(B.u, self.U); assert (B.u[loc] == self.U).all(); mb = np.zeros(len(B.u), bool); mb[loc[m]] = True; c = B.learn('C4 shrunken shift + 10 directions', (group,) if group else ())
            put = lambda v: (lambda o: (o.__setitem__((slice(None), loc[m]), normal_score(v[:, m])), o)[1])(np.full((len(v), len(B.u)), np.nan)); key = (key[0], 'C4', group)
            if key not in self.cache: self.cache[key] = B.apply(put(self.ref), c, mb, True)
            return B.apply(put(y), c, mb), self.cache[key], key, m
        if cor.startswith('f') and cor != 'f2 control curve': x = y[:, m] - self.fit(y[:, m] - self.pan[m], m) * {'f level/GC/length': 1, 'f-both': 1, 'f x1.5': 1.5, 'f x2': 2}[cor]
        else:
            b = self.bias(cor, leave, group)
            if b is None: return None
            x = y[:, m] - b[m]
        if cor == 'f-both':
            key = (key[0], 'f')
            if key not in self.cache: self.cache[key] = rk(self.ref[:, m] - self.fit(self.ref[:, m] - self.pan[m], m))
        elif key not in self.cache: self.cache[key] = rk(self.ref[:, m])
        return rk(x), self.cache[key], key, m
    def drop(self):
        for k in [k for k in self.cache if not (isinstance(k, tuple) and k[0] == 'full' and k[1:] in (('plain',), ('f',), ('C4', None)))]: del self.cache[k]
    def near(self, raw, cor, leave=None, group=None, self_=None):
        p = self.pair(raw, cor, leave, group)
        if p is None: return None
        q, R_, key, m = p; d = OD.sqd(q, R_)
        if self_ is not None: d[np.arange(len(d)), self_] = np.inf
        return d, q, R_, key
    def loo(self, key, R_):
        k = ('loo', key)
        if k not in self.cache: d = OD.sqd(R_, R_); np.fill_diagonal(d, np.inf); self.cache[k] = np.sqrt(np.partition(d, 14, 1)[:, 14])
        return self.cache[k]


def extra_classes(W):
    """meningiomas and cancers of unknown primary, assembled from the same files as analysis/cup_meningioma_controls.py (its classes are built inside main and cannot be imported)"""
    CM = R / 'cup-meningioma'; bc = pd.read_csv(track(CM / 'GSE287322_RAW_COUNTS_allsamples.txt.gz'), sep='\t', index_col=0); cases = sorted(h['cases'][0]['submitter_id'] for h in json.loads(track(CM / 'CCG-CUPP_expression_files.json').read_text())['data']['hits'])
    ct = pd.DataFrame({c: pd.read_csv(track(CM / f'cupp_expression/{c}.star_gene_counts.tsv'), sep='\t', skiprows=1).iloc[4:].set_index('gene_id').tpm_unstranded for c in cases}); ct = ct[~ct.index.str.contains('_PAR_Y')]; tpm = lambda v: v / np.nansum(v, 1, keepdims=True) * 1e6
    g = tpm(W['align'](bc, W['bysym'], True)); u = tpm(W['align'](ct, W['byens'])); lab = lambda n, l: np.repeat(l, n).astype(object); return [(v, lab(len(v), 'MENINGIOMA')) for v in [*W['men'].values(), g]] + [(u, lab(len(u), 'CUP'))]


def remap(B, A, W):
    lb = W['labels']; miss = np.any([np.isnan(v[0]) for v, _ in {**W['V'], **W['OLD']}.values()], 0); X = extra_classes(W); meas = np.all([~np.isnan(v).any(0) for v, _ in X], 0); rob = np.zeros(len(miss), bool); rob[A.u] = True; keep = ~miss; must = np.zeros(len(miss), bool); must[A.u[A.h1]] = True; meas2 = meas | must
    X = [(np.where(np.isnan(v), 0, v), l) for v, l in X]; S['sensitivity'] = Z = dict(label='SENSITIVITY ANALYSIS UNDER UNVALIDATED CORRECTIONS', reference_sizes={'TCGA': len(lb), 'MENINGIOMA': int(sum((l == 'MENINGIOMA').sum() for _, l in X)), 'CUP': int(sum((l == 'CUP').sum() for _, l in X))}, anchor_genes_not_measured_in_meningioma_or_CUP=int((must & ~meas).sum()))
    MP = {'M1 TCGA, assay-robust genes': (rob, None, 'C4'), 'M2 TCGA, all genes': (keep, None, 'mean'), 'M3 TCGA + meningioma + CUP, assay-robust genes': (rob & meas2, X, 'C4'), 'M4 TCGA + meningioma + CUP, all genes': (keep & meas2, X, 'mean')}
    rng = np.random.default_rng([SEED, 101]); other = np.concatenate([np.sort(rng.choice(np.flatnonzero(lb == t), 10, replace=False)) for t in sorted(set(lb)) if t != 'MESO']); im = np.flatnonzero(lb == 'MESO'); rows, crow, spr = [], [], []
    TT = {'PAAD': ['PAAD'], 'COAD/READ': ['COAD', 'READ'], 'LUAD': ['LUAD']}; CEN = ['MESO', 'SARC', 'LUAD', 'LUSC', 'BLCA', 'PAAD']
    GRP = [('patient, Salmon', W['PT']['salmon'], None, None, None, None), ('patient, vendor', W['PT']['vendor'], None, None, None, None)] + [('Caris ' + SHORT(n), v, SHORT(n), None, None, [t]) for n, (v, t) in W['V'].items()] + [('Caris ' + SHORT(n), v, OGRP(n), None, None, [t]) for n, (v, t) in W['OLD'].items()] + [('held-out: ' + n, c['v'], None, c['group'], None, c['type']) for n, c in W['C'].items()] + [('TCGA, 32 other types', W['T'][other], None, None, other, lb[other]), ('TCGA mesothelioma', W['T'][im], None, None, im, lb[im])] + [('external mesothelioma: ' + k, W['M'][k], None, None, None, np.repeat('MESO', len(W['M'][k]))) for k in ['MESOMICS', 'GSE327166']] + [('NCI mesothelioma, hybrid selection', np.nan_to_num(W['NCI']), None, None, None, np.repeat('MESO', len(W['NCI'])))]
    for mn, (mask, ex, gen) in MP.items():
        U = np.flatnonzero(mask); RM = Remap(B, A, W, U, mn, ex, gen); L = RM.labels; Z.setdefault('genes', {})[mn] = len(U)
        for g, v, leave, group, self_, ty in GRP:
            v = v[:, U]; q0 = None; before = None; single = len(v) == 1
            for cor in CXA:
                p = RM.near(v, cor, leave, group, self_)
                if p is None: continue
                d, q, R_, key = p; o = np.argsort(d, 1, kind='stable'); N = L[o[:, :15]]; nm = (N == 'MESO').sum(1); top = np.array([pd.Series(n).value_counts().index[0] for n in N])
                if cor == 'none': q0, before = q, (nm, top)
                if single:
                    dd = np.sqrt(d[0]); lo = RM.loo(key, R_); lab_ = L[o[0]]; cen = {c: float(np.sqrt(((q[0].astype(float) - R_[L == c].mean(0, dtype=float)) ** 2).sum())) for c in sorted(set(L))}; rank = sorted(cen, key=cen.get); d15 = dd[o[0, 14]]; nn_ = int(np.flatnonzero(lab_ != 'MESO')[0]); fm = np.flatnonzero(lab_ == 'MESO')[0]
                    rows.append(dict(map=mn, sample=g, correction=cor, neighbours=OD.counts(N[0]), n_MESO=int(nm[0]), top=top[0], rank_first_nonMESO=nn_ + 1, first_nonMESO=lab_[nn_], rank_first_MESO=int(fm) + 1, d15=d15, percentile_among_reference=100 * np.mean(lo <= d15), d15_over_reference_median=d15 / np.median(lo), d15_over_reference_max=d15 / lo.max(), d15_over_MESO_median=d15 / np.median(lo[L == 'MESO']), nearest_centroid=rank[0], second_centroid=rank[1], **{f'centroid_{c}': cen[c] for c in CEN}, moved_by=float(np.sqrt(((q[0].astype(float) - q0[0]) ** 2).sum()))))
                else:
                    own = np.array([str(t) for t in ty]); mv = (nm >= 8) & (before[0] < 8); tr = {}
                    for t, ts in TT.items(): el = np.array([not set(w.split('/')) & set(ts + (['LUSC'] if t == 'LUAD' else [])) for w in own]); tr[t] = (int((np.isin(top, ts) & ~np.isin(before[1], ts) & el).sum()), int(el.sum()))
                    ok_ = np.array([a in w.split('/') for a, w in zip(top, own)]); crow.append(dict(map=mn, group=g, correction=cor, n=len(v), MESO_majority_before=int((before[0] >= 8).sum()), MESO_majority_after=int((nm >= 8).sum()), moved_onto_MESO=int(mv.sum()), any_MESO_neighbour=int((nm > 0).sum()), kept_MESO_majority=int(((nm >= 8) & (before[0] >= 8)).sum()), own_type_commonest=int(ok_.sum()), **{f'moved_onto_{t}': a for t, (a, _) in tr.items()}, **{f'eligible_{t}': b for t, (_, b) in tr.items()}, moved_types=OD.counts(own[mv]) if mv.any() else ''))
            RM.drop()
        if mn.startswith('M1'):                                          # the other two distances, patient and Caris controls only
            sp = OD.Space(W['T'][:, U], np.ones(len(U), bool), lb)
            for g, v, leave, group, _, _ in GRP[:5]:
                for cor in [c for c in CXA if c not in ('e generic capture', 'f-both')]:
                    p = RM.pair(v[:, U], cor, leave, group)
                    if p is None: continue
                    qq = sp.query(p[0])
                    for k in ['var2000', 'pca50']: spr.append(dict(map=mn, space=k, sample=g, correction=cor, neighbours=OD.counts(qq[k]['lab'][0]), n_MESO=int(qq[k]['n_meso'][0]), d15=qq[k]['d15'][0], percentile_among_reference=qq[k]['pct'][0]))
            del sp; EX = exploratory(B, A, W, RM); reverse(W, RM)
        say('remap', mn, len(U), 'genes'); del RM
    P = save(pd.DataFrame(rows), 'sensitivity_neighbours'); C = save(pd.DataFrame(crow), 'sensitivity_control_groups'); SP_ = save(pd.DataFrame(spr), 'sensitivity_other_distances')
    # rates over pooled control sets, and the verdict
    C['pool'] = np.where(C.group.str.startswith('held-out'), 'held-out capture/FFPE, not mesothelioma', np.where(C.group.str.startswith('external'), 'external mesothelioma', C.group)); num = ['n', 'MESO_majority_before', 'MESO_majority_after', 'moved_onto_MESO', 'any_MESO_neighbour', 'kept_MESO_majority', 'own_type_commonest'] + [f'{a}_{t}' for t in TT for a in ('moved_onto', 'eligible')]
    Q = C.groupby(['map', 'pool', 'correction'], sort=False)[num].sum().reset_index(); Q['share_moved_onto_MESO'] = Q.moved_onto_MESO / Q.n; Q['share_kept_MESO'] = Q.kept_MESO_majority / Q.MESO_majority_before.replace(0, np.nan); Q['share_own_type'] = Q.own_type_commonest / Q.n
    for t in TT: Q[f'share_moved_onto_{t}'] = Q[f'moved_onto_{t}'] / Q[f'eligible_{t}']
    save(Q, 'sensitivity_control_rates'); Z['verdict'] = sensitivity_verdict(P, Q)
    print(P.drop(columns=[c for c in P if c.startswith('centroid')]).to_string(), flush=True); print(P[P['sample'].str.startswith('patient')][['map', 'sample', 'correction', 'nearest_centroid', 'second_centroid'] + [f'centroid_{c}' for c in CEN]].to_string(), flush=True); print(Q.to_string(), flush=True); print(SP_.to_string(), flush=True); say(json.dumps(Z, default=float)); return P, Q, EX


def sensitivity_verdict(P, Q):
    V = {}
    for mn in P['map'].unique():
        p, q, NONM = P[P['map'] == mn], Q[Q['map'] == mn], ['held-out capture/FFPE, not mesothelioma', 'TCGA, 32 other types']; pt = p[p['sample'].str.startswith('patient')]; low = pt[pt.correction.isin(CX1) & (pt.n_MESO < 8)]; w = q[q.pool.isin(NONM) & q.correction.isin(CX1)].share_moved_onto_MESO.max(); cc = p[p['sample'].str.startswith('Caris')]; cb = cc[cc.correction == 'none'].set_index('sample').n_MESO; cm = [(r_.sample, r_.correction) for r_ in cc[cc.correction.isin(CX1)].itertuples() if r_.n_MESO >= 8 and cb[r_.sample] < 8]
        kept = q[q.pool == 'external mesothelioma'].set_index('correction').share_kept_MESO; bad = [(r_.sample, r_.correction) for r_ in low.itertuples() if r_.correction in DECIDE and kept[r_.correction] >= .8]; w2 = q[q.pool.isin(NONM) & q.correction.isin(DECIDE)].share_moved_onto_MESO.max()
        v = 'HOLDS' if low.empty and w <= .05 and not cm else 'DOES NOT HOLD' if bad or w2 > .2 else 'AMBIGUOUS'; V[mn] = dict(verdict=v, patient_lowest_MESO_x1=int(pt[pt.correction.isin(CX1)].n_MESO.min()), patient_lost_under=[(r_.sample, r_.correction, int(r_.n_MESO)) for r_ in low.itertuples()], worst_share_of_nonmesothelioma_moved_onto_MESO=float(w), Caris_controls_moved_onto_MESO=cm, external_mesothelioma_kept=kept[CX1].round(3).to_dict())
    return V


def reverse(W, RM):
    """Y1: add the estimated Caris bias to ordinary tumours that are not mesothelioma"""
    lb = W['labels']; io = np.flatnonzero(lb != 'MESO'); R_ = rk(RM.ref); rows = []; base = None
    for nm, b in [('nothing added', 0), ('Caris hybrid bias, 2 controls', RM.bias('b Caris hybrid', None, None)), ('Caris older-assay bias, 3 tumour types', RM.bias('o older Caris', None, None)), ('Caris hybrid bias x2', RM.bias('b x2', None, None))] + [(k + ' control alone', RM.res[k]) for k in CTR]:
        n = []
        for i in range(0, len(io), 500):
            j = io[i:i + 500]; d = OD.sqd(rk(RM.ref[j] + b), R_); d[np.arange(len(j)), j] = np.inf; n.append((lb[np.argsort(d, 1, kind='stable')[:, :15]] == 'MESO').sum(1))
        n = np.concatenate(n); base = n if base is None else base; mv = (n >= 8) & (base < 8); rows.append(dict(added=nm, tumours=len(io), MESO_majority=int((n >= 8).sum()), newly_acquired=int(mv.sum()), all_15_MESO=int((n == 15).sum()), any_MESO_neighbour=int((n > 0).sum()), newly_acquired_types=OD.counts(lb[io][mv]) if mv.any() else '', majority_types=OD.counts(lb[io][n >= 8]) if (n >= 8).any() else ''))
    Y = save(pd.DataFrame(rows), 'sensitivity_reverse_test'); print(Y.to_string(), flush=True); S['sensitivity']['reverse_test'] = Y.to_dict('records')


def exploratory(B, A, W, RM):
    """scores under each x1 correction, only to show how wide the range is"""
    U = RM.U; g = W['genes'][U]; ix = {x: i for i, x in enumerate(g)}; H = B.HLall; f = lambda k: rk(RM.an(RM.lg(W['M'][k][:, U]))); t = [ttest_ind(f(k)[np.asarray(H[k]) == 'Epithelioid'], f(k)[np.isin(H[k], ['Biphasic', 'Sarcomatoid'])]).statistic for k in ('TCGA', 'MESOMICS')]
    cmb = np.where(np.sign(t[0]) == np.sign(t[1]), np.sign(t[0]) * np.minimum(abs(t[0]), abs(t[1])), 0); o = np.argsort(cmb); ep, sa = o[-100:], o[:100]; tis = np.array([ix[W['al'](x)] for x in TIS if W['al'](x) in ix]); nm = {x: ix[x] for x in ix}; pos, neg = [np.array([nm[B.g[i]] for i in s if B.g[i] in nm]) for s in (B.pos, B.neg)]
    SC = {'TEAD score': lambda r: r[:, pos].mean(1) - r[:, neg].mean(1), 'TEAD positive half': lambda r: r[:, pos].mean(1), 'TEAD negative half': lambda r: r[:, neg].mean(1), 'TIS18 (off-panel genes)': lambda r: r[:, tis].mean(1), 'epithelioid minus sarcomatoid': lambda r: r[:, ep].mean(1) - r[:, sa].mean(1)}; S['sensitivity']['exploratory_genes'] = dict(TIS18=len(tis), axis=200, heldout_axis_AUC=float((lambda s, h: mannwhitneyu(s[h == 'Epithelioid'], s[h == 'Sarcomatoid']).statistic / ((h == 'Epithelioid').sum() * (h == 'Sarcomatoid').sum()))(SC['epithelioid minus sarcomatoid'](f('GSE327166')), np.asarray(H['GSE327166']))))
    rng = np.random.default_rng([SEED, 102]); sel = {k: np.sort(rng.choice(len(W['M'][k]), 10, replace=False)) for k in W['M']}; rows = []; Qs = [('patient, Salmon', W['PT']['salmon'], None), ('patient, vendor', W['PT']['vendor'], None)] + [('Caris ' + SHORT(n), v, SHORT(n)) for n, (v, _) in W['V'].items()] + [('Caris ' + SHORT(n), v, OGRP(n)) for n, (v, _) in W['OLD'].items()]; W['axis'] = (g[ep], g[sa])
    for cor in ['none'] + CX1:
        for k, X in W['M'].items():
            if cor == 'e generic capture': r0 = B.apply; full = RM.pair(X[:, U], 'e generic capture')[0]; c = B.learn('C4 shrunken shift + 10 directions'); loc = np.searchsorted(B.u, U); mb = np.zeros(len(B.u), bool); mb[loc] = True; y = np.full((len(X), len(B.u)), np.nan); y[:, loc] = normal_score(RM.an(RM.lg(X[:, U]))); ref = B.apply(y, c, mb, True)
            elif cor == 'f-both': ref = full = RM.pair(X[:, U], cor)[0]
            else: ref = f(k); full = RM.pair(X[:, U], cor)[0]
            for s, fn in SC.items():
                a, b = fn(ref), fn(full)
                for n, v, leave in Qs:
                    p = RM.pair(v[:, U], cor, leave)
                    if p is not None: rows.append(dict(score=s, cohort=k, sample=n, group='Caris older assay, 12 tumours' if 'older' in n else n, correction=cor, percentile=100 * np.mean(a < fn(p[0])[0])))
                for i in sel[k]: rows.append(dict(score=s, cohort=k, sample=f'{k} {i}', group='30 ordinary mesotheliomas', correction=cor, percentile=100 * np.mean(np.delete(a, i) < b[i])))
    E_ = save(pd.DataFrame(rows), 'sensitivity_exploratory_scores'); w = E_.groupby(['score', 'cohort', 'group', 'sample']).percentile.agg(['min', 'max']).reset_index(); w['width'] = w['max'] - w['min']; u = E_[E_.correction == 'none'].set_index(['score', 'cohort', 'sample']).percentile; w['uncorrected'] = [u[r_.score, r_.cohort, r_.sample] for r_ in w.itertuples()]
    R_ = w.groupby(['score', 'cohort', 'group']).agg(samples=('width', 'size'), uncorrected_median=('uncorrected', 'median'), lowest=('min', 'min'), highest=('max', 'max'), median_width=('width', 'median'), widest=('width', 'max')).reset_index(); save(R_, 'sensitivity_exploratory_ranges'); print(R_.to_string(), flush=True); return R_


# ================================================================ NCI mesothelioma cohort labelled hybrid selection (protocol addendum 4)
def nci(B, A, W):
    lb, ph, Nv, g = W['labels'], W['npheno'], W['NCI'], W['genes']; Z = S['NCI'] = {}; have = ~np.isnan(Nv).any(0); Z['genes_measured'] = int(have.sum())
    # N1 chemistry: shares, then the per-gene shift
    v, sym = W['nraw']; ln = pd.read_csv(track(ROOT / 'results/lineage-sensitivity/reference_gene_lengths.tsv'), sep='\t').drop_duplicates('gene').set_index('gene').exon_union; h = pd.read_csv(R / 'hgnc_complete_set.txt', sep='\t', low_memory=False).drop_duplicates('symbol').set_index('symbol'); lg_ = h.locus_group
    def shares(tpm, s):
        s = pd.Index(s); c = s.map(lg_).to_numpy(); mt = s.str.startswith('MT-'); pc = (c == 'protein-coding gene') & ~mt; q = lambda m, d: tpm[:, m].sum(1) / tpm[:, d].sum(1); hi = s.map(h.gene_group).to_series().astype(str).str.contains('histone', case=False).to_numpy() & pc; pan = np.isin(s, list(set(g[W['panel']]))) & pc
        return dict(panel_of_coding=q(pan, pc), histone_of_coding=q(hi, pc), mito_coding_of_coding_and_mito=q(mt & (c == 'protein-coding gene'), pc | (mt & (c == 'protein-coding gene'))), noncoding_of_coding_and_noncoding=q((c == 'non-coding RNA') & ~mt, pc | ((c == 'non-coding RNA') & ~mt)))
    k = sym.map(ln).to_numpy(float); ok = ~np.isnan(k); sets = {'NCI mesothelioma': shares((v.to_numpy() / k[:, None])[ok].T, sym[ok])}; X = pd.read_csv(D / 'gdc_star_tpm.tsv.gz', sep='\t', index_col=0); F = pd.read_csv(D / 'gdc_files.tsv', sep='\t'); ok = X.gene_name.isin(ln.index).to_numpy()
    for n, q in [('TCGA frozen, polyA', F[(F.group == 'TCGA_pair') & (F.preservation != 'FFPE')]), ('TCGA FFPE, ribo-depleted', F[(F.group == 'TCGA_pair') & (F.preservation == 'FFPE')]), ('Exceptional Responders, FFPE capture', F[F.group == 'ER']), ('CMI, FFPE', F[F.group == 'CMI'])]: sets[n] = shares(X.loc[ok, q.file_id].to_numpy(float).T, X.gene_name[ok])
    CS = save(pd.DataFrame([dict(cohort=n, n=len(q['panel_of_coding']), **{f'{a}_{b}': np.quantile(x, z) for a, x in q.items() for b, z in [('q05', .05), ('median', .5), ('q95', .95)]}) for n, q in sets.items()]), 'nci_library_shares'); print(CS.T.to_string(), flush=True)
    ns = lambda x: normal_score(x); T_ = ns(W['T']); cen = {t: T_[lb == t].mean(0) for t in set(lb)}; sh = {n: (ns(c['v']) - (ns(W['P'][n]) if n in W['P'] else np.array([np.mean([cen[k] for k in t.split('/')], 0) for t in c['type']]))).mean(0) for n, c in W['C'].items()}; KN = ['Tempus paired pancreas', 'SU2C paired prostate', 'Exceptional Responders']; known = np.median([sh[k] for k in KN], 0)
    sh.update({'NCI mesothelioma': ns(Nv).mean(0) - cen['MESO'], 'MESOMICS': ns(W['M']['MESOMICS']).mean(0) - cen['MESO'], 'GSE327166': ns(W['M']['GSE327166']).mean(0) - cen['MESO'], **{n: ns(v_)[0] - np.mean([cen[q] for q in t.split('/')], 0) for n, (v_, t) in {**W['V'], **W['OLD']}.items()}, 'patient, Salmon': ns(W['PT']['salmon'])[0] - cen['MESO']}); rob = W['robust']; rows = []
    for n, d in sh.items():
        r_ = np.median([sh[k] for k in KN if k != n], 0) if n in KN else known; m = ~np.isnan(d) & ~np.isnan(r_); f = lambda a, b, q: spearmanr(a[q], b[q])[0]; rows.append(dict(cohort=n, kind=W['C'][n]['kind'] if n in W['C'] else '', genes=int(m.sum()), corr_with_known_capture_shift=f(d, r_, m), same_assay_robust_genes=f(d, r_, m & rob), corr_with_TCGA_FFPE_ribodepleted_shift=f(d, sh['TCGA FFPE paired'], m & ~np.isnan(sh['TCGA FFPE paired'])) if n != 'TCGA FFPE paired' else np.nan, corr_with_NCI_shift=f(d, sh['NCI mesothelioma'], m & have) if not n.startswith('NCI') else np.nan))
    SH = save(pd.DataFrame(rows), 'nci_capture_shift'); print(SH.to_string(), flush=True); c = SH.set_index('cohort').corr_with_known_capture_shift; Z['N1'] = dict(NCI=float(c['NCI mesothelioma']), MESOMICS=float(c['MESOMICS']), GSE327166=float(c['GSE327166']), capture_like=bool(c['NCI mesothelioma'] > max(c['MESOMICS'], c['GSE327166'])))
    # N2 true positives, N3 (i) distances to TCGA, on M1 and M2 genes
    miss = np.any([np.isnan(v_[0]) for v_, _ in {**W['V'], **W['OLD']}.values()], 0); must = np.zeros(len(g), bool); must[A.u[A.h1]] = True; rob = np.zeros(len(g), bool); rob[A.u] = True; Nz = np.nan_to_num(Nv); Z['anchor_genes_missing'] = int((must & ~have).sum()); per, tp, pos_ = [], [], []; allp = lambda x, q: float(100 * np.mean(np.asarray(x) <= q))
    for mn, U in [('M1 TCGA, assay-robust genes', np.flatnonzero(rob & (have | must))), ('M2 TCGA, all genes', np.flatnonzero(~miss & (have | must)))]:
        RM = Remap(B, A, W, U, mn, [(Nz, np.repeat('NCI MESO', len(Nz)).astype(object))]); L = RM.labels; nT = len(lb); tc = np.arange(len(L)) < nT; ci = np.flatnonzero(~tc); R_ = rk(RM.ref)
        def two(q, self_=None):
            """distances to the 15th TCGA and 15th NCI tumour, and neighbours in the TCGA map and in the map with NCI added"""
            d = OD.sqd(q, R_)
            if self_ is not None: d[np.arange(len(d)), self_] = np.inf
            o1 = np.argsort(d[:, :nT], 1, kind='stable')[:, :15]; o2 = np.argsort(d, 1, kind='stable')[:, :15]; return dict(TCGA=np.sqrt(np.partition(d[:, :nT], 14, 1)[:, 14]), NCI=np.sqrt(np.partition(d[:, nT:], 14, 1)[:, 14]), n1=L[o1], n2=L[o2])
        qn = two(R_[ci], ci); nm = (qn['n1'] == 'MESO').sum(1); per.append(pd.DataFrame(dict(map=mn, tumour=ph.index, site=ph.site.values, histology=ph.histology.values, n_MESO=nm, commonest=top(qn['n1']), d15_TCGA=qn['TCGA'], d15_NCI=qn['NCI'], n_NCI_when_added=(qn['n2'] == 'NCI MESO').sum(1))))
        for a, m in [('all', np.ones(len(ph), bool))] + [(f'{x} / {y}', ((ph.site == x) & (ph.histology == y)).to_numpy()) for x, y in ph[['site', 'histology']].drop_duplicates().itertuples(index=False)] + [(f'site {x}', (ph.site == x).to_numpy()) for x in ph.site.unique()]: tp.append(dict(map=mn, group=a, n=int(m.sum()), MESO_majority=int((nm[m] >= 8).sum()), share=float((nm[m] >= 8).mean()), median_n_MESO=float(np.median(nm[m])), wrong_label=OD.counts([t for t, z in zip(np.array(top(qn['n1']))[m], nm[m] < 8) if z]) if (nm[m] < 8).any() else ''))
        Q_ = {'patient, Salmon': W['PT']['salmon'], 'patient, vendor': W['PT']['vendor'], **{'Caris ' + SHORT(n): v_ for n, (v_, _) in {**W['V'], **W['OLD']}.items()}}
        for n, v_ in Q_.items(): q = two(rk(RM.an(RM.lg(v_[:, U])))); pos_.append(dict(map=mn, sample=n, d15_TCGA=q['TCGA'][0], pct_of_NCI_tumours_nearer_TCGA=allp(qn['TCGA'], q['TCGA'][0]), d15_NCI=q['NCI'][0], pct_of_NCI_tumours_nearer_NCI=allp(qn['NCI'], q['NCI'][0]), ratio_to_NCI_q95=q['NCI'][0] / np.quantile(qn['NCI'], .95), neighbours_TCGA=OD.counts(q['n1'][0]), neighbours_with_NCI_added=OD.counts(q['n2'][0])))
        for n, v_, s_ in [('TCGA mesothelioma', W['M']['TCGA'], np.flatnonzero(lb == 'MESO')), ('MESOMICS', W['M']['MESOMICS'], None), ('GSE327166', W['M']['GSE327166'], None)] + [(n, c_['v'], None) for n, c_ in W['C'].items()]:
            m = ~np.isnan(v_[0, U]); x = RM.an_nan(RM.lg(v_[:, U]))
            if not m.all():
                R0 = R_; R_ = rk(RM.ref[:, m]); q = two(rk(x[:, m]), s_); qr = two(R_[ci], ci); R_ = R0
            else: q, qr = two(rk(x), s_), qn
            pos_.append(dict(map=mn, sample=n, tumours=len(v_), d15_TCGA=np.median(q['TCGA']), pct_of_NCI_tumours_nearer_TCGA=allp(qr['TCGA'], np.median(q['TCGA'])), d15_NCI=np.median(q['NCI']), pct_of_NCI_tumours_nearer_NCI=allp(qr['NCI'], np.median(q['NCI'])), share_with_any_NCI_neighbour=float(((q['n2'] == 'NCI MESO').any(1)).mean()), share_NCI_majority=float(((q['n2'] == 'NCI MESO').sum(1) >= 8).mean()), share_NCI_or_MESO_majority=float((np.isin(q['n2'], ['NCI MESO', 'MESO']).sum(1) >= 8).mean())))
        del RM; say('nci', mn)
    TP, PO = save(pd.DataFrame(tp), 'nci_true_positive_rate'), save(pd.DataFrame(pos_), 'nci_patient_position'); save(pd.concat(per), 'nci_tumours'); print(TP.to_string(), flush=True); print(PO.to_string(), flush=True); Z['N2'] = {r_.map: dict(share=r_.share, adequate=bool(r_.share >= .8)) for r_ in TP[TP.group == 'all'].itertuples()}
    # N3 (iii) extreme rate against NCI
    m = B.mask(B.xN); Q = draws(np.random.default_rng([SEED, 110]), m.sum(), m[B.pos].sum(), m[B.neg].sum()); f = lambda x: (Q @ rk(x[:, m]).T).T; ref = f(B.xN); own = extreme(loo_place(ref)); rows = [dict(tumours='NCI, left out in turn', n=len(own), median=np.median(own), q95=np.quantile(own, .95))]
    for n, x in [('patient, Salmon', B.xPT['salmon']), ('patient, vendor', B.xPT['vendor'])] + [(k, x) for k, x in B.xM.items()]: e = extreme(place(f(x), ref)); rows.append(dict(tumours=n, n=len(e), median=np.median(e), q95=np.quantile(e, .95), pct_of_NCI_at_or_below=allp(own, np.median(e)), share_at_or_above_patient_salmon=float(np.mean(e >= rows[1]['median'])) if len(rows) > 1 else np.nan))
    ER = save(pd.DataFrame(rows), 'nci_extreme_rate'); print(ER.to_string(), flush=True)
    # N4 exploratory: percentile in NCI, uncorrected, with random sets
    u = B.u[m]; gg = g[u]; ix = {x: i for i, x in enumerate(gg)}; loc = lambda q: np.array([ix[x] for x in q if x in ix]); RN, RP = rk(B.xN[:, m]), {t: rk(x[:, m]) for t, x in B.xPT.items()}; dec = lambda x: np.minimum((rankdata(x) - 1) * 10 // len(x), 9).astype(int); e10, s10 = dec(np.log2(np.nan_to_num(Nv[:, u]) + 1).mean(0)), dec(np.nan_to_num(known[u])); pos, neg, tis, ep, sa = loc(B.g[B.pos]), loc(B.g[B.neg]), loc([W['al'](x) for x in TIS]), loc(W['axis'][0]), loc(W['axis'][1])
    SETS = {'TEAD score': (pos, neg, 1), 'TEAD positive half': (pos, None, 1), 'TEAD negative half': (neg, None, -1), 'TIS18 (off-panel genes)': (tis, None, -1), 'epithelioid minus sarcomatoid': (ep, sa, -1)}; rows, ctl = [], []; G = len(gg); widened = {}
    def sample(rng, s, st):
        out = np.empty((NDRAW, len(s)), int)
        for c in np.unique(st[s]):
            j = np.flatnonzero(st[s] == c); pool = np.flatnonzero(st == c)
            if len(pool) < 5 * len(j) and st is not None: pool = np.flatnonzero(e10 == e10[s[j[0]]]); widened[c] = len(j)
            out[:, j] = CR.draw(rng, pool, len(j), NDRAW)
        return out
    mat = lambda i, w: csr_matrix((np.full(i.size, w / i.shape[1]), i.ravel(), np.arange(0, i.size + 1, i.shape[1])), shape=(NDRAW, G))
    for a, (sn, (p_, n_, sg)) in enumerate(SETS.items()):
        one = lambda r: r[:, p_].mean(1) - (r[:, n_].mean(1) if n_ is not None else 0); r0 = one(RN); st = lambda x, q: (x - q.mean(0)) / q.std(0, ddof=1)
        for b, (nl, strat) in enumerate({'A size': np.zeros(G, int), 'B1 expression': e10, 'B2 expression+shift': e10 * 10 + s10}.items()):
            rng = np.random.default_rng([SEED, 111, a, b]); widened.clear(); M = mat(sample(rng, p_, strat), 1) - (mat(sample(rng, n_, strat), 1) if n_ is not None else csr_matrix((NDRAW, G))); dr = (M @ RN.T).T; n = len(dr)
            lo = lambda x: (x.sum(0) - x) / (n - 1); mu = lo(dr); sd = np.sqrt((((dr ** 2).sum(0) - dr ** 2) / (n - 1) - mu ** 2) * (n - 1) / (n - 2)); zc = (dr - mu) / sd; m0 = lo(r0); s0 = np.sqrt((((r0 ** 2).sum() - r0 ** 2) / (n - 1) - m0 ** 2) * (n - 1) / (n - 2)); z0 = (r0 - m0) / s0; pc = (1 + (sg * zc >= sg * z0[:, None]).sum(1)) / (NDRAW + 1); pce = (1 + (sg * loo_place(dr) >= sg * loo_place(r0[:, None])).sum(1)) / (NDRAW + 1)
            for t, r in RP.items():
                o = one(r); zp = st(o, r0)[0]; dq = (M @ r.T).T; zd = st(dq, dr)[0]; P0 = place(o[:, None], r0[:, None])[0, 0]; Pd = place(dq, dr)[0]; rows.append(dict(score=sn, null=nl, table=t, genes=len(p_) + (len(n_) if n_ is not None else 0), tested='high' if sg > 0 else 'low', percentile_in_NCI=P0, z_in_NCI=zp, p_z=(1 + (sg * zd >= sg * zp).sum()) / (NDRAW + 1), p_percentile=(1 + (sg * Pd >= sg * P0).sum()) / (NDRAW + 1), random_sets_beyond_95_5=float(extreme(Pd[None])[0]), set_genes_with_widened_pool=sum(widened.values()), NCI_tumours_with_p_z_05=float((pc <= .05).mean()), NCI_tumours_with_p_percentile_05=float((pce <= .05).mean())))
    EX = save(pd.DataFrame(rows), 'nci_exploratory_scores'); print(EX.to_string(), flush=True); say(json.dumps(Z, default=float)); return TP, PO, ER, EX


# ================================================================ figures
def sensitivity_figure(P, Q):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': INK, 'axes.titlesize': 10.5, 'axes.titlelocation': 'left', 'axes.titlecolor': INK, 'legend.frameon': False})
    C4 = {'mesothelioma': (OR, ['MESO']), 'lung (LUAD, LUSC)': (AQ, ['LUAD', 'LUSC']), 'digestive (pancreas, bowel, stomach, bile duct, liver)': (BL, ['PAAD', 'COAD', 'READ', 'STAD', 'ESCA', 'CHOL', 'LIHC']), 'other': ('#c9c9c9', None)}
    lab = {'none': 'no correction', 'a anchor': 'housekeeping anchor', 'b Caris hybrid': 'Caris bias, 2 controls', 'o older Caris': 'older Caris assay bias', 'd1 pancreatic alone': 'pancreatic control alone', 'd2 rectal alone': 'rectal control alone', 'e generic capture': 'generic capture correction', 'f level/GC/length': 'level, GC, length', 'f-both': 'level, GC, length (all tumours)', 'f2 control curve': 'level, GC, length (from controls)', 's1 shuffled b': 'Caris bias shuffled, 1', 's2 shuffled b': 'Caris bias shuffled, 2', 's3 shuffled b': 'Caris bias shuffled, 3', 'b x1.5': 'Caris bias x1.5', 'b x2': 'Caris bias x2', 'f x1.5': 'level, GC, length x1.5', 'f x2': 'level, GC, length x2'}
    y = np.array([0] + [i + 1.6 for i in range(len(CX1))] + [i + len(CX1) + 2.2 for i in range(len(CXO))]); m = P[P['map'].str.startswith('M1')]; who = ['patient, Salmon', 'patient, vendor', 'Caris pancreatic', 'Caris rectal', 'Caris older prostate brain neuroendocrine metastasis']; f, ax = plt.subplots(1, 6, figsize=(16.5, 7.4), sharey=True, gridspec_kw=dict(width_ratios=[1, 1, 1, 1, 1, 1.25]))
    for x, w in zip(ax, who):
        q = m[m['sample'] == w].set_index('correction')
        for yy, c in zip(y, CXA):
            if c not in q.index: x.text(.3, yy, 'left out (own tumour)', va='center', fontsize=8, color=MUT); continue
            n = {t.split(' ', 1)[1]: int(t.split(' ', 1)[0]) for t in q.neighbours[c].split(', ')}; l = 0; rest = 15
            for k, (col, ts) in C4.items():
                v = rest if ts is None else sum(n.get(t, 0) for t in ts); rest -= v if ts is not None else 0
                if v: x.barh(yy, v, left=l, height=.72, color=col, ec='white', lw=1.4); l += v
        x.set_xlim(0, 15); x.set_xticks([0, 5, 10, 15]); x.set_title({'patient, Salmon': 'This patient (Salmon)', 'patient, vendor': 'This patient (vendor table)', who[4]: 'Prostate brain metastasis\n(known; older Caris assay)'}.get(w, w + ' (known)')); x.set_xlabel('15 nearest tumours')
    ax[0].set_yticks(y, [lab[c] for c in CXA]); ax[0].invert_yaxis(); x = ax[5]; q = Q[Q['map'].str.startswith('M1')]
    h, e = [q[q.pool == k].set_index('correction').reindex(CXA) for k in ('held-out capture/FFPE, not mesothelioma', 'external mesothelioma')]
    for v, c, mk, l in [(h[[k for k in h if k.startswith('share_moved_onto_') and not k.endswith('MESO')]].max(axis=1), '#8a8a8a', 'D', 'other cancers pushed onto a control type'), (1 - e.share_kept_MESO, 'white', 'o', 'known mesotheliomas that lose it'), (h.share_moved_onto_MESO, INK, 'o', 'other cancers pushed onto mesothelioma')]: x.scatter(100 * v, y, s=44 if c != INK else 26, color=c, marker=mk, ec=INK if c == 'white' else 'white', lw=1.2, label=l, zorder=3)
    x.set_xlim(-2, 50); x.grid(axis='x', color=GR); x.set_axisbelow(True); x.set_title('Tumours of known type (%)'); x.set_xlabel('share of tumours'); x.legend(fontsize=9, loc='upper center', bbox_to_anchor=(.5, -.09))
    f.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c, _ in C4.values()], labels=list(C4), loc='lower center', ncol=4, bbox_to_anchor=(.42, -.01)); f.suptitle('Sensitivity analysis under unvalidated corrections: nearest tumours after each correction (assay-robust genes, TCGA map)', x=.01, ha='left', fontsize=12, color=INK); f.tight_layout(); f.savefig(O / 'fig7_sensitivity_remap.png', dpi=160, bbox_inches='tight'); plt.close(f)


def vendor_figure(HA, RC, VB, X2, res, PQ):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': INK, 'axes.titlesize': 10.5, 'axes.titlelocation': 'left', 'axes.titlecolor': INK, 'legend.frameon': False})
    f, ax = plt.subplots(1, 3, figsize=(14.6, 4.7), gridspec_kw=dict(width_ratios=[1, 1.35, 1.1])); x = ax[0]; a, b = res['pancreatic'][0], res['rectal'][0]; rho = RC[(RC.pair == 'pancreatic / rectal') & (RC.genes == 'assay-robust')].spearman.iloc[0]
    from matplotlib.colors import LinearSegmentedColormap
    x.hexbin(a, b, gridsize=55, extent=(-6, 6, -6, 6), bins='log', mincnt=1, cmap=LinearSegmentedColormap.from_list('b', ['#d6e6fb', BL, '#0d3a70']), lw=0); x.plot([-6, 6], [-6, 6], color=MUT, lw=1.2, ls='--'); x.set_xlim(-6, 6); x.set_ylim(-6, 6); x.set_aspect('equal'); x.set_xlabel('pancreatic: gene offset from TCGA (log2)'); x.set_ylabel('rectal: gene offset from TCGA (log2)'); x.set_title(f'The Caris bias is shared between tumours\n(correlation {rho:.2f}; ordinary pairs about 0)')
    x = ax[1]; v = VB[VB.variant == BIAS1].set_index('held_out').loc[['rectal', 'pancreatic']]; q = PQ[PQ.table == 'salmon']; lab = [f'Caris {k}' for k in v.index]
    y0, y1, li = [100 * np.r_[q[c].median(), v[d].to_numpy(float)] for c, d in [('extreme_rate_before', 'extreme_rate_before'), ('extreme_rate_after', 'extreme_rate_after'), ('ordinary_q95', 'limit')]]; y = np.array([-.4, 1, 2])
    x.hlines(y, y1, y0, color='#c9c9c9', lw=2, zorder=1); x.scatter(y0, y, s=60, color=BL, ec='white', lw=1.2, zorder=3, label='uncorrected'); x.scatter(y1, y, s=60, color=OR, marker='D', ec='white', lw=1.2, zorder=3, label='after Caris bias removed'); x.vlines(li, y - .28, y + .28, color=INK, lw=2.2, zorder=2, label='pass limit'); x.set_yticks(y, ['This patient\n(quality only)'] + lab); x.set_ylim(-1, 2.6); x.set_xlim(0, 60); x.grid(axis='x', color=GR); x.set_axisbelow(True); x.set_xlabel('random gene sets landing at an extreme (%)'); x.set_title('Each known tumour corrected by the other one:\nbetter, but short of the limit in both' if not (v.P1).any() else 'Each known tumour corrected by the other one'); x.legend(loc='upper center', bbox_to_anchor=(.45, -.15), ncol=3, fontsize=9, handletextpad=.3, columnspacing=1)
    x = ax[2]
    for c, m, (n, g) in zip([BL, OR], 'oD', X2.groupby('dataset')): i = np.arange(len(g)); x.plot(i, 100 * g.share_passing_P1, color=c, lw=2, marker=m, ms=7, mec='white', label=n)
    x.set_xticks(range(7), [0, 1, 2, 5, 10, 20, 30]); x.set_ylim(0, 100); x.grid(axis='y', color=GR); x.set_axisbelow(True); x.set_xlabel('known tumours from the same kit used for correction'); x.set_ylabel('held-out tumours that pass (%)'); x.set_title('On two other kits, more controls help\nbut do not rescue every tumour'); x.legend(loc='upper left', fontsize=9)
    f.tight_layout(); f.savefig(O / 'fig6_caris_controls.png', dpi=170, bbox_inches='tight'); plt.close(f)


INK, MUT, GR, BL, OR, AQ = '#191919', '#666666', '#e4e4e4', '#257de0', '#f47230', '#00b894'
def figures(B, H, SV, PR, sel, Q, X_, PWR, GEN, TI):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': INK, 'axes.titlesize': 11, 'axes.titlelocation': 'left', 'axes.titlecolor': INK, 'legend.frameon': False})
    a = H[H.correction == 'C0 none'].set_index('cohort').median_extreme_rate * 100; b = H[H.correction == sel].set_index('cohort').median_extreme_rate * 100; n = H.groupby('cohort').n.first(); o = a.sort_values().index
    lab = {**{k: f'{k} (n={n[k]})' for k in o}, 'Caris hybrid: pancreatic (TN25)': 'Caris pancreatic (n=1)', 'Caris hybrid: rectal (youngcrc)': 'Caris rectal (n=1)'}; sv = lambda c: SV[(SV.correction == c) & (SV.assay == 'hybrid')].set_index('sample').extreme_rate * 100
    y0, y1 = pd.concat([sv('C0 none'), a[o]]), pd.concat([sv(sel), b[o]]); names = [lab[k] for k in y0.index]; y = np.r_[np.arange(2), np.arange(len(o)) + 2.8]
    pq = Q[Q['sample'].eq('patient, salmon table')]; y0, y1, y, names = np.r_[pq[pq.correction == 'C0 none'].extreme_rate.median() * 100, y0], np.r_[pq[pq.correction == sel].extreme_rate.median() * 100, y1], np.r_[-1.2, y], ['This patient (median of 3 cohorts)'] + names
    f, ax = plt.subplots(figsize=(9.6, 6.2)); ax.axvline(10, color=MUT, lw=1.2, ls='--'); xc = X_[X_.tumours != X_.judged_against].median_extreme_rate * 100; ax.axvspan(xc.min(), xc.max(), color='#ececec', zorder=0, lw=0, label='ordinary mesotheliomas judged\nagainst another lab'); ax.text(10.4, y.max() + .75, 'ordinary, own cohort', fontsize=9, color=MUT); ax.hlines(y, y0, y1, color='#c9c9c9', lw=2, zorder=1); ax.scatter(y0, y, s=58, color=BL, zorder=3, ec='white', lw=1.2, label='uncorrected'); ax.scatter(y1, y, s=58, color=OR, marker='D', zorder=3, ec='white', lw=1.2, label='after the best public correction')
    ax.set_yticks(y, names); ax.set_xlim(0, 60); ax.set_ylim(-2, y.max() + 1.3); ax.grid(axis='x', color=GR); ax.set_axisbelow(True); ax.set_xlabel('random gene sets landing beyond the 95th or 5th percentile (%)'); ax.legend(loc='upper center', bbox_to_anchor=(.3, -.1), ncol=3, fontsize=9); ax.set_title('Public corrections remove only a small part of the excess in samples of known type', pad=14); f.tight_layout(); f.savefig(O / 'fig1_heldout.png', dpi=170); plt.close(f)
    f, ax = plt.subplots(1, 2, figsize=(9.8, 4.9))
    for x, (nm, t) in zip(ax, [('Tempus paired pancreas', 'Commercial capture vs whole transcriptome\n(Tempus, pancreas)'), ('SU2C paired prostate', 'Research capture vs polyA\n(SU2C, prostate; probably pre-harmonised)')]):
        m = B.mask(B.x[nm]) & B.mask(B.xp[nm]); p, q = B.tead(rk(B.x[nm][:, m]), m), B.tead(rk(B.xp[nm][:, m]), m); pb = 100 * (rankdata(q) - 1) / (len(q) - 1); pa = place(p[:, None], q[:, None])[:, 0]; r = PR[(PR.cohort == nm) & (PR.correction == 'C0 none')].iloc[0]
        x.plot([0, 100], [0, 100], color=MUT, lw=1.2, ls='--'); x.scatter(pb, pa, s=34, color=BL, alpha=.75, ec='white', lw=.8); x.set_title(f'{t}\n{len(p)} tumours, average error {r.TEAD_percentile_MAE:.0f} points, rank correlation {r.TEAD_spearman:.2f}', fontsize=9.5); x.set_xlabel('TEAD percentile, standard library'); x.set_ylabel('TEAD percentile, capture library'); x.set_xlim(-3, 103); x.set_ylim(-3, 103); x.grid(color=GR); x.set_axisbelow(True)
    f.suptitle('The same tumour, sequenced two ways', x=.01, ha='left', fontsize=12, color=INK); f.tight_layout(); f.savefig(O / 'fig2_same_tumour_two_assays.png', dpi=170); plt.close(f)
    f, ax = plt.subplots(1, 2, figsize=(11, 4.8), sharey=True)
    for x, des, t in [(ax[0], ['same assay, same tumour type'], 'References of the same tumour type'), (ax[1], ['same assay, other tumour types'], 'References of other tumour types')]:
        q = PWR[PWR.design.isin(des)]
        for i, (c, g) in enumerate(q.groupby('cohort', sort=False)):
            x.plot(np.log2(g.references.clip(lower=.5)), g.median_extreme_rate * 100, color='#b9b9b9' if des[0].endswith('same tumour type') and c != 'Tempus pancreas (GSE205154)' else [BL, OR, AQ][i], lw=2, marker='o', ms=6, mec='white', label=c)
        if des[0].endswith('same tumour type'): x.plot([], [], color='#b9b9b9', lw=2, label='seven other cohorts'); h_, l_ = x.get_legend_handles_labels(); k_ = [j for j, l in enumerate(l_) if l in ('Tempus pancreas (GSE205154)', 'seven other cohorts')]; x.legend([h_[j] for j in k_], [l_[j] for j in k_], fontsize=9)
        else: x.legend(fontsize=9)
        x.axhline(10, color=MUT, lw=1.2, ls='--'); x.set_xticks(np.log2(np.array([.5, 1, 2, 3, 5, 10, 20, 40, 80, 150])), ['none', 1, 2, 3, 5, 10, 20, 40, 80, 150]); x.set_xlim(-1.4, 7.6); x.set_ylim(0, 50); x.grid(axis='y', color=GR); x.set_axisbelow(True); x.set_title(t); x.set_xlabel('same-assay reference tumours')
    ax[0].set_ylabel('random sets landing at an extreme (%)'); ax[0].text(-1.2, 5, 'ordinary tumours, about 10%', fontsize=9, color=MUT); f.tight_layout(); f.savefig(O / 'fig3_references_needed.png', dpi=170); plt.close(f)
    f, ax = plt.subplots(1, 2, figsize=(11.4, 5.4), gridspec_kw=dict(width_ratios=[1, 1.15])); g = GEN[GEN.tumours == 'all']; x = ax[0]; yy, ly = 0, []
    for c, q in g.groupby('contrast', sort=False):
        for _, r in q.iterrows(): x.plot([r.lo, r.hi], [yy, yy], color=BL, lw=2); x.scatter(r.AUC, yy, s=54, color=BL, ec='white', lw=1.2, zorder=3); ly.append((yy, r.score.replace('cohort score (mean rank, positive minus negative)', 'cohort score').replace('cohort score, positive half', 'cohort score, pos. half').replace('within-sample, positive minus negative', 'within-sample, pos. − neg.').replace('within-sample, positive half', 'within-sample, pos. half'))); yy += 1
        x.text(.52, yy - .45, f'{c}\n({r.n_altered} vs {r.n_wild_type} tumours)', fontsize=8.5, color=INK, va='bottom'); yy += 1.4
    x.axvline(.5, color=MUT, ls='--', lw=1.2); x.set_yticks([a for a, _ in ly], [b for _, b in ly], fontsize=9); x.set_xlim(.4, 1); x.set_ylim(-.7, yy + .1); x.set_title('Hippo-altered vs wild-type mesothelioma\n(AUC, 95% interval)', fontsize=10); x.grid(axis='x', color=GR); x.set_axisbelow(True); x.set_xlabel('0.5 = no better than chance')
    x = ax[1]; t = TI.copy(); t['l'] = t.model + ', ' + t.drug; t = t.sort_values('change', ascending=False).reset_index(drop=True); c = t.drug.str.startswith('MAPK'); x.scatter(t.change[~c], t.index[~c], s=50, color=BL, ec='white', label='TEAD inhibitor'); x.scatter(t.change[c], t.index[c], s=50, color=OR, marker='D', ec='white', label='MAPK inhibitor (control)'); x.axvline(0, color=MUT, ls='--', lw=1.2); x.set_yticks(t.index, t.l, fontsize=7.5); x.set_title('Within-sample score after treatment, cell lines', fontsize=10); x.set_xlabel('change in z'); x.grid(axis='x', color=GR); x.set_axisbelow(True); x.legend(fontsize=9, loc='lower left')
    f.tight_layout(); f.savefig(O / 'fig4_within_sample.png', dpi=170); plt.close(f)
    T_ = pd.read_csv(O / 'within_sample_tcga_meso.tsv', sep='\t'); T_ = T_[T_.sequenced]; pz = S['patient_within_sample']; f, ax = plt.subplots(1, 2, figsize=(10, 3.9), sharey=True); jr = np.random.default_rng([SEED, 80])
    for x, c, t in [(ax[0], 'z', 'TEAD-raised genes vs matched controls'), (ax[1], 'z_posneg', 'TEAD-raised minus TEAD-lowered genes')]:
        for i, (m, l) in enumerate([(~T_.any_alteration, 'NF2/LATS wild type'), (T_.NF2_or_LATS_lost, 'NF2 or LATS lost')]):
            v = T_[m][c]; x.scatter(v, i + jr.uniform(-.16, .16, len(v)), s=34, color=[BL, AQ][i], alpha=.75, ec='white', lw=.8); x.plot([v.median()] * 2, [i - .3, i + .3], color=INK, lw=2)
        lo, hi = sorted([pz['salmon'][c], pz['vendor'][c]]); x.plot([lo, hi], [2, 2], color=OR, lw=2); x.scatter([lo, hi], [2, 2], s=64, color=OR, marker='D', ec='white', lw=1.2, zorder=3); x.set_yticks([0, 1, 2], [f'NF2/LATS wild type (n={int((~T_.any_alteration).sum())})', f'NF2 or LATS lost (n={int(T_.NF2_or_LATS_lost.sum())})', 'this patient (two tables)']); x.set_ylim(-.6, 2.6); x.grid(axis='x', color=GR); x.set_axisbelow(True); x.set_title(t, fontsize=10); x.set_xlabel('within-sample score (z); black bar = median')
    f.tight_layout(); f.savefig(O / 'fig5_patient_within_sample.png', dpi=170); plt.close(f)


# ================================================================ same-vendor neighbour control
def neighbour_control(W):
    rows, PT, T, labels = [], W['PT'], W['T'], W['labels']; l5 = W['fl'].retained_level5.to_numpy(bool); X = {'patient, Salmon': PT['salmon'], 'patient, vendor': PT['vendor'], **{n: v for n, (v, _) in {**W['V'], **W['OLD']}.items()}}
    for u, m in {'all genes': np.ones(len(W['genes']), bool), 'level 5 (assay-robust, as patient)': l5, 'level 5 minus exact Caris panel': l5 & ~W['panel']}.items():
        for lung in (False, True):                                    # the lung table lacks some genes, so it gets its own space without them
            mm = m & ~np.isnan(X[[k for k in X if 'lung' in k][0]][0]) if lung else m; sp = OD.Space(T, mm, labels)
            for n, v in X.items():
                if ('lung' in n) != lung: continue
                q = sp.query(v)
                for k in ['all', 'var2000', 'pca50']:
                    d = sp.dist(sp.project_ranks(OD.ranks(v[:, mm]))[k], k)[0]; L = labels[np.argsort(d)]; loo = sp.loo[k]; r = lambda t: int(np.flatnonzero(L == t)[0]) + 1
                    rows.append(dict(universe=u, genes=int(mm.sum()), space=k, sample=n, neighbours_15=OD.counts(q[k]['lab'][0]), top=q[k]['top'][0], n_PAAD=int((q[k]['lab'][0] == 'PAAD').sum()), n_MESO=int(q[k]['n_meso'][0]), d15=q[k]['d15'][0], percentile_in_TCGA=q[k]['pct'][0], ratio_to_TCGA_max=q[k]['d15'][0] / loo.max(), ratio_to_TCGA_median=q[k]['d15'][0] / np.median(loo), rank_nearest_PAAD=r('PAAD'), rank_nearest_MESO=r('MESO'), nearest_40=OD.counts(L[:40])))
    N = pd.DataFrame(rows); p = N[N['sample'] == 'patient, Salmon'].set_index(['universe', 'space']).d15; N['d15_over_patient_salmon'] = [r.d15 / p[r.universe, r.space] for r in N.itertuples()]; save(N, 'same_assay_neighbour_control'); print(N.drop(columns=['nearest_40']).to_string(), flush=True); return N


def main():
    fetch(); O.mkdir(parents=True, exist_ok=True); W = load(); al = W['al']; sig = {k: [al(g) for g in v] for k, v in json.loads(track(R / 'signatures.json').read_text()).items()}
    neighbour_control(W); B = Bench(W, sig); S['genes'] = dict(assay_robust=len(B.u), TEAD_positive=len(B.pos), TEAD_negative=len(B.neg)); H = {'Epithelioid', 'Biphasic', 'Sarcomatoid'}
    B.HL = pd.read_csv(track(R / 'TCGA_MESO_clinical.tsv'), sep='\t').set_index('sampleID').histological_type.reindex(W['meta'].index[W['labels'] == 'MESO']).map({f'{x} mesothelioma': x for x in H}).fillna('Not specified').to_numpy()
    ml = pd.read_excel(track(R / 'MESOMICS_TableS2-3_SamplesOverview.xlsx'), header=2).set_index('Sample').Type.reindex(W['mids']['MESOMICS']).map({'MME': 'Epithelioid', 'MMB': 'Biphasic', 'MMS': 'Sarcomatoid'}).to_numpy(); gl = pd.read_csv(track(R / 'meso-extra/GSE327166_bulkRNA_sample_metadata.tsv.gz'), sep='\t').set_index('dbgap_id').prox_slide_histology.reindex(W['mids']['GSE327166']).to_numpy()
    B.HLall = {'TCGA': B.HL, 'MESOMICS': ml, 'GSE327166': gl}
    H, SV, PR, sel = validate(B); Q, X_ = quality(B, sel); PWR = power(B); GEN, TI, WS = within(B, W, sel); stress(B, W)
    A, HA, RC, VB, X2, res = vendor_controls(B, W)
    if S['vendor']['B_passed']: raise SystemExit('the same-vendor correction validated: patient scoring must be written and run before anything is reported')
    S['vendor']['patient_scores'] = 'not computed: validation failed, as addendum 2 requires'; PQ = vendor_patient_quality(A, W, res); vendor_figure(HA, RC, VB, X2, res, PQ)
    P_, Q_, EX = remap(B, A, W); sensitivity_figure(P_, Q_); nci(B, A, W)
    save(pd.DataFrame(NOT_OBTAINED, columns=['source', 'what_it_holds', 'status']), 'not_obtained')
    if S['valid']: raise SystemExit('the correction validated: patient scoring must be written and run before anything is reported')
    S['patient_scores'] = 'not computed: validation failed, as the protocol requires'
    figures(B, H, SV, PR, sel, Q, X_, PWR, GEN, TI); track(Path(__file__))
    (O / 'summary.json').write_text(json.dumps(S, indent=1, default=float)); (O / 'manifest.json').write_text(json.dumps(dict(run_utc=pd.Timestamp.now('UTC').isoformat(), seed=SEED, inputs={str(p.relative_to(ROOT)): OD.sha(p) for p in dict.fromkeys(INPUTS)}, outputs={p.name: OD.sha(p) for p in sorted(O.iterdir()) if p.name != 'manifest.json'}), indent=1)); say('done')


if __name__ == '__main__': main()
