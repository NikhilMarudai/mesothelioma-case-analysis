"""Assemble an auditable research PDF from frozen outputs and appendix exports.

No estimator fitting, raw-read processing or network access. Vector plot pages are
merged into the PDF with pypdf; full gene inventories are also embedded as CSVs.
"""
from pathlib import Path
import csv
import hashlib
import html
import io
import json
import math
import re
import zipfile

from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor, white
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph, Table, TableStyle
from pypdf import PdfReader, PdfWriter, Transformation

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'output/research-report'
OUT = BASE / 'report'
FIG = BASE / 'figures'
TAB = BASE / 'tables'
INK, TEAL, MUTED = '#172E3D', '#007F88', '#526576'
AMBER = '#9A5A24'
FONT = ROOT / '.venv/lib/python3.13/site-packages/matplotlib/mpl-data/fonts/ttf'
for name, file in [('Body', 'DejaVuSans.ttf'), ('BodyBold', 'DejaVuSans-Bold.ttf'), ('Mono', 'DejaVuSansMono.ttf')]:
    pdfmetrics.registerFont(TTFont(name, str(FONT / file)))
pdfmetrics.registerFontFamily('Body', normal='Body', bold='BodyBold', italic='Body', boldItalic='BodyBold')


def read_table(path, delim='\t'):
    with Path(path).open() as f:
        return list(csv.DictReader(f, delimiter=delim))


def read_json(path):
    return json.loads(Path(path).read_text())


def fmt(v, places=3):
    return f'{float(v):.{places}f}'


class Report:
    def __init__(self):
        OUT.mkdir(parents=True, exist_ok=True)
        self.raw = OUT / '_layout.pdf'
        self.c = canvas.Canvas(str(self.raw), pagesize=(612, 792), pageCompression=1)
        self.c.setTitle('Bulk RNA tissue-of-origin research report')
        self.c.setAuthor('Case research workflow')
        self.c.setSubject('Classifier evidence, reference sensitivity, PCA/UMAP atlas and complete gene appendices')
        self.pages = []
        self.overlays = []
        self.text = []
        self.W, self.H, self.y = 612, 792, 0

    @property
    def width(self):
        return self.W - 80

    def p(self, text, size=10, leading=14.5, color=INK, gap=9, x=None, w=None, top=None, keep_y=False):
        x = 40 if x is None else x
        w = self.width if w is None else w
        top = self.y if top is None else top
        style = ParagraphStyle('p', fontName='Body', fontSize=size, leading=leading, textColor=HexColor(color))
        p = Paragraph(text, style)
        _, height = p.wrap(w, self.H)
        assert top+height < self.H-(12 if keep_y else 44), (self.pages[-1]['title'], text[:90], top+height)
        p.drawOn(self.c, x, self.H-top-height)
        self.text.append(re.sub('<[^>]*>', '', text))
        if not keep_y:
            self.y = top+height+gap
        return height

    def heading(self, text):
        self.y += 5
        self.p(text, size=12, leading=16, color=TEAL, gap=7)

    def new(self, title, section='RESEARCH REPORT', landscape=False):
        if self.pages:
            self.c.showPage()
        self.W, self.H = (792, 612) if landscape else (612, 792)
        self.c.setPageSize((self.W, self.H))
        self.pages.append({'page': len(self.pages)+1, 'title': title, 'section': section, 'landscape': landscape})
        self.y = 23
        self.p(section.upper(), size=8.2, leading=11, color=TEAL, gap=8)
        self.p(title, size=19 if landscape else 20, leading=25, gap=17)
        self.c.setStrokeColor(HexColor('#DBE4E8'))
        self.c.setLineWidth(.6)
        self.c.line(40, 36, self.W-40, 36)
        self.p('Bulk RNA research | 13 December 2026 | Exploratory, not a clinical diagnostic assay',
               size=7.1, leading=9, color=MUTED, x=40, top=self.H-28, w=self.width-32, keep_y=True)
        self.p(str(len(self.pages)), size=8, leading=9, color=MUTED,
               x=self.W-65, top=self.H-28, w=25, keep_y=True)

    def table(self, headers, rows, widths, size=8.8, pad=5, leading=None):
        assert abs(sum(widths)-self.width) < 1
        leading = leading or size*1.3
        def cell(v, bold=False):
            s = ParagraphStyle('t', fontName='BodyBold' if bold else 'Body', fontSize=size,
                               leading=leading, textColor=white if bold else HexColor(INK))
            return Paragraph(str(v), s)
        data = [[cell(v, True) for v in headers]] + [[cell(v) for v in row] for row in rows]
        t = Table(data, colWidths=widths, hAlign='LEFT')
        t.setStyle(TableStyle([
            ('BACKGROUND', (0,0), (-1,0), HexColor(INK)),
            ('ROWBACKGROUNDS', (0,1), (-1,-1), [white, HexColor('#F1F6F7')]),
            ('VALIGN', (0,0), (-1,-1), 'TOP'),
            ('LEFTPADDING', (0,0), (-1,-1), pad), ('RIGHTPADDING', (0,0), (-1,-1), pad),
            ('TOPPADDING', (0,0), (-1,-1), pad), ('BOTTOMPADDING', (0,0), (-1,-1), pad),
            ('LINEBELOW', (0,-1), (-1,-1), .5, HexColor('#D4DFE4')),
        ]))
        _, h = t.wrap(self.width, self.H)
        assert self.y+h < self.H-47, (self.pages[-1]['title'], 'table overflows', self.y+h)
        t.drawOn(self.c, 40, self.H-self.y-h)
        self.y += h+12

    def figure(self, basename, title, caption):
        self.new(title, 'RESULTS | LARGE-FORMAT FIGURE', landscape=True)
        self.overlays.append({'page': len(self.pages)-1, 'file': str(FIG / f'{basename}.pdf'),
                              'x': 40, 'y': 86, 'w': 712, 'h': 445})
        self.y = 535
        self.p(caption, size=8.3, leading=11.2, gap=0)

    def finish(self):
        self.c.save()
        r = PdfReader(str(self.raw))
        w = PdfWriter()
        for p in r.pages:
            w.add_page(p)
        for o in self.overlays:
            src = PdfReader(o['file']).pages[0]
            scale = min(o['w']/float(src.mediabox.width), o['h']/float(src.mediabox.height))
            w.pages[o['page']].merge_transformed_page(src, Transformation().scale(scale).translate(o['x'],o['y']))
        # A compact contents page is calculated from final pagination.
        page_lookup = {p['title']: p['page'] for p in self.pages}
        groups = [
            ('Overview and scope', 'Bulk RNA tissue-of-origin analysis'),
            ('Data sources and compatibility', 'Data sources and sample accounting'),
            ('Classifier construction and gene selection', 'Classifier construction and gene selection'),
            ('Patient scores and large classifier figure', 'Patient scores: all four represented cancers'),
            ('Validation and confidence transfer', 'Validation and failure of confidence transfer'),
            ('Reference sensitivity and gene contributions', 'Why changing the reference changes one answer'),
            ('Atlas construction and interpretation', 'How the 33-cancer atlas was constructed'),
            ('All-cancer UMAP', 'Figure 2. UMAP of all 33 TCGA cancer projects'),
            ('All-cancer PCA', 'Figure 3. PCA of all 33 TCGA cancer projects'),
            ('Patient-region enlargements', 'Figure 4. Patient region in the UMAP atlas'),
            ('Complete cancer key', 'Complete cancer key and reference structure'),
            ('Neighborhood, cluster and outlier checks', 'Patient neighborhoods, map fidelity and outliers'),
            ('Interpretation and next work', 'Interpretation and prioritized next work'),
            ('Sources and reproducibility', 'Sources, software and reproducibility'),
            ('Appendix A: all 500 classifier genes', 'Appendix A. What each classifier-gene column means'),
            ('Appendix B: all 2,000 atlas genes', 'Appendix B. Features used for PCA and UMAP'),
            ('Appendix C: exact patient-neighbor references', 'Appendix C. Exact neighbors: Full 17,733-gene ranks'),
        ]
        stream=io.BytesIO()
        toc=canvas.Canvas(stream,pagesize=(612,792))
        for i,(label,title) in enumerate(groups):
            y=792-123-i*29
            toc.setFont('Body',10)
            toc.setFillColor(HexColor(INK))
            toc.drawString(40,y,label)
            toc.setFont('BodyBold',10)
            toc.drawRightString(572,y,str(page_lookup[title]))
            toc.setStrokeColor(HexColor('#DFE7EA'))
            toc.setLineWidth(.4)
            toc.line(40,y-10,572,y-10)
        toc.save()
        stream.seek(0)
        w.pages[1].merge_page(PdfReader(stream).pages[0])
        self.text.append('Contents: '+ '; '.join(f'{label}: {page_lookup[title]}' for label,title in groups))
        for entry in self.pages:
            w.add_outline_item(entry['title'], entry['page']-1)
        attachments = [TAB/'classifier_genes.csv', TAB/'atlas_genes.csv', TAB/'atlas_gene_universe.csv',
                       TAB/'case_scores.tsv', TAB/'methods.json', FIG/'atlas-metadata.json']
        for f in attachments:
            w.add_attachment(f.name, f.read_bytes())
        w.add_metadata({'/Title':'Bulk RNA tissue-of-origin research report', '/Author':'Case research workflow',
                        '/Subject':'Mesothelioma resemblance; research methods, validation and full feature appendices'})
        dest = OUT/'mesothelioma-rna-research-report.pdf'
        with dest.open('wb') as f:
            w.write(f)
        (OUT/'report-page-index.json').write_text(json.dumps(self.pages, indent=2)+'\n')
        (OUT/'report-text.txt').write_text('\n\n'.join(self.text)+'\n')
        self.raw.unlink()
        return dest


def main():
    scores = read_table(ROOT/'results/lineage/case_scores.tsv')
    cls = read_json(ROOT/'results/lineage/summary.json')
    atlas = read_json(ROOT/'results/tcga-umap/summary.json')
    plot = read_json(FIG/'atlas-metadata.json')
    genes = read_table(TAB/'classifier_genes.csv', ',')
    atlas_genes = read_table(TAB/'atlas_genes.csv', ',')
    assert len(genes)==500 and len(atlas_genes)==2000
    report = Report()
    R = report

    R.new('Bulk RNA tissue-of-origin analysis', 'TECHNICAL RESEARCH REPORT | VERSION 1.0')
    R.p('Classifier evidence, reference sensitivity and a 33-cancer expression atlas', size=15, leading=20, color=TEAL, gap=17)
    R.p('<b>Research finding.</b> Mesothelioma is the leading represented RNA match. Both primary four-class models '
        'rank it first, and the patient projects near mesothelioma in the broader reference atlas. The full expression '
        'profile is nevertheless unusually distant from the references, one classifier changes label when its meningioma '
        'reference changes, and confidence calibration fails across studies. The computational diagnostic status remains '
        '<b>inconclusive</b>.')
    R.table(['Evidence', 'Observed result', 'Interpretation'], [
        ['Primary classifiers', 'MESO correlation 0.715; logistic decision score 1.929', 'Leading match among four represented classes; scores are not probabilities.'],
        ['PCA neighborhood', '13 of 15 nearest tumors are MESO in 50 components', 'Supports mesothelioma resemblance beyond the two plotted PCs.'],
        ['UMAP neighborhood', '15 of 15 nearest tumors are MESO in all five runs', 'Stable 2D resemblance across settings, using the same data.'],
        ['Full-profile mismatch', '15th-neighbor distance above every reference\'s own in full gene space', 'Projection proximity cannot establish in-distribution similarity.'],
    ], [110, 190, 232], size=9)
    R.heading('Scope and evidence boundary')
    R.p('One existing pretreatment brain-specimen RNA export from July 2026 was compared with processed public references. '
        'This report consolidates the December 11 classifier/audit and December 12 atlas results. The export prepared on '
        'December 13 adds full-size figures, gene inventories and descriptive appendix metadata; it does not refit the models. '
        'No FASTQs, patient uploads, Yuga Bio or Modal were used.')
    R.p('The atlas and classifiers share patient data and some TCGA reference donors. They are complementary analyses, '
        'not independent diagnostic confirmations. This is a Treehouse-referenced research analysis, not a completed native '
        'Treehouse CARE workflow or a validated clinical tissue-of-origin test.', color=MUTED)
    R.heading('How to use this report')
    R.p('Read the source/methods and validation sections alongside the figures. Large landscape pages show all 33 TCGA '
        'projects and patient-region enlargements. Appendix A lists all 500 primary classifier genes with selection evidence; '
        'Appendix B lists all 2,000 PCA/UMAP genes. Complete CSV tables and methods metadata are also attached inside this PDF. '
        'The PDF bookmarks provide section navigation.', size=9.5)

    R.new('Contents and reading guide', 'NAVIGATION')
    R.p('Main findings and methods precede complete gene inventories. The page numbers below and PDF bookmarks '
        'provide direct routes to the evidence.',size=9.3,leading=13)

    R.new('Data sources and sample accounting', 'METHODS | DATA')
    R.table(['Role / source', 'Samples used', 'Data and provenance'], [
        ['Patient P1', '1 July 2026 brain-tumor sample', 'Supplied Gene/TPM/NumReads CSV, preserved unchanged from pinned family repository [1].'],
        ['MEN development', '183 adult samples (185 before age filter)', 'UCSF GSE183653; deposited linear TPM matrix and GEO sample metadata [2].'],
        ['MESO / lung development', '87 MESO; 160 LUAD; 160 LUSC', 'Treehouse 25.01 PolyA TCGA profiles; one selected TCGA specimen per donor [3].'],
        ['Independent MESO check', '109 unique donors', 'MESOMICS FPKM matrices and clinical sample table; normalized before gene restriction [4].'],
        ['MEN source stress test', '279 samples', 'UW/Fred Hutch GSE252291 log2(TPM+1) export; exact batch-correction state unverified [5].'],
        ['Additional checks', '10 non-TCGA; 40 outside-class controls', 'Treehouse: limited external MEN/lung/MESO; 20 breast and 20 bladder controls [3].'],
        ['Broad atlas', '3,041 unique TCGA donors; 33 projects', 'Treehouse 25.01 expression joined to official GDC project labels; up to 100 per project [3,6].'],
    ], [118, 130, 284], size=8.7)
    R.heading('Compatibility: usable for exploratory comparison, incompletely harmonized')
    R.p('The patient export has 59,960 unique symbols, 28,662 positive TPM values and total TPM approximately one million. '
        'There are 13,637 fractional NumReads entries: these are not treated as raw integer counts. Exact library selection, '
        'quantifier/version, annotation, effective-length handling and deduplication rules remain unresolved for this export. '
        'A brain-metastasis specimen also differs in tissue composition from many primary-tumor references. [1]')
    R.p('The references are processed expression matrices, not newly aligned reads. UCSF used a different sequencing and '
        'quantification workflow from TCGA; UW differs again. Common gene symbols and within-sample ranks reduce scale '
        'sensitivity but cannot remove gene-specific capture, length, zero-pattern or cell-mixture effects. No inferred '
        'brain fraction was subtracted. Histologic tumor-nuclei percentages are not RNA fractions.')
    R.p('The atlas contains 2,861 primary solid-tumor, 100 primary blood-derived cancer, 77 metastatic and 3 recurrent solid-tumor '
        'profiles; no normal tissues. It is a balanced subset, not all TCGA or a population-prevalence sample. TCGA contains '
        'no dedicated meningioma project in this atlas.', size=9.5, color=MUTED)

    R.new('Classifier construction and gene selection', 'METHODS | FOUR-CLASS MODELS')
    R.p('<b>Question:</b> which of the four represented groups best resembles the patient: MEN, MESO, LUAD or LUSC? '
        'Two joint four-class models were built. There was no independently trained, clinically validated classifier for each cancer.')
    R.heading('1. Align features and rank each sample')
    R.p('Map approved gene symbols/aliases and intersect reference catalogs. Aggregate duplicate symbols by summation for '
        'linear expression, and by mean for the UW log-scale matrix. Intersect with MESOMICS gene availability and exclude '
        '25 symbols absent from the patient export instead of imputing zero. The classifier universe contains 17,719 genes. '
        'Within each sample, replace expression with average tied rank divided by the number of genes: r(s,g) = rank(s,g) / G.')
    R.p('Ranks are computed over the complete shared universe, before selecting 500 features. Monotonic log transforms or '
        'a uniform sample-wide scaling do not change these ranks. Gene-specific normalization changes still can. External '
        'reference gene availability helps define the universe, so this is not a completely untouched prospective validation design.', size=9.3, color=MUTED)
    R.heading('2. Select 500 genes using the reference labels')
    R.p('A one-way ANOVA F statistic compares between-class and within-class variation in gene ranks. Select the 500 largest '
        'F statistics. Selection is repeated using training data only in each cross-validation fold. The final panel uses all '
        'development references. Patient expression values do not select features or fit the model. The 500-gene cutoff was '
        'a research choice, not a proven optimum or a literature-defined mesothelioma signature. [7]')
    R.heading('3. Fit two distinct comparison rules')
    R.table(['Model', 'Computation', 'Score meaning'], [
        ['Rank-centroid', 'For each class, take the median rank of each selected gene. Correlate the patient\'s 500-gene rank vector with that class profile.', 'Pearson correlation on precomputed ranks; not a probability, nor a new Spearman reranking within 500 genes.'],
        ['Regularized logistic', 'Standardize selected ranks using training means/SDs. Fit class-balanced multinomial LogisticRegression, L2, alpha=10 (legacy C=0.1), max_iter=2,000.', 'd(c) = intercept(c) + sum of standardized ranks times class coefficients. Decision scores are model-specific, uncalibrated quantities.'],
    ], [95, 247, 190], size=8.7)
    R.p('Recorded implementation: Python 3.13.14 and scikit-learn 1.10.0. The installed LogisticRegression supports alpha; '
        'its automatic solver resolves to LBFGS for this dataset. This is not an SGDClassifier. Both methods share the same '
        'selected feature panel and development data. Appendix A provides the complete gene inventory and selection statistics.', size=9.2, color=MUTED)

    R.new('Patient scores: all four represented cancers', 'RESULTS | CLASSIFIERS')
    scoremap = {(r['model'],r['label']):float(r['score']) for r in scores}
    names = {'MESO':'Mesothelioma', 'LUSC':'Lung squamous carcinoma', 'LUAD':'Lung adenocarcinoma', 'MEN':'Meningioma'}
    R.table(['Reference class', 'Centroid correlation', 'Logistic decision score'],
            [[names[c]+' ('+c+')',fmt(scoremap['rank_centroid',c],6),fmt(scoremap['rank_logistic',c],6)]
             for c in ['MESO','LUSC','LUAD','MEN']], [245,143,144], size=10, pad=9)
    R.p('<b>Both primary methods rank MESO first.</b> The centroid runner-up is LUSC; the logistic runner-up is LUAD. '
        'The centroid MESO-minus-LUSC correlation difference is 0.120953. The logistic MESO-minus-LUAD score difference '
        'is 1.445647. These are different contrasts and different units; neither is a patient-specific diagnostic probability.')
    R.heading('Why the formal research result is still inconclusive')
    R.p('The patient fails the internal similarity/margin acceptance check. For a MESO call, that rule requires centroid '
        'similarity at least 0.905288 and margin at least 0.131054, plus agreement between the two models. The patient has '
        'similarity 0.714875 and margin 0.120953. However, the same rule rejects every case in the two large outside-study '
        'cohorts; its thresholds do not transfer. Failure is not proof of a different cancer.')
    R.p('The low MEN score does not exclude meningioma. The primary comparison has unresolved study effects, and two '
        'small external Treehouse MEN samples were labeled MESO. Nor do these four groups cover all carcinoma, sarcoma '
        'or CNS alternatives. A model required to choose among four labels can assign the closest available label to a '
        'sample whose correct class is absent.')
    R.heading('Relationship to the broader atlas')
    R.p('The 33-project atlas expands the comparison space, but it is not a 33-class diagnostic classifier. Atlas neighbor '
        'counts are not additional classifier probabilities. All classifier scores shown here are retained in the attached '
        'case_scores.tsv; the following figure uses separate axes for the two score types.')
    R.p('Clinical context is distinct: the amended Caris report cites molecular, stain and histologic evidence favoring '
        'mesothelioma, while the signed November 20 Brigham review describes metastatic poorly differentiated carcinoma '
        'of uncertain origin. This report does not reconcile the pathology or infer treatment response. [1]', color=MUTED)

    R.figure('classifier-scores', 'Figure 1. Primary classifier scores across four cancers',
             'All four classes are shown for both models. Correlations and logistic decision scores have separate scales. '
             'MESO ranks first in both primary fits; this is resemblance evidence, not calibrated diagnostic confidence. '
             'The reference-source stress test below changes the logistic result.')

    R.new('Validation and failure of confidence transfer', 'RESULTS | VALIDATION')
    R.p('Five stratified sample-held-out folds (seed 41) refit ANOVA selection, class profiles, scaling and coefficients '
        'inside each training fold. TCGA development donors are unique. UCSF sample-to-patient linkage for recurrent '
        'specimens was unavailable, so donor-independent validation cannot be claimed there.')
    R.table(['Development result', 'Centroid', 'Logistic'], [
        ['Balanced accuracy (mean class recall)', '95.826%', '95.806%'],
        ['Interpretation', 'Internal sample-held-out performance', 'Internal sample-held-out performance'],
    ], [272,130,130], size=9)
    R.p('These high internal values are optimistic for clinical transfer: class is partly confounded with study/platform. '
        'For example, MEN development specimens come from UCSF while the other three classes come from TCGA.')
    R.table(['Outside development', 'N', 'Centroid correct', 'Logistic correct', 'Accepted by gate'], [
        ['MESOMICS mesothelioma', '109', '103 (94.5%)', '89 (81.7%)', '0 / 109'],
        ['UW MEN stress set', '279', '278 (99.6%)', '278 (99.6%)', '0 / 279'],
        ['Small non-TCGA Treehouse set', '10', '8 (80%)', '8 (80%)', '2 / 10'],
        ['Outside-class breast/bladder', '40', 'No correct class represented', 'No correct class represented', '9 / 40 wrongly accepted'],
    ], [166,30,109,109,118], size=8.5)
    R.heading('A top label and a trustworthy confidence rule are different')
    R.p('The gate was constructed from the fifth percentiles of similarity and margin among correctly classified '
        'out-of-fold references, then required agreement between models. The thresholds themselves were not evaluated in '
        'a separate nested validation stage. External results show that the rule rejects whole true-class cohorts yet '
        'accepts 22.5% of this limited outside-class challenge. It is not a usable clinical abstention rule.')
    R.p('Both small external MEN samples were called MESO; one was pediatric and one had unknown age. The external lung '
        'sample counts are also too small to establish independent specificity. The exact UW export\'s correction state '
        'is unknown, and the published combined landscape included UCSF samples; its historical filename label '
        '<i>UW_corrected_stress</i> does not establish correction of this file. [5]')
    R.heading('What a stronger validation would require')
    R.p('Freeze feature selection and thresholds, then test donor-linked, independently processed cohorts containing '
        'substantial numbers of MESO, both lung classes, adult MEN and plausible outside-class alternatives. Disease and '
        'laboratory must both be replicated. Report sensitivity, specificity and rejection behavior on those held-out '
        'studies before interpreting a score as diagnostic confidence.')

    R.new('Why changing the reference changes one answer', 'RESULTS | SENSITIVITY AUDIT')
    R.p('Replacing the UCSF meningioma reference with UW changes the competition for the top 500 ANOVA genes. Only '
        '175 genes overlap: 325 are dropped and 325 added. The primary centroid model stays MESO, but the logistic '
        'model switches to LUSC. Controlled interventions separate the gene set from the cohort.')
    controlled = read_table(ROOT/'results/lineage-sensitivity/controlled_comparisons.tsv')
    scenario_names = {
        'UCSF_primary':'Original UCSF reference and original genes',
        'UW_replacement':'UW replacement with reselected genes',
        'UW_fixed_UCSF_features':'UW reference, retain original UCSF-selected genes',
        'UCSF_fixed_UW_features':'UCSF reference, use UW-selected genes',
        'UCSF_shared_features':'UCSF reference, only 175 shared genes',
        'UW_shared_features':'UW reference, only 175 shared genes',
        'TCGA_three_classes_no_MEN':'TCGA three-class comparison, no MEN',
        'TCGA_MESO_vs_LUSC':'Direct TCGA MESO-versus-LUSC comparison',
        'pooled_MEN_sources':'Pool UCSF and UW MEN sources',
        'UW_exon_union_approx_reselect':'UW approximate length reweighting, reselect genes',
        'UW_exon_union_approx_fixed_UW_genes':'Same reweighting, retain UW-selected genes',
    }
    R.table(['Controlled comparison', 'Logistic top', 'MESO - LUSC margin'],
            [[scenario_names[r['scenario']],r['logistic'],f"{float(r['MESO_minus_LUSC_margin']):+.3f}"]
             for r in controlled if r['scenario'] in scenario_names], [332,78,122], size=8.3, pad=4)
    R.p('The switch follows the selected genes even when the reference cohort is held fixed. Equalizing the UW sample '
        'count to 183 across 20 subsets still gives 20/20 LUSC logistic calls and 20/20 MESO centroid calls. These '
        'overlapping subsets are sensitivity checks, not independent experiments.')
    R.heading('A plausible technical mechanism, not a validated correction')
    R.p('A numeric fingerprint supports genomic-span-based TPM in the UW export. An approximate span-to-exon-union '
        'reweighting reduces median UW-UCSF rank discrepancy from 0.0559 to 0.0138 and restores MESO after feature '
        'reselection. Yet MESOMICS logistic recognition falls from 102/109 to 98/109 for these UW-based models. '
        'Restoring the patient\'s preferred label is not validation. Exact correction provenance and the right final '
        'harmonization remain unresolved. [5,8]')
    R.p('Source classification at 100% sample-held-out balanced accuracy demonstrates cohort differences; it does not '
        'mean 100% technical batch effect. Biology, grade, recurrence, treatment and measurement are confounded.', size=9.3, color=MUTED)

    R.new('Which genes influence the primary model?', 'RESULTS | FEATURE INTERPRETATION')
    R.p('Gene choice was statistical, not a handpicked list of mesothelioma mechanisms. Appendix A reports the '
        'ANOVA rank and F statistic for every selected gene. High F means a gene separates at least some of the four '
        'reference classes; it does not imply mesothelioma specificity, causal relevance or a treatment target.')
    contrib = read_table(ROOT/'results/lineage/feature_contributions.tsv')
    selected = contrib[:8] + contrib[-5:]
    R.table(['Gene', 'Patient TPM', 'Contribution: MESO minus LUAD'],
            [[r['gene'],fmt(r['case_tpm'],3),f"{float(r['logistic_margin_contribution']):+.6f}"] for r in selected],
            [130,130,272], size=9, pad=4)
    R.p('Shown: the eight largest positive and five most negative saved contributions to the primary logistic '
        'winner-versus-runner-up contrast. Each term equals the standardized patient rank times the MESO-minus-LUAD '
        'coefficient difference. Summed terms plus the intercept difference (-1.325163) reproduce the score gap '
        '(+1.445647). Contributions are not standalone gene effects: low expression can contribute positively, and '
        'correlated genes redistribute model weight.', size=9.4)
    R.heading('Keep the sensitivity contrast separate')
    R.p('The reference-switch audit instead decomposes MESO minus LUSC around a fixed TCGA median-rank anchor. '
        'Dropping original genes such as STX2, IRF6, TACSTD2 and CEACAM6 removes MESO-directed evidence; added genes '
        'include HNRNPA1L2, SNRPN and RBM43. The replacement model\'s 12 strongest LUSC-directed terms all have '
        'patient ranks below the MESO reference range; 11 also lie below the LUSC range. That is extrapolation, '
        'not a coordinated typical squamous pattern.')
    R.p('KRT14/KRT17 expression is compatible with a basal program; low TP63/SOX2/DSG3 and mesothelial-associated '
        'MSLN/CALB2/WT1 complicate a simple squamous reading. These are bulk RNA observations, not tumor-localized '
        'stains. TP63 RNA is not an isoform-specific p40 assay; zero TPM is not evidence of gene deletion. '
        'Pathway activity and cell mixture require separate analyses.', size=9.3, color=MUTED)

    R.new('How the 33-cancer atlas was constructed', 'METHODS | PCA AND UMAP')
    R.table(['Stage', 'Implementation and reason'], [
        ['Reference labels', 'Official GDC TCGA donor-to-project mapping, joined to Treehouse expression. Up to 100 available donors per project; seed 41; one specimen per donor. Labels guide sampling and later annotation, not PCA/UMAP fitting.'],
        ['Gene universe', '17,733 available shared protein-coding genes. Inherited catalog uses gene availability in public meningioma matrices as well as Treehouse, although the atlas contains no MEN samples. Patient assay availability excludes 25 missing symbols; patient expression values do not fit the map.'],
        ['Feature selection', 'Within-sample fractional gene ranks, then the 2,000 largest reference rank variances. No cancer labels or patient values in variance selection. These differ from the supervised classifier\'s 500 ANOVA genes.'],
        ['PCA', 'Centered, not gene-wise z-scaled, PCA with 50 components; randomized solver, seed 41. The 50 components retain 76.318% of reference variance. PC1 and PC2 show approximately 18.305% and 8.683%, or 26.988% together.'],
        ['UMAP', 'Fit on all 50 PCA components, not just PC1/PC2. Euclidean metric; n_neighbors=30; min_dist=0.25; seed and transform_seed=41; n_jobs=1; umap-learn 0.6.0, compatibility_layout=True. [9]'],
        ['Patient projection', 'Transform the patient through the reference-fitted PCA and UMAP. It does not move or define the reference layout. A projection still returns a location when the patient is unlike the references.'],
        ['Sensitivity', 'Seeds 7 and 123 at 30 neighbors, and 15/60 neighbors at seed 41. These are alternate settings on the same data, not new validation cohorts.'],
    ], [115,417], size=8.6, pad=6)
    R.heading('How to read the large plots')
    R.p('One point is one reference donor\'s selected tumor, not one cancer class. Colors and abbreviation labels identify '
        'known TCGA projects. Labels mark representative project locations; a project can occupy several islands and '
        'different projects can overlap. The patient is a red star. Dashed rectangles define the later enlargements.')
    R.p('PCA axes are linear combinations ordered by reference variation. A two-PC plot omits most variation. UMAP '
        'emphasizes local neighborhoods; island spacing, apparent density and global orientation are not calibrated '
        'biological or diagnostic distances. Neither plot assigns a diagnosis. [9,10]', size=9.4, color=MUTED)
    R.p('Reference variation can encode tissue, biological sex, immune/stromal composition and assay differences as '
        'well as cancer lineage. No nuisance-variable regression was applied to this exploratory map.',size=9.1,color=MUTED)

    R.figure('umap-atlas', 'Figure 2. UMAP of all 33 TCGA cancer projects',
             '3,041 reference tumors plus the projected patient. All projects are colored and abbreviation-labeled; the complete '
             'key follows the enlargements. The dashed region is enlarged in Figure 4. Labels annotate known projects, not '
             'newly inferred diagnostic clusters. TCGA has no MEN project.')
    R.figure('pca-atlas', 'Figure 3. PCA of all 33 TCGA cancer projects',
             'The same references and color key, shown on PC1 and PC2 (together approximately 27.0% of reference variance). '
             'The dashed region is enlarged in Figure 5. Patient neighbor counts elsewhere use all 50 PCs, not distance '
             'on this two-axis picture.')
    R.figure('umap-patient-zoom', 'Figure 4. Patient region in the UMAP atlas',
             'This enlargement preserves coordinates from Figure 2; it is not a newly fitted embedding. The 15 nearest 2D '
             'reference points are MESO in all five settings. Neighbor fractions are not probabilities, and a nearby '
             'projection does not remove the full-profile mismatch.')
    R.figure('pca-patient-zoom', 'Figure 5. Patient region on the first two PCs',
             'This is an enlargement of Figure 3, not a classifier. It shows only PC1/PC2. In the full 50-dimensional PCA '
             'space, 13 of 15 nearest references are MESO, one KICH and one ESCA; apparent two-dimensional neighbors '
             'need not be those same samples.')

    R.new('Complete cancer key and reference structure', 'ATLAS KEY | ALL 33 PROJECTS')
    projects = plot['projects']
    agree = {(r['space'],r['project']):float(r['same_project_agreement']) for r in read_table(ROOT/'results/tcga-umap/project_neighbor_agreement.tsv')}
    rows = []
    for p in projects:
        code = p['abbreviation']
        rows.append([f'<font color="{p["color"]}">■</font> {code}', p['name'],str(p['count']),
                     f'{100*agree["PCA50",code]:.1f}%',f'{100*agree["UMAP2D",code]:.1f}%'])
    R.table(['Project', 'Cancer group', 'N', 'PCA same label', 'UMAP same label'],rows,[72,270,35,77,78],size=8.2,pad=3,leading=10.1)
    R.p('Same-label agreement is the average fraction of each reference tumor\'s 15 nearest other reference tumors '
        'sharing its project. It describes this fitted reference, not held-out diagnostic accuracy. All 33 projects '
        'sum to 3,041 donors; a project may contain more than one histology. [6]', size=8.7, leading=12)

    R.new('Patient neighborhoods, map fidelity and outliers', 'RESULTS | QUANTITATIVE ATLAS CHECKS')
    R.table(['Representation', 'Patient\'s 15 nearest reference labels', '15th-distance percentile'],[
        ['All 17,733 gene ranks', '13 MESO; 1 ESCA; 1 UCEC', '100.0'],
        ['Selected 2,000 gene ranks', '15 MESO', '99.6'],
        ['PCA, 50 components', '13 MESO; 1 KICH; 1 ESCA', '96.5'],
        ['UMAP, 2 dimensions', '15 MESO', 'Not used as an outlier criterion'],
    ],[140,250,142],size=9)
    R.p('Distance percentiles compare the patient\'s distance to its 15th reference neighbor with each reference\'s '
        'distance to its own 15th other reference neighbor in the same space. The full-rank distance exceeds every '
        'reference value. The patient\'s PCA reconstruction residual also exceeds every fitted reference residual; '
        'comparison with fitted references is an optimistic baseline. These are descriptive mismatch diagnostics, '
        'not externally calibrated rejection thresholds.')
    R.table(['Reference property', 'Observed result', 'What it does not establish'],[
        ['Same-project neighbor agreement', 'Full ranks 84.6%; PCA50 83.9%; UMAP 83.7%; random baseline 3.1%', 'Patient diagnostic accuracy or population prevalence'],
        ['PCA-to-UMAP trustworthiness', '0.994 at 15 neighbors', 'Reliability of the out-of-sample patient projection'],
        ['Exact patient-neighbor overlap', 'Only 6/15 shared between PCA50 and UMAP', 'Agreement about every neighboring specimen'],
        ['Projection sensitivity', '15/15 MESO neighbors in all five UMAP runs', 'Five independent validations or a probability of MESO'],
    ],[150,200,182],size=8.8)
    R.heading('Unsupervised groups versus known projects')
    R.p('HDBSCAN (minimum cluster size 30, minimum samples 10) was applied separately in PCA50 and UMAP2D. '
        'It may leave points unassigned. PCA yields 22 groups with 82.0% coverage; UMAP yields 31 with 97.7% coverage. '
        'Adjusted Rand / adjusted mutual information are 0.423 / 0.775 in PCA and 0.607 / 0.846 in UMAP when noise '
        'is included as one group. Among assigned samples they are 0.656 / 0.895 and 0.620 / 0.863 respectively.')
    R.p('These adjusted agreement measures compare reference cluster membership with project labels; they are not '
        'percentages of correct patient diagnoses. UMAP changes density and can split structures. MESO-dominant '
        'reference groups contain 65/87 MESO in PCA and 79/87 in UMAP without other labels, but the patient was not '
        'formally assigned an HDBSCAN cluster. [10]', size=9.4, color=MUTED)

    R.new('Interpretation and prioritized next work', 'DISCUSSION')
    R.heading('What the present evidence supports')
    R.p('Within the investigated reference sets, MESO is the most consistent represented RNA resemblance. This is '
        'supported by primary classifier ranking, selected-gene and full-gene neighborhoods, and repeated UMAP '
        'projection. It is useful directional evidence for joint review with morphology, protein stains, DNA findings '
        'and anatomic imaging. No numerical probability of mesothelioma is established.')
    R.heading('What remains unresolved')
    R.table(['Limitation', 'Consequence'],[
        ['Source and class are entangled', 'A model may use study-specific processing or composition differences as lineage signals.'],
        ['Patient full-profile mismatch', 'The nearest available class can still be distant; 2D compression can conceal this.'],
        ['Incomplete competing labels', 'No TCGA MEN project; four-class classifiers do not encompass all relevant diagnoses.'],
        ['Assay and tissue mixture', 'Ranks do not identify the cell of origin of a signal or quantify brain/immune/stromal fractions.'],
        ['Post-hoc sensitivity analyses', 'Models that restore MESO cannot be chosen as replacements without independent validation.'],
        ['Discordant clinical reports', 'Computational resemblance cannot resolve the Caris-Brigham pathology disagreement.'],
    ],[170,362],size=9)
    R.heading('A sequence that could increase confidence')
    for text in [
        '<b>1. Reconcile the existing tissue evidence.</b> Review brain and node slides/blocks, both clinical reports and '
        'imaging together with an expert pathology team. Retrieve final OncoScan if available; confirm specimen and '
        'assay coverage before interpreting discrepant copy-number calls. Review stains already done before adding tests. [1,11]',
        '<b>2. Resolve reference provenance and validate across studies.</b> Confirm exact TPM/length handling and donor '
        'links; where feasible use compatible existing count matrices. Freeze a model and evaluate independent disease- '
        'and study-balanced references, including outside-class challenges and externally calibrated rejection behavior.',
        '<b>3. Explain assay and mixture effects.</b> Use comparable references, assay-bridge samples if available, '
        'and controlled brain/immune/stromal mixtures. Any deconvolution is a further analysis with its own validation; '
        'it has not been performed here.',
    ]:
        R.p(text,size=9.6,leading=14)
    R.p('Hippo-YAP/TEAD activation, NF2/BAP1 status, MTAP loss, treatment response and trial eligibility are distinct '
        'questions. None is inferred from the classifier or atlas position alone.', size=9.4, color=MUTED)

    R.new('Sources, software and reproducibility', 'REFERENCES & DATA AVAILABILITY')
    refs = [
        ('1', 'Patient data and clinical context', 'Existing July brain-specimen expression export, SHA256 '
         'd79d9f534e22ed9ccbcbb734e243baba52dc38307a652b956767469fb67baa20; pinned repository commit '
         'aa799a7d22a5c03faffce5e6807d851449ac0a9d. Caris amendment 7 Sep; Brigham review 20 Nov; node reports '
         '13/18 Nov 2026. Clinical records reviewed through 5 Dec; no new clinical record retrieval for this PDF.', None),
        ('2', 'UCSF meningioma development data', 'GSE183653_meningioma_tpm.csv.gz and series/sample metadata. '
         '185 matrix columns, 183 adult samples retained.', 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183653'),
        ('3', 'UCSC Treehouse Tumor Compendium 25.01 PolyA', 'Exact Xena dataset: Tumor-25.01-Polya_hugo_log2tpm_58581genes_2025-02-27.tsv. '
         'GSE268099 is an older release and is not the source of this atlas.', 'https://xenabrowser.net/datapages/?dataset=Tumor-25.01-Polya_hugo_log2tpm_58581genes_2025-02-27.tsv&host=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu'),
        ('4', 'MESOMICS independent mesothelioma data', 'FPKM matrices and sample overview; unique-donor selection before comparisons. '
         'Public data repository: github.com/IARCbioinfo/MESOMICS_data.', 'https://doi.org/10.1038/s41588-023-01321-1'),
        ('5', 'UW/Fred Hutch meningioma reference', 'GSE252291_UWFHCC_log2tpm_122823.txt.gz; 279 columns. '
         'The published combined landscape and this exact matrix are distinct objects; correction provenance remains unverified.', 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252291'),
        ('6', 'NCI Genomic Data Commons', 'Official TCGA project abbreviations and donor/project mapping used for atlas labels.', 'https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tcga-study-abbreviations'),
    ]
    for n,title,body,url in refs:
        link = f'<link href="{html.escape(url,quote=True)}" color="{TEAL}">{title}</link>' if url else title
        R.p(f'<b>[{n}] {link}.</b> {body}',size=9,leading=13,gap=10)
    R.heading('Preserved source artifacts')
    R.p('Local scripts: classify_lineage.py, lineage_sensitivity.py and tcga_umap.py. Original outputs and input/output '
        'SHA256 manifests are retained under results/lineage, results/lineage-sensitivity and results/tcga-umap. '
        'Reference fetch manifests preserve exact files, downloads and sample selections. The supplemental archive '
        'contains readable methods, gene tables, figure metadata and derived report provenance.',size=9.3)

    R.new('Methods references and scope of reproduction', 'REFERENCES & REPRODUCIBILITY')
    refs2 = [
        ('7', 'scikit-learn methods', 'ANOVA feature selection, StandardScaler, multinomial LogisticRegression and PCA. '
         'Run versions are recorded, rather than assuming current defaults reproduce a prior model.', 'https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.LogisticRegression.html'),
        ('8', 'GENCODE v39 annotation and reference audit', 'UCSC transcript table used for genomic spans and approximate exon '
         'unions. Length reweighting is a sensitivity experiment, not transcript-effective-length recovery.', 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV39.txt.gz'),
        ('9', 'UMAP transformation of new samples', 'Reference fitting followed by transform for unseen samples. '
         'Distribution mismatch can make an apparently plausible projection unreliable.', 'https://umap-learn.readthedocs.io/en/latest/transform.html'),
        ('10', 'UMAP and clustering caveats', 'Density is not fully preserved and apparent clusters can be split by embedding. '
         'Reference clustering metrics are descriptive.', 'https://umap-learn.readthedocs.io/en/latest/clustering.html'),
        ('11', 'IMIG consensus on pathologic diagnosis (2024)', 'Integrated morphology, immunophenotype, molecular evidence '
         'and clinical/radiologic context guide diagnosis; computational RNA resemblance does not replace them.', 'https://doi.org/10.5858/arpa.2023-0304-RA'),
    ]
    for n,title,body,url in refs2:
        R.p(f'<b>[{n}] <link href="{html.escape(url,quote=True)}" color="{TEAL}">{title}</link>.</b> {body}',size=9.3,leading=13.2,gap=10)
    R.table(['Component', 'Recorded version / settings'],[
        ['Numerical analysis environment', 'Python 3.13.14; scikit-learn 1.10.0; seed 41'],
        ['UMAP', 'umap-learn 0.6.0; compatibility_layout=True; transform_seed=41'],
        ['Report preparation', 'Existing project environment for figures/descriptive gene export; bundled ReportLab/pypdf runtime for document assembly'],
        ['New work for this report', 'Re-render saved coordinates; recompute descriptive feature-selection metadata without estimator fitting; assemble and verify PDF'],
    ],[175,357],size=8.8)
    R.p('The complete 500-gene and 2,000-gene inventories are printed below. CSV attachments carry additional annotations, '
        'precise numeric values, class rank summaries and source IDs. The larger 17,733-gene atlas availability/variance '
        'table is attached as well. Gene-level annotations do not imply mutations, pathway activation, mechanism or '
        'tumor-cell origin. Patient names, dates of birth and medical-record numbers are not printed; attachments retain '
        'original source-file identifiers for audit.',size=9.4)

    R.new('Appendix A. What each classifier-gene column means', 'COMPLETE FEATURE INVENTORY')
    R.p('The following pages enumerate <b>all 500 genes in the final primary four-class panel</b>, ordered by ANOVA '
        'selection rank. This is the common panel for both primary models. It is not the panel from each held-out fold, '
        'the UW replacement panel, or an independent mesothelioma gene signature.')
    R.table(['Column', 'Definition / interpretation'],[
        ['Rank and F', 'Reference-only ANOVA feature rank and F statistic across the four classes. All genes were selected by this same rule, not individually chosen from literature. F is descriptive selection evidence; no clinical significance threshold or gene-level causal claim is implied.'],
        ['Gene', 'Exact feature symbol retained by the original model. The attached CSV adds approved HGNC symbols and identifiers where available; historical NOV is retained as a model feature and mapped to approved CCN3.'],
        ['Patient TPM', 'Expression value in the original processed patient export after alias aggregation. TPM is not a cell fraction, mutation test or calibrated cross-study abundance.'],
        ['Highest class', 'Class with the highest mean rank in the development references. This is descriptive direction, not the cancer a gene diagnoses. A gene can be selected because it is low in one class or separates a different pair.'],
        ['Patient rank', 'Fractional rank over all 17,719 shared classifier genes, not just this panel.'],
        ['Contribution', 'Saved primary logistic MESO-minus-LUAD contribution. Positive favors MESO relative to LUAD within this fitted model; negative favors LUAD. This is not the MESO-minus-LUSC sensitivity-audit contrast.'],
    ],[100,432],size=9)
    R.heading('Where the genes and measurements came from')
    R.p('Candidate identities came from the shared public gene catalogs and HGNC mapping. Training expression came '
        'from UCSF GSE183653 (MEN) and Treehouse 25.01 TCGA (MESO, LUAD, LUSC). Patient values came from the existing '
        'July expression export. The attached classifier_genes.csv gives precise statistics, source identifiers and '
        'four class-median ranks; methods.json documents how every field was generated.')
    R.p('Selection ranks/F and class summaries were reconstructed for this appendix from the same reference ranks, '
        'without refitting a classifier. The exported gene set was checked against the saved 500-gene contribution '
        'table. Scores and stored predictions remain unchanged. The chosen 500-gene panel was not stable to all '
        'reference changes: only 175 overlapped the UW-replacement panel.',color=MUTED)

    ordered = sorted(genes,key=lambda r:int(r['anova_rank']))
    for start in range(0,500,50):
        chunk=ordered[start:start+50]
        R.new(f'Appendix A. Classifier genes {start+1}-{start+len(chunk)}', 'ALL 500 PRIMARY FEATURES')
        R.p('Selection: top 500 reference ANOVA F statistics. Contribution = primary logistic MESO minus LUAD. '
            'Full class medians, annotations and source IDs are in the embedded CSV.',size=8.4,leading=11.5,gap=8)
        rows=[]
        for r in chunk:
            rows.append([r['anova_rank'],r['gene'],fmt(r['anova_f'],2),fmt(r['case_tpm'],3),
                         r['highest_mean_rank_class'],fmt(r['case_rank'],4),f"{float(r['logistic_margin_contribution']):+.4f}"])
        R.table(['Rank','Gene','ANOVA F','Patient TPM','Highest class','Patient rank','Contribution'],rows,
                [33,98,71,82,75,74,99],size=7.9,pad=1,leading=10)

    R.new('Appendix B. Features used for PCA and UMAP', 'COMPLETE ATLAS FEATURE INVENTORY')
    R.p('The atlas uses a different selection rule and a different gene set from the classifiers: '
        '<b>2,000 genes with the greatest variance of within-sample fractional ranks</b> across the 3,041 reference '
        'tumors. Cancer labels and patient expression values were not used to rank this variance. The classifier and '
        'atlas selected panels overlap by 57 genes.')
    R.p('Variance was calculated over 17,733 shared genes using population variance (ddof=0). Genes were not '
        'standardized to equal variance before PCA. Consequently, naturally variable ranked features contribute '
        'more to the reference variation. This captures broad lineage and composition patterns; technical variation '
        'can also be represented. The cutoff of 2,000 is a research choice, not a clinically validated optimal panel.')
    R.table(['Field', 'Meaning'],[
        ['Selection rank', 'Descending reference rank variance; ties are ordered deterministically for reporting.'],
        ['Gene', 'Shared approved protein-coding gene symbol selected for PCA; UMAP consumes the resulting 50 PCs, rather than the genes directly.'],
        ['Variance', 'Variance of fractional ranks across reference tumors. It is unitless and not a differential-expression p-value.'],
        ['Source', 'Treehouse 25.01 PolyA expression for the 3,041 selected TCGA donors; exact selection is in sample_selection.tsv and the atlas manifests.'],
    ],[110,422],size=9.5)
    R.p('All 2,000 selected features follow in ordered tables. The attached atlas_genes.csv contains the same inventory '
        'at full precision. The attached atlas_gene_universe.csv contains all 17,733 shared genes, their variance and '
        'selection status. No absent patient feature was imputed as zero. The full public universe inherited gene '
        'availability constraints from the preceding meningioma reference work; this is documented rather than '
        'represented as an unconstrained all-gene atlas.',color=MUTED)
    ag = sorted(atlas_genes,key=lambda r:int(r['variance_rank']))
    for start in range(0,2000,156):
        chunk=ag[start:start+156]
        R.new(f'Appendix B. Atlas genes {start+1}-{start+len(chunk)}', 'ALL 2,000 PCA/UMAP FEATURES')
        R.p('Ordered by reference rank variance. Read downward within each of the three blocks, then move right. '
            'Variance is descriptive, not a p-value.',size=8.4,leading=11.5,gap=8)
        block=52
        rows=[]
        for i in range(min(block,len(chunk))):
            row=[]
            for j in range(3):
                k=j*block+i
                if k<len(chunk):
                    r=chunk[k];row.extend([r['variance_rank'],r['gene'],fmt(r['reference_rank_variance'],5)])
                else:row.extend(['','',''])
            rows.append(row)
        R.table(['#','Gene','Variance']*3,rows,[28,91,58,28,91,58,28,92,58],size=7.6,pad=1.2,leading=9)

    neighbors=read_table(ROOT/'results/tcga-umap/patient_neighbors.tsv')
    for space,label in [('all_gene_ranks','Full 17,733-gene ranks'),('PCA50','PCA: all 50 components'),('UMAP2D','UMAP: two dimensions')]:
        R.new(f'Appendix C. Exact neighbors: {label}', 'AUDIT TABLE | TOP 15 REFERENCES')
        selected=[r for r in neighbors if r['space']==space and int(r['neighbor_rank'])<=15]
        R.table(['Rank','Public reference sample','Project','Distance in this space'],
                [[r['neighbor_rank'],r['sample'],r['project'],fmt(r['distance'],6)] for r in selected],
                [42,255,70,165],size=9,pad=6)
        R.p('Distances are Euclidean within the named representation; values across representations have different '
            'scales. References are ordered by the stored patient-neighbor result. These are public TCGA sample IDs, '
            'not additional patient specimens. Project labels are observational reference annotations, not patient '
            'diagnostic probabilities.',size=9.5)

    dest=R.finish()
    sources=[ROOT/'analysis/build_research_report.py',ROOT/'analysis/export_research_appendices.py',ROOT/'analysis/plot_research_atlas.py',
             ROOT/'results/lineage/manifest.json',ROOT/'results/lineage/summary.json',ROOT/'results/lineage/case_scores.tsv',
             ROOT/'results/lineage-sensitivity/manifest.json',ROOT/'results/lineage-sensitivity/summary.json',
             ROOT/'results/tcga-umap/manifest.json',ROOT/'results/tcga-umap/summary.json',TAB/'methods.json',FIG/'atlas-metadata.json']
    manifest={'date':'2026-12-13','research_status':'Inconclusive; mesothelioma resemblance signal',
              'page_count':len(R.pages),'new_models_fitted':False,'patient_upload':False,
              'source_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
              'output_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [dest,OUT/'report-page-index.json']}}
    (OUT/'report-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    with zipfile.ZipFile(OUT/'research-report-supplement.zip','w',zipfile.ZIP_DEFLATED) as z:
        for folder in [TAB,FIG]:
            for p in sorted(folder.iterdir()):
                if p.suffix in ['.csv','.tsv','.json','.svg']:
                    z.write(p,p.relative_to(BASE))
        for p in [OUT/'report-manifest.json',OUT/'report-page-index.json']:
            z.write(p,p.name)
        z.writestr('README.txt','Supplement to the December 13, 2026 bulk RNA research report.\n'
                   'Tables contain all classifier/atlas genes, precise scores and source metadata.\n'
                   'Vector figures reuse saved coordinates; no model was refitted for report preparation.\n'
                   'The patient interpretation remains inconclusive. No raw patient expression matrix is included.\n')
    print(json.dumps({'pdf':str(dest),'pages':len(R.pages),'classifier_genes':len(genes),'atlas_genes':len(ag),
                      'bytes':dest.stat().st_size},indent=2))


if __name__=='__main__':
    main()
