"""IGV-style view of chromosome 9p in the tumour exome. Writes one self-contained HTML page.
Inputs (results/cdkn2a-check/): chr9p_reads.json (from chr9p_reads_extract.py), chr9_all_targets.cov,
chr9_het.tsv, panel_all.genes, panel9.cov.  Output: results/cdkn2a-check/chr9p_igv_view.html
Run from the project root: python3 analysis/plot_chr9p_igv.py"""
import json, statistics as st, collections, pathlib
D = pathlib.Path("results/cdkn2a-check")
LO, HI = 14.0e6, 40.0e6
KEPT, DEL, LOST = (14.49e6, 20.98e6), (21.38e6, 29.49e6), (29.49e6, 40.84e6)
panel = {l.strip() for l in open(D / "panel_all.genes")}
T = [(int(s), int(e), g, int(b) / (int(e) - int(s))) for c, s, e, g, b in
     (l.rstrip().split("\t") for l in open(D / "chr9_all_targets.cov"))]
ordinary = [x for x in T if x[2] != "." and not set(x[2].split(",")) & panel and not x[2].startswith("IFN")]
inreg = lambda x, r: r[0] <= x < r[1]
base = st.median(x[3] for x in ordinary if inreg(x[0], KEPT))
tg = [[round((s + e) / 2e6, 4), round(d / base, 3), g] for s, e, g, d in ordinary if LO <= s < HI]
reg_med = {k: round(st.median(x[3] for x in ordinary if inreg(x[0], r)) / base, 2)
           for k, r in (("kept", KEPT), ("deleted", DEL), ("onelost", LOST))}
het = [(int(a), float(b)) for c, a, b in (l.split() for l in open(D / "chr9_het.tsv"))]
hv = [[round(a / 1e6, 4), round(max(b, 1 - b), 3)] for a, b in het if LO <= a < HI and 0.05 < b < 0.95]
reg_af = {}
for k, r in (("kept", KEPT), ("deleted", DEL), ("onelost", LOST)):
    v = [max(b, 1 - b) for a, b in het if inreg(a, r) and 0.05 < b < 0.95]
    reg_af[k] = dict(n=len(v), median=round(st.median(v), 2), balanced=sum(1 for x in v if x <= 0.65))
# deep-sequenced panel genes: per-gene median coding-exon depth against the 9q panel median
P = [(int(s), int(e), g, int(b) / (int(e) - int(s))) for c, s, e, g, b in
     (l.rstrip().split("\t") for l in open(D / "panel9.cov"))]
pg = collections.defaultdict(list)
for s, e, g, d in P: pg[g].append((s, d))
pbase = st.median(d for s, e, g, d in P if s > 60e6)
q_gene = sorted(st.median(d for s, d in v) / pbase for g, v in pg.items() if v[0][0] > 60e6)
pgenes = [[g, round(min(s for s, d in v) / 1e6, 3), round(st.median(d for s, d in v) / pbase, 3), len(v)]
          for g, v in pg.items() if LO <= v[0][0] < HI]
pgenes.sort(key=lambda x: x[1])
reads = json.load(open(D / "chr9p_reads.json"))
data = dict(tg=tg, hv=hv, reg_med=reg_med, reg_af=reg_af, base=round(base, 1), pbase=round(pbase),
            pgenes=pgenes, q_range=[round(q_gene[0], 2), round(q_gene[-1], 2)], q_n=len(q_gene),
            reads=reads["reads"], panel=reads["panel"], regions=dict(kept=KEPT, deleted=DEL, onelost=LOST))
html = open("analysis/chr9p_igv_template.html").read().replace("/*DATA*/", json.dumps(data, separators=(",", ":")))
(D / "chr9p_igv_view.html").write_text(html)
print("two-copy baseline depth", round(base, 1), "| region medians", reg_med, "| allele", reg_af)
print("panel 9q median", round(pbase), "9q per-gene range", data["q_range"], "n", len(q_gene)); print(pgenes)
