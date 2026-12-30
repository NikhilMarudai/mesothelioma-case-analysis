"""Off-target read density around each deep-sequenced panel gene on chr9: reads inside the gene span +/- FLANK
but more than PAD from any capture target. Matches CDKN2A against other genes that sit next to dense probes.
Usage: python3 chr9_panel_gene_offtarget.py BAM SAMTOOLS ALL_TARGETS_BED PANEL_GENES > table.tsv"""
import sys, subprocess, bisect, collections
BAM, ST, BED, PANEL = sys.argv[1:5]; PAD, FLANK = 1000, 15000
panel = {l.strip() for l in open(PANEL)}
tg, span = [], {}
for l in open(BED):
    c, s, e, g = l.rstrip().split("\t")[:4]
    if c != "chr9": continue
    s, e = int(s), int(e); tg.append((s - PAD, e + PAD))
    for x in g.split(","):
        if x in panel: a = span.get(x, (s, e)); span[x] = (min(a[0], s), max(a[1], e))
tg.sort(); m = []
for s, e in tg:
    if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
    else: m.append([s, e])
starts = [x[0] for x in m]
def on(p):
    i = bisect.bisect_right(starts, p) - 1
    return i >= 0 and p <= m[i][1]
def offlen(a, b):
    L = b - a
    for s, e in m:
        if e < a: continue
        if s > b: break
        L -= max(0, min(e, b) - max(s, a))
    return L
SUB = 2000  # sub-bin size for the hotspot-robust median
print("gene\tstart_mb\tspan_kb\tofftarget_kb\treads\treads_per_kb\tsubbins\tmedian_reads_per_2kb\tmean_trimmed10\tshare_empty")
for g, (s, e) in sorted(span.items(), key=lambda kv: kv[1]):
    a, b = s - FLANK, e + FLANK
    out = subprocess.run([ST, "view", "-q", "20", "-F", "0xD04", BAM, f"chr9:{a}-{b}"], capture_output=True, text=True).stdout
    n = 0; sub = collections.Counter()
    for l in out.splitlines():
        f = l.split("\t", 10); p = int(f[3])
        if a <= p <= b and not on(p) and not on(p + len(f[9])): n += 1; sub[(p - a) // SUB] += 1
    L = offlen(a, b)
    v = sorted(sub[k] for k in range((b - a) // SUB) if offlen(a + k * SUB, a + (k + 1) * SUB) >= SUB)
    t = v[: max(1, int(len(v) * 0.9))]
    print(g, round(s / 1e6, 2), round((e - s) / 1e3, 1), round(L / 1e3, 1), n, round(n / L * 1e3, 2), len(v),
          v[len(v) // 2] if v else "NA", round(sum(t) / len(t), 2) if v else "NA", round(sum(1 for x in v if x == 0) / len(v), 2) if v else "NA", sep="\t")
