"""Run on the machine holding the tumour DNA BAM. Pulls the reads behind the IGV-style chr9p view.
Usage: python3 chr9p_reads_extract.py BAM SAMTOOLS ALL_BED > chr9p_reads.json
Filters match the depth tables: mapping quality >= 20, no secondary/supplementary/unmapped reads.
Windows were chosen by rule (see notes/copy-number-loh-2026-12-28.md, addendum 2)."""
import sys, re, json, subprocess, collections
BAM, ST, BED = sys.argv[1:4]
READ_WINDOWS = [  # key, gene, snp position (1-based), window centre
    ("kept", "FREM1", 14846038), ("onelost", "DCTN3", 34614684), ("deleted", "IZUMO3", 24545515)]
PANEL_SNPS = [("MTAP", 21864536), ("CDKN2A", 21968160)]
HALF = 300
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
def reads(lo, hi):
    out = subprocess.run([ST, "view", "-q", "20", "-F", "0x904", BAM, f"chr9:{lo}-{hi}"], capture_output=True, text=True).stdout
    for l in out.splitlines():
        f = l.split("\t"); yield int(f[1]), int(f[3]), f[5], f[9]
def walk(pos, cigar, seq, snp):
    """return (end, base at snp or None, list of (start,end) aligned blocks)"""
    r, q, base, blocks = pos, 0, None, []
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "M=X":
            if r <= snp < r + n: base = seq[q + snp - r]
            blocks.append((r, r + n - 1)); r += n; q += n
        elif op in "DN":
            if r <= snp < r + n: base = "-"
            r += n
        elif op in "IS": q += n
    return r - 1, base, blocks
targets = [(int(s), int(e), g) for c, s, e, g in (l.rstrip().split("\t")[:4] for l in open(BED)) if c == "chr9"]
res = {"reads": {}, "panel": {}}
for key, gene, snp in READ_WINDOWS:
    lo, hi = snp - HALF, snp + HALF
    rr = []
    for flag, pos, cigar, seq in reads(lo, hi):
        end, base, _ = walk(pos, cigar, seq, snp)
        rr.append([pos, end, 1 if flag & 16 else 0, base or ""])
    res["reads"][key] = dict(gene=gene, snp=snp, lo=lo, hi=hi, reads=rr,
                             targets=[[s + 1, e, g] for s, e, g in targets if e >= lo and s <= hi])
def cover(lo, hi, snp):
    dep = [0] * (hi - lo + 1); alle = collections.Counter()
    for flag, pos, cigar, seq in reads(lo, hi):
        end, base, blocks = walk(pos, cigar, seq, snp)
        if base: alle[base] += 1
        for a, b in blocks:
            for x in range(max(a, lo), min(b, hi) + 1): dep[x - lo] += 1
    return dep, dict(alle)
for gene, snp in PANEL_SNPS:
    lo, hi = snp - HALF, snp + HALF
    dep, alle = cover(lo, hi, snp)
    res["panel"][gene] = dict(snp=snp, lo=lo, hi=hi, depth=dep, alleles=alle,
                              targets=[[s + 1, e, g] for s, e, g in targets if e >= lo and s <= hi])
json.dump(res, sys.stdout)
