"""Narrated video: why CDKN2A reads as deleted although its exons hold over a thousand reads.
Each beat is one still frame (SVG drawn here, rasterised by headless Chrome) plus one narration clip
(Piper voice, references/voices/en_GB-alan-medium.onnx); ffmpeg joins them.
Numbers come from results/cdkn2a-check/ (see notes/copy-number-loh-2026-12-28.md, addenda 2-4).
Run from the project root: python3 analysis/build_cdkn2a_video.py [--frames-only]
Output: results/cdkn2a-check/video/{cdkn2a_explained.mp4, script.md, frames/}"""
import json, re, subprocess, sys, pathlib, random, textwrap, math, csv
OUT = pathlib.Path("results/cdkn2a-check/video"); FR = OUT / "frames"; FR.mkdir(parents=True, exist_ok=True)
D = pathlib.Path("results/cdkn2a-check")
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
PIPER = pathlib.Path("references/voices/en_GB-alan-medium.onnx")
W, H = 1920, 1080
INK, MUTE, LINE, SOFT = "#1b1f24", "#5b6470", "#c8cdd4", "#eef0f3"
A, B, GREY, HI, DEL = "#2a6fbd", "#e07b2e", "#aab1bb", "#1b1f24", "#fbeee0"
F = 'font-family="Helvetica Neue,Helvetica,Arial,sans-serif"'

def T(x, y, s, size=30, w=400, fill=INK, anchor="start"):
    return f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{w}" fill="{fill}" text-anchor="{anchor}" {F}>{s}</text>'
def R(x, y, w, h, fill, rx=0, stroke="none", sw=1, extra=""):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>'
def L(x1, y1, x2, y2, stroke=MUTE, sw=2, dash=""):
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}" stroke-width="{sw}" {"stroke-dasharray=" + chr(34) + dash + chr(34) if dash else ""}/>'
def cell(x, y, k, label, normal=False, s=1.0):
    w, h = 110 * s, 130 * s
    o = R(x, y, w, h, "#fff" if normal else "#f1f2f4", 28 * s, "#8f96a0" if normal else "#b4bac3", 2, 'stroke-dasharray="7 5"' if normal else "")
    if k >= 1: o += R(x + 32 * s, y + 22 * s, 17 * s, 86 * s, A, 8 * s)
    if k == 2: o += R(x + 61 * s, y + 22 * s, 17 * s, 86 * s, B, 8 * s)
    return o + T(x + w / 2, y + h + 30 * s, label, 22 * s, fill=MUTE, anchor="middle")

# ---------------- data ----------------
gw = json.load(open(D / "panel_gene_depth_genomewide.json"))
og = list(csv.DictReader(open(D / "panel_gene_offtarget.tsv"), delimiter="\t"))

# ---------------- scenes: each returns SVG for the stage (y 170..880), cumulative in `step` ----------------
def s_puzzle(step):
    o = R(160, 250, 700, 460, "#fff", 12, LINE, 2) + T(210, 320, "Reads at CDKN2A", 34, fill=MUTE)
    o += T(210, 470, "1,057", 150, 700) + T(210, 540, "reads at one position", 32) + T(210, 590, "split 565 / 492 between the two parental versions", 28, fill=MUTE)
    pile = "".join(R(215 + (i % 40) * 15, 640 - (i // 40) * 9, 12, 6, GREY) for i in range(120))
    o += pile
    if step >= 1:
        o += R(1060, 250, 700, 460, "#fff", 12, LINE, 2) + T(1110, 320, "Caris copy-number call", 34, fill=MUTE)
        o += T(1110, 470, "Deleted", 150, 700) + T(1110, 540, "zero copies in the tumour", 32) + T(1110, 590, "p16 protein absent on staining", 28, fill=MUTE)
        o += T(960, 500, "?", 130, 700, anchor="middle", fill="#a15c00")
    return o

def frag(rng, x0, y0, w, h, n, colours=(GREY,)):
    o = ""
    for i in range(n):
        x, y, a = x0 + rng.random() * (w - 70), y0 + rng.random() * (h - 12), rng.uniform(-25, 25)
        o += f'<rect x="{x:.0f}" y="{y:.0f}" width="62" height="9" rx="3" fill="{rng.choice(colours)}" transform="rotate({a:.0f} {x + 31:.0f} {y + 4:.0f})"/>'
    return o

def s_capture(step):
    rng = random.Random(4)
    o = R(140, 230, 520, 560, "#fff", 40, "#8f96a0", 3) + T(400, 215, "DNA from the tissue, in fragments", 30, anchor="middle")
    o += frag(rng, 170, 260, 460, 500, 95) + T(400, 835, "tumour cells and normal cells mixed", 26, fill=MUTE, anchor="middle")
    if step >= 1:
        o += T(1010, 215, "Probes: short baits that match chosen genes", 30, anchor="middle")
        for i in range(5):
            y = 290 + i * 96
            o += R(800, y, 150, 16, HI, 8) + T(775, y + 15, "probe", 20, fill=MUTE, anchor="end")
            o += R(812 + (i % 2) * 20, y - 14, 62, 9, GREY, 3) + R(880 - (i % 3) * 12, y + 22, 62, 9, GREY, 3)
        o += L(670, 510, 760, 510, MUTE, 3) + f'<path d="M760,510 l-16,-9 v18 z" fill="{MUTE}"/>'
        o += T(960, 800, "fragments that match stick;", 24, fill=MUTE, anchor="middle") + T(960, 832, "the rest is washed away", 24, fill=MUTE, anchor="middle")
    if step >= 2:
        o += R(1290, 250, 500, 250, "#fff", 12, LINE, 2) + T(1320, 300, "Gene with few probes", 28, 600)
        o += "".join(R(1320 + i * 60, 330, 44, 12, HI, 6) for i in range(2)) + "".join(R(1320 + (i % 7) * 66, 380 + (i // 7) * 18, 58, 9, GREY, 3) for i in range(4))
        o += T(1320, 470, "4 reads", 34, 700)
        o += R(1290, 530, 500, 290, "#fff", 12, LINE, 2) + T(1320, 580, "Gene with many probes", 28, 600)
        o += "".join(R(1320 + i * 46, 610, 36, 12, HI, 6) for i in range(10)) + "".join(R(1320 + (i % 7) * 66, 655 + (i // 7) * 18, 58, 9, GREY, 3) for i in range(20))
        o += T(1320, 790, "20 reads, from the same amount of DNA", 30, 700)
    return o

def s_equation(step):
    o = T(960, 330, "reads at a gene", 60, 700, anchor="middle") + T(960, 420, "=", 60, 400, anchor="middle")
    o += R(250, 470, 640, 190, "#fff", 14, A, 4) + T(570, 550, "copies of that DNA", 44, 700, anchor="middle") + T(570, 610, "in the mixture of cells", 32, fill=MUTE, anchor="middle")
    o += T(960, 585, "×", 70, 400, anchor="middle")
    o += R(1030, 470, 640, 190, "#fff", 14, HI, 4) + T(1350, 550, "how well the probes", 44, 700, anchor="middle") + T(1350, 610, "pull that gene", 32, fill=MUTE, anchor="middle")
    if step >= 1:
        o += T(570, 720, "what we want to know", 30, fill=A, anchor="middle", w=600) + T(1350, 720, "differs gene to gene, and is not known to us", 30, anchor="middle", w=600)
        o += T(960, 820, "Across 680 deep-sequenced genes in this sample, depth runs from about 70 to 6,500.", 30, fill=MUTE, anchor="middle")
    return o

def s_ambiguity(step):
    def opt(x, title, k, eff, note):
        o = R(x, 220, 760, 590, "#fff", 12, LINE, 2) + T(x + 40, 280, title, 34, 700)
        for i in range(5): o += cell(x + 40 + i * 135, 310, 2 if i == 4 else k, "normal" if i == 4 else "tumour", i == 4, 0.9)
        n = (8 if k == 2 else 0) + 2
        o += T(x + 40, 540, f"{n} of 10 possible copies", 30) + R(x + 40, 560, 680, 22, "#fff", 0, LINE) + R(x + 40, 560, 68 * n, 22, GREY)
        o += T(x + 40, 640, f"× probes that pull {eff}", 30) + T(x + 40, 740, "= about 1,000 reads", 52, 700) + T(x + 40, 785, note, 24, fill=MUTE)
        return o
    o = opt(160, "A. The tumour kept both copies", 2, "ordinarily", "split 50 / 50")
    if step >= 1: o += opt(1000, "B. The tumour has no copy", 0, "five times better", "split 50 / 50: only normal cells contribute")
    return o

def s_neighbours(step):
    x0, x1, lo, hi = 200, 1720, 20.0, 30.5; X = lambda m: x0 + (m - lo) / (hi - lo) * (x1 - x0)
    o = R(X(21.38), 230, X(29.49) - X(21.38), 560, DEL) + T((X(21.38) + X(29.49)) / 2, 265, "segment called deleted, 21.4 to 29.5 Mb", 26, fill=MUTE, anchor="middle")
    base = 700; Y = lambda v: base - v * 3.2
    o += L(x0, base, x1, base, MUTE, 2) + "".join(L(X(m), base, X(m), base + 10) + T(X(m), base + 40, f"{m} Mb", 22, fill=MUTE, anchor="middle") for m in (20, 22, 24, 26, 28, 30))
    o += L(x0, Y(100), x1, Y(100), MUTE, 1.5, "8 6") + T(x0 - 14, Y(100) + 8, "100%", 22, fill=MUTE, anchor="end") + T(x0 - 14, base + 8, "0%", 22, fill=MUTE, anchor="end")
    o += T(x0, 215, "Read depth, as a share of what two copies give", 26, fill=MUTE)
    bars = [(20.5, 100, "exons to the left", GREY), (21.83, 16, "MTAP", HI), (22.45, 22, "", GREY), (24.5, 22, "ordinary exons: 22%", GREY), (26.5, 22, "", GREY), (27.11, 15, "TEK", HI), (30.1, 99, "exons to the right", GREY)]
    for m, v, lab, c in bars:
        o += R(X(m) - 22, Y(v), 44, base - Y(v), c)
        if lab == "MTAP": o += T(X(m) - 30, Y(v) + 30, "MTAP 16%", 24, 600, anchor="end")
        elif lab: o += T(X(m), Y(v) - 14, lab + (f" {v}%" if c == HI else ""), 24, 600 if c == HI else 400, anchor="middle")
    if step >= 1:
        o += L(X(21.97), 290, X(21.97), base, "#a15c00", 4, "10 7") + T(X(21.97) + 16, 316, "CDKN2A sits here", 30, 700, fill="#a15c00")
        o += T(X(21.97) + 16, 352, "deleted genes on both sides", 26, fill=MUTE)
    return o

def s_offtarget(step):
    o = T(160, 230, "Most reads sit on the probes. A few land between them, by chance.", 32)
    o += L(160, 430, 1760, 430, "#8f96a0", 6)
    for x in (360, 900, 1440):
        o += R(x, 418, 200, 24, "#27408b") + T(x + 100, 480, "exon with probes", 22, fill=MUTE, anchor="middle")
        o += "".join(R(x - 20 + (i % 4) * 14, 400 - i * 11, 190, 7, GREY, 2) for i in range(11))
    rng = random.Random(2)
    for x in (230, 640, 720, 1180, 1290, 1650): o += R(x, 405, 70, 7, B, 2)
    o += T(960, 545, "Reads between probes are not fished out. Their number depends only on how much DNA is there.", 30, 600, anchor="middle")
    if step >= 1:
        vals = [("left flank", 4.12, GREY), ("right flank", 3.52, GREY), ("deleted segment", 0.88, HI), ("around CDKN2A", 1.03, "#a15c00")]
        o += T(160, 630, "Off-target reads per 1,000 letters (median of 25,000-letter bins)", 26, fill=MUTE)
        for i, (n, v, c) in enumerate(vals):
            y = 660 + i * 54
            o += T(470, y + 30, n, 28, 600 if i > 1 else 400, anchor="end") + R(490, y, v * 240, 38, c) + T(490 + v * 240 + 14, y + 30, f"{v:.2f}", 28, 700)
    return o

def s_matched(step):
    genes = [(g["gene"], float(g["share_empty"])) for g in og if g["share_empty"] != "NA" and int(g["subbins"]) >= 8]
    genes.sort(key=lambda t: t[1]); x0, x1 = 260, 1700; X = lambda v: x0 + v * (x1 - x0)
    o = T(160, 230, "The same count around each of the deep-sequenced genes on chromosome 9", 32)
    o += T(160, 275, "Share of 2,000-letter stretches near the gene with no off-target read at all", 26, fill=MUTE)
    o += L(x0, 600, x1, 600, MUTE, 2) + "".join(L(X(v), 600, X(v), 612) + T(X(v), 645, f"{int(v * 100)}%", 24, fill=MUTE, anchor="middle") for v in (0, .2, .4, .6, .8))
    rng = random.Random(1)
    for g, v in genes:
        hot = g in ("CDKN2A", "CDKN2B", "TEK")
        o += f'<circle cx="{X(v):.0f}" cy="{(540 if hot else 560 - rng.random() * 120):.0f}" r="{16 if hot else 12}" fill="{("#a15c00" if g != "TEK" else HI) if hot else GREY}" stroke="#fff" stroke-width="2"/>'
    for g, v in genes:
        if g == "CDKN2A": o += L(X(v), 520, X(v), 345, MUTE, 1.5) + T(X(v), 332, "CDKN2A 71%", 30, 700, anchor="middle")
        if g == "CDKN2B": o += L(X(v), 520, X(v) + 40, 410, MUTE, 1.5) + T(X(v) + 48, 400, "CDKN2B 73%", 30, 700)
        if g == "TEK": o += L(X(v), 520, X(v) - 50, 410, MUTE, 1.5) + T(X(v) - 58, 402, "TEK 64%, known to be deleted", 30, 700, anchor="end")
    o += T(X(0.25), 700, f"the other {len(genes) - 3} genes: 0 to 51%", 28, fill=MUTE, anchor="middle")
    o += T(160, 760, "MTAP does not come out low on this count: its introns hold read clusters at fixed spots,", 26, fill=MUTE)
    o += T(160, 796, "which look like extra probes that are not in the published target list.", 26, fill=MUTE)
    return o

def s_alleles(step):
    o = T(160, 230, "Which parental version do the 1,057 reads carry?", 32)
    o += R(160, 270, 565 * 1.4, 70, A) + R(160 + 565 * 1.4 + 4, 270, 492 * 1.4, 70, B) + T(180, 318, "565", 40, 700, fill="#fff") + T(160 + 565 * 1.4 + 24, 318, "492", 40, 700, fill="#fff")
    o += T(160, 390, "An even split. One tumour copy would give about 80 / 20, so that is ruled out. It leaves zero copies, or two.", 28)
    if step >= 1:
        o += T(160, 480, "For two copies, both parental chromosomes would have to keep CDKN2A while losing what lies either side of it:", 28, 600)
        x0, x1 = 420, 1700; X = lambda m: x0 + (m - 20.5) / 10 * (x1 - x0)
        for j, (c, nm) in enumerate(((A, "one parent's copy"), (B, "other parent's copy"))):
            y = 560 + j * 110
            o += T(x0 - 20, y + 24, nm, 24, fill=MUTE, anchor="end")
            segs = [(20.5, 21.0, True), (21.0, 21.38, j == 0), (21.38, 21.93, False), (21.93, 22.03, True), (22.03, 29.49, False), (29.49, 30.5, j == 0)]
            for a, b, keep in segs:
                o += R(X(a), y, X(b) - X(a), 30, c if keep else "#fff", 4, c if keep else LINE, 2, "" if keep else 'stroke-dasharray="6 5"')
        o += L(X(21.98), 530, X(21.98), 720, "#a15c00", 3, "8 6") + T(X(21.98) + 14, 548, "CDKN2A", 26, 700, fill="#a15c00")
        o += T(X(25.5), 760, "lost on both", 24, fill=MUTE, anchor="middle") + T(X(21.2), 760, "one lost", 24, fill=MUTE, anchor="middle") + T(X(30), 760, "one lost", 24, fill=MUTE, anchor="middle")
        o += T(160, 830, "Two separate deletions, each skipping the same tumour-suppressor gene. Possible, but it would be a strange accident.", 28)
    return o

def s_plausible(step):
    v = sorted(gw.values()); x0, x1 = 200, 1720; lx = lambda d: x0 + (math.log10(d) - 1.6) / (4 - 1.6) * (x1 - x0)
    o = T(160, 230, "Would CDKN2A have to be an implausibly well-captured gene? Depth of 680 deep-sequenced genes:", 30)
    o += L(x0, 640, x1, 640, MUTE, 2) + "".join(L(lx(d), 640, lx(d), 652) + T(lx(d), 685, f"{d:,}", 24, fill=MUTE, anchor="middle") for d in (50, 100, 200, 500, 1000, 2000, 5000, 10000))
    bins = {}
    for d in v: k = round((math.log10(d) - 1.6) / 0.04); bins[k] = bins.get(k, 0) + 1
    for k, n in bins.items(): o += R(x0 + k * 0.04 / 2.4 * (x1 - x0) - 9, 640 - n * 7, 18, n * 7, GREY)
    for g, dy in (("TP53", 0), ("BAP1", -44), ("NF2", -88)):
        o += L(lx(gw[g]), 640, lx(gw[g]), 380 + dy, MUTE, 1.5) + (T(lx(gw[g]) + 8, 395 + dy, f"{g} {gw[g]:,}", 24) if g == "BAP1" else T(lx(gw[g]) - 8, 375 + dy, f"{g} {gw[g]:,}", 24, anchor="end"))
    o += L(lx(gw["CDKN2A"]), 640, lx(gw["CDKN2A"]), 300, "#a15c00", 3) + T(lx(gw["CDKN2A"]) - 10, 300, f"CDKN2A as measured: {gw['CDKN2A']:,}", 26, 700, fill="#a15c00", anchor="end")
    if step >= 1:
        o += R(lx(3800), 700, lx(5700) - lx(3800), 30, "#a15c00") + T(lx(4600), 770, "CDKN2A if two copies were present: 3,800 to 5,700", 28, 700, fill="#a15c00", anchor="middle")
        o += T(lx(4600), 808, "the same range as TP53, NF2 and BAP1", 26, fill=MUTE, anchor="middle")
    return o

def s_rna(step):
    o = T(160, 230, "Is the gene being used? CDKN2A RNA on the same assay", 32)
    vals = [("pancreatic tumour, same assay", 387, GREY), ("rectal tumour, same assay", 168, GREY), ("this tumour", 22.6, "#a15c00")]
    for i, (n, v, c) in enumerate(vals):
        y = 290 + i * 80
        o += T(700, y + 40, n, 30, 700 if i == 2 else 400, anchor="end") + R(720, y, v * 2.2, 54, c) + T(720 + v * 2.2 + 16, y + 40, f"{v:g}", 32, 700)
    if step >= 1:
        o += R(160, 580, 1600, 200, "#fff", 12, LINE, 2) + T(210, 650, "p16, the protein CDKN2A makes:", 34) + T(760, 650, "absent on staining", 40, 700)
        o += T(210, 720, "MTAP protein, next door: absent on two reports", 30, fill=MUTE)
    return o

def s_summary(step):
    rows = [("Genes on both sides are at the deleted level", "MTAP 16%, ordinary exons 22%, TEK 15%"),
            ("Off-target reads around it are at the deleted level", "about 1.0 per 1,000 letters, against 4.1 on the flank"),
            ("The even split rules out one copy", "565 / 492; two copies would need a strange accident"),
            ("A two-copy depth near 5,000 is ordinary for this test", "TP53 3,316; BAP1 3,989"),
            ("RNA is low and the protein is absent", "22.6 against 387 and 168; p16 stain negative"),
            ("Caris's own caller reports zero copies", "one segment of 465 probes")]
    o = ""
    for i, (a, b) in enumerate(rows[: (len(rows) if step >= 0 else 0)]):
        y = 230 + i * 78
        o += f'<circle cx="190" cy="{y + 18}" r="16" fill="{HI}"/>' + T(190, y + 27, str(i + 1), 22, 700, fill="#fff", anchor="middle") + T(230, y + 28, a, 31, 600) + T(1140, y + 28, b, 25, fill=MUTE)
    if step >= 1:
        o += R(160, 715, 1600, 150, "#fff", 12, "#a15c00", 3) + T(200, 770, "Not yet explained", 30, 700, fill="#a15c00")
        o += T(200, 812, "The Brigham array writes one to two copies, and the Brigham gene panel reports no copy-number change.", 26)
        o += T(200, 848, "Caris's gene-level value for CDKN2A, or other tumours run on this test, would close the question.", 26)
    return o

BEATS = [
 (s_puzzle, 0, "The puzzle", "This video explains one puzzle in the tumour's DNA. At the gene CDKN2A, the sequencer found more than a thousand reads."),
 (s_puzzle, 1, "The puzzle", "Yet the copy-number call says the tumour has deleted this gene. How can a deleted gene have a thousand reads? To answer that, we need to look at how this kind of sequencing works."),
 (s_capture, 0, "How probe capture works", "The test starts with DNA from the piece of tissue, broken into short fragments. The tissue holds tumour cells and normal cells, so their DNA is mixed together."),
 (s_capture, 1, "How probe capture works", "Sequencing everything would be wasteful. So the test uses probes: short baits made to match the genes of interest. Fragments that match a probe stick to it. Everything else is washed away."),
 (s_capture, 2, "How probe capture works", "Here is the catch. A gene with more probes, or stickier probes, pulls out more fragments. The same amount of DNA can give four reads at one gene and twenty at another."),
 (s_equation, 0, "What a read count means", "So the number of reads at a gene is two things multiplied together. How many copies of that DNA are in the mixture, and how well the probes pull that gene."),
 (s_equation, 1, "What a read count means", "The first is what we want to know. The second differs from gene to gene, and for this test we do not know it. In this one sample, depth across similar genes runs from about seventy to six and a half thousand."),
 (s_ambiguity, 0, "Two ways to get a thousand reads", "That leaves two ways to get a thousand reads at CDKN2A. In the first, the tumour kept both copies, and the probes pull this gene about as well as an ordinary one."),
 (s_ambiguity, 1, "Two ways to get a thousand reads", "In the second, the tumour has no copy at all. Only the normal cells contribute, about a fifth to a third of the DNA, but the probes pull this gene several times better. The read count alone cannot tell these apart. So we look for evidence that does not depend on the probes."),
 (s_neighbours, 0, "Evidence 1: the neighbours", "First, the neighbourhood. Across eight million letters, ordinary exons carry about a fifth of the usual reads. MTAP and TEK, two deeply sequenced genes inside this stretch, read sixteen and fifteen percent of their kind."),
 (s_neighbours, 1, "Evidence 1: the neighbours", "CDKN2A sits inside this stretch, with deleted genes on both sides of it."),
 (s_offtarget, 0, "Evidence 2: reads the probes did not catch", "Second, a measurement the probes cannot distort. A small share of reads land between probes, by chance. Nothing fished them out, so their number depends only on how much DNA was there."),
 (s_offtarget, 1, "Evidence 2: reads the probes did not catch", "On the flanks there are about four such reads per thousand letters. In the deleted stretch, fewer than one. Around CDKN2A, about one: the deleted level. This rests on only thirty-six reads, so it is supporting evidence, not proof."),
 (s_matched, 0, "Evidence 2, checked gene by gene", "The same count around each of the deeply sequenced genes on chromosome nine. CDKN2A, its neighbour CDKN2B, and TEK, which we know is deleted, have the emptiest surroundings of all. One caution: MTAP does not come out low on this count, because of extra probe spots in its introns."),
 (s_alleles, 0, "Evidence 3: which parent the reads come from", "Third, the reads at CDKN2A split evenly between the two parental versions. If the tumour had kept exactly one copy, the split would be lopsided. So the tumour has either none, or two."),
 (s_alleles, 1, "Evidence 3: which parent the reads come from", "For two, both parental chromosomes would have to keep this one gene, while each lost the DNA on either side of it. Two separate deletions, both skipping the same tumour suppressor. Possible, but a strange accident."),
 (s_plausible, 0, "Evidence 4: is the required capture strength believable?", "Fourth, a sanity check. If only normal-cell DNA is left, CDKN2A must be a gene the probes pull very well. Is that believable? Here is the depth of all six hundred and eighty deeply sequenced genes."),
 (s_plausible, 1, "Evidence 4: is the required capture strength believable?", "With two copies present, CDKN2A would read between about four and six thousand. That is the same range as TP53, NF2 and BAP1, the core cancer genes this test is built around. So yes, it is believable. We have not seen the probe design itself."),
 (s_rna, 0, "Evidence 5: RNA and protein", "Fifth, is the gene being used? Its RNA is about twenty-three units in this tumour, against three hundred eighty-seven and one hundred sixty-eight in two other tumours run on the same test."),
 (s_rna, 1, "Evidence 5: RNA and protein", "And p16, the protein this gene makes, is absent when the tissue is stained."),
 (s_summary, 0, "Why we read CDKN2A as deleted", "Putting it together. Six lines of evidence point the same way, and none of them depends on the raw read count. The thousand reads are what strong probes recover from the normal cells alone."),
 (s_summary, 1, "Why we read CDKN2A as deleted", "One thing is not yet explained. The Brigham tests did not report this deletion clearly. The gene-level number from Caris, or other tumours run on the same test, would close the question. Our reading is that CDKN2A is deleted in the tumour, with good but not complete confidence."),
]
SAY = [(r"\bMTAP\b", "M-tap"), (r"\bTEK\b", "tek"), (r"\bp16\b", "P sixteen"),
       (r"\bTP53\b", "T P fifty-three"), (r"\bNF2\b", "N F two"), (r"\bBAP1\b", "bap one"), (r"\bCaris\b", "Carriss"), (r"\bDNA\b", "D N A")]
def spoken(t):
    for a, b in SAY: t = re.sub(a, b, t)
    return t

def frame(i, fn, step, title, text):
    lines = textwrap.wrap(text, 104)
    cap = "".join(T(90, 945 + k * 44 - (len(lines) - 3) * 10, l.replace("&", "&amp;"), 31, fill="#fff") for k, l in enumerate(lines))
    prog = "".join(R(90 + k * (1740 / len(BEATS)), 1062, 1740 / len(BEATS) - 4, 6, "#fff" if k <= i else "#4a515b") for k in range(len(BEATS)))
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">' + R(0, 0, W, H, "#fff")
           + T(90, 70, "CDKN2A IN THE TUMOUR DNA", 22, 600, MUTE) + T(1830, 70, f"{i + 1} / {len(BEATS)}", 22, fill=MUTE, anchor="end")
           + T(90, 140, title, 52, 700) + L(90, 168, 1830, 168, INK, 2) + fn(step) + R(0, 890, W, 190, INK) + cap + prog + "</svg>")
    (FR / f"{i:02d}.svg").write_text(svg)
    html = FR / f"{i:02d}.html"; html.write_text(f'<!DOCTYPE html><html><body style="margin:0;background:#fff">{svg}</body></html>')
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--hide-scrollbars", f"--window-size={W},{H}", f"--screenshot={FR / f'{i:02d}.png'}",
                    "file://" + str(html.resolve())], capture_output=True)
    html.unlink()

for i, b in enumerate(BEATS): frame(i, *b)
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent)); import narrate
(OUT / "script.md").write_text("# Why CDKN2A reads as deleted: narration script\n\n" + "\n\n".join(f"**{i + 1}. {b[2]}**\n\n{b[3]}" for i, b in enumerate(BEATS)) + "\n")
print(len(BEATS), "frames;", sum(len(b[3].split()) for b in BEATS), "words")
if "--frames-only" in sys.argv: sys.exit()
# One continuous audio track and one encode: joining separately encoded clips left gaps in the sound at each join.
import wave
AUD = OUT / "web" / "audio"; AUD.mkdir(parents=True, exist_ok=True)
full = wave.open(str(FR / "full.wav"), "wb"); durs = []
for i, b in enumerate(BEATS):
    wav = FR / f"{i:02d}.wav"
    narrate.synth(spoken(b[3]), wav)
    w = wave.open(str(wav)); par = w.getparams(); data = w.readframes(w.getnframes()); w.close()
    if i == 0: full.setparams(par)
    pad = b"\0" * (int(par.framerate * 0.7) * par.sampwidth * par.nchannels)
    full.writeframes(data + pad); durs.append((len(data) + len(pad)) / (par.framerate * par.sampwidth * par.nchannels))
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(wav), "-c:a", "libmp3lame", "-b:a", "96k", str(AUD / f"{i:02d}.mp3")], check=True)
    wav.unlink()
full.close()
lst = "".join(f"file '{i:02d}.png'\nduration {d:.3f}\n" for i, d in enumerate(durs)) + f"file '{len(durs) - 1:02d}.png'\n"
(FR / "list.txt").write_text(lst)
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", str(FR / "list.txt"), "-i", str(FR / "full.wav"),
                "-vf", f"fps=25,scale={W}:{H},format=yuv420p", "-c:v", "libx264", "-g", "50", "-c:a", "aac", "-b:a", "160k", "-ar", "44100", "-ac", "2",
                "-t", f"{sum(durs):.3f}", "-movflags", "+faststart", str(OUT / "cdkn2a_explained.mp4")], check=True)
(FR / "full.wav").unlink(); (FR / "list.txt").unlink()
# Browser version: one picture and one sound clip per step.
import shutil
(OUT / "web" / "frames").mkdir(exist_ok=True)
for i in range(len(BEATS)):
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(FR / f"{i:02d}.png"), "-vf", "scale=1600:-1", "-q:v", "3", str(OUT / "web" / "frames" / f"{i:02d}.jpg")], check=True)
page = pathlib.Path("analysis/cdkn2a_video_player.html").read_text().replace("/*N*/", str(len(BEATS))).replace("/*TITLES*/", json.dumps([b[2] for b in BEATS]))
(OUT / "web" / "index.html").write_text(page)
print("wrote", OUT / "cdkn2a_explained.mp4", "and", OUT / "web")
