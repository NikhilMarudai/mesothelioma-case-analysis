"""Narrated explainer: what the TEAD signature is, how it relates to the Hippo-YAP pathway, and why the score
can still be compared across sequencing methods. Same build as build_cdkn2a_video.py: one SVG frame and one
Piper narration clip per step, a browser player (web/) and a single-pass MP4.
Numbers: notes/drug-pathways-2026-12-28.md section 1, notes/capture-panel-bias-2026-12-28.md.
Run from the project root: python3 analysis/build_tead_video.py [--frames-only]"""
import json, re, subprocess, sys, pathlib, random, textwrap, wave
OUT = pathlib.Path("results/drug-pathways/tead-video"); FR = OUT / "frames"; FR.mkdir(parents=True, exist_ok=True)
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
PIPER = pathlib.Path("references/voices/en_GB-alan-medium.onnx")
W, H = 1920, 1080
INK, MUTE, LINE = "#1b1f24", "#5b6470", "#c8cdd4"
UP, DOWN, GREY, WARN = "#e07b2e", "#2a6fbd", "#aab1bb", "#a15c00"
F = 'font-family="Helvetica Neue,Helvetica,Arial,sans-serif"'
def T(x, y, s, size=30, w=400, fill=INK, anchor="start"):
    return f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{w}" fill="{fill}" text-anchor="{anchor}" {F}>{s}</text>'
def R(x, y, w, h, fill, rx=0, stroke="none", sw=1, extra=""):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>'
def L(x1, y1, x2, y2, stroke=MUTE, sw=2, dash=""):
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}" stroke-width="{sw}" {"stroke-dasharray=" + chr(34) + dash + chr(34) if dash else ""}/>'
def arrow(x1, x2, y, c=MUTE):
    return L(x1, y, x2 - 14, y, c, 4) + f'<path d="M{x2},{y} l-18,-11 v22 z" fill="{c}"/>'
def box(x, y, w, h, title, sub, fill="#fff", stroke=INK, tf=INK, dash=False):
    return (R(x, y, w, h, fill, 14, stroke, 3, 'stroke-dasharray="10 7"' if dash else "") + T(x + w / 2, y + h / 2 - 4, title, 32, 700, tf, "middle")
            + T(x + w / 2, y + h / 2 + 34, sub, 23, fill=tf if fill != "#fff" else MUTE, anchor="middle"))

def s_path(step):
    off = step >= 1; y = 400
    o = T(160, 240, "The Hippo pathway is a brake on growth" if not off else "With LATS1 lost, the brake is weakened", 36, 700)
    o += box(160, y, 300, 150, "NF2, cell contact", "upstream signals") + arrow(470, 540, y + 75)
    o += (box(550, y, 300, 150, "LATS1 / LATS2", "tag YAP and TAZ", INK, INK, "#fff") if not off else box(550, y, 300, 150, "LATS1 lost", "LATS2: one copy left", "#fff", WARN, WARN, True))
    o += arrow(860, 930, y + 75, MUTE if not off else LINE)
    o += box(940, y, 300, 150, "YAP / TAZ", "tagged: kept out" if not off else "untagged: enters nucleus", "#fff" if not off else UP, INK if not off else UP, INK if not off else "#fff")
    o += arrow(1250, 1320, y + 75, LINE if not off else UP)
    o += box(1330, y, 200, 150, "TEAD", "idle" if not off else "bound by YAP", "#fff" if not off else UP, INK if not off else UP, INK if not off else "#fff")
    o += arrow(1540, 1610, y + 75, LINE if not off else UP)
    o += box(1620, y, 180, 150, "genes", "quiet" if not off else "switched on", "#fff" if not off else UP, LINE if not off else UP, MUTE if not off else "#fff")
    o += T(160, 680, "Hippo ON  =  YAP held back  =  TEAD genes quiet" if not off else "Hippo DOWN  =  YAP free  =  TEAD genes up", 34, 600, INK if not off else WARN)
    if off: o += T(160, 740, "So a LATS1 loss does not raise the Hippo pathway. It lowers the brake, which raises YAP and TEAD activity.", 28, fill=MUTE)
    return o

def chips(x, y, names, c, n_more):
    o = ""
    for i, g in enumerate(names): o += R(x + (i % 2) * 250, y + (i // 2) * 64, 230, 48, c, 24) + T(x + (i % 2) * 250 + 115, y + (i // 2) * 64 + 33, g, 26, 600, "#fff", "middle")
    return o + T(x, y + 64 * ((len(names) + 1) // 2) + 30, n_more, 24, fill=MUTE)
def s_sig(step):
    o = T(160, 240, "We cannot see YAP's location in RNA data. We can see the genes TEAD controls.", 32)
    o += R(160, 290, 760, 360, "#fff", 12, LINE, 2) + T(200, 345, "249 genes that rise when YAP/TEAD is active", 28, 700)
    o += chips(200, 375, ["ANKRD1", "CCN1 (CYR61)", "CCN2 (CTGF)", "AMOTL2"], UP, "and 245 more")
    o += R(1000, 290, 760, 360, "#fff", 12, LINE, 2) + T(1040, 345, "233 genes that fall when YAP/TEAD is active", 28, 700)
    o += chips(1040, 375, ["CLDN4", "S100A14", "RBM47", "KLK11"], DOWN, "and 229 more")
    if step >= 1:
        o += T(960, 730, "TEAD signature score  =  how high the risers rank  −  how high the fallers rank", 36, 700, anchor="middle")
        o += T(960, 785, "ranked within this one tumour, across all its genes. The list comes from a published study (Calvet 2022).", 26, fill=MUTE, anchor="middle")
        o += T(960, 840, "It is a readout of the pathway's output, not a measurement of the pathway itself.", 28, 600, WARN, "middle")
    return o

def s_layers(step):
    rows = [("1", "About 720 cancer genes are sequenced far deeper", "inflated about six-fold", "Removed from the comparison"),
            ("2", "Those genes take 38% of all the signal", "every other gene's share is squeezed down", "Scores use ranks, which a uniform squeeze does not change"),
            ("3", "Every gene has its own probe efficiency", "each is over- or under-counted by an unknown amount", "Cannot be removed. Handled by filtering, averaging and testing")]
    o = T(160, 240, "Three kinds of distortion in the Caris RNA data", 36, 700)
    for i, (n, a, b, c) in enumerate(rows[: 2 if step == 0 else 3]):
        y = 290 + i * 185; hot = i == 2
        o += R(160, y, 1600, 160, "#fff", 12, WARN if hot else LINE, 4 if hot else 2)
        o += f'<circle cx="230" cy="{y + 80}" r="34" fill="{WARN if hot else INK}"/>' + T(230, y + 94, n, 38, 700, "#fff", "middle")
        o += T(300, y + 62, a, 32, 700) + T(300, y + 108, b, 26, fill=MUTE) + T(1740, y + 62, "What we did", 22, fill=MUTE, anchor="end") + T(1740, y + 108, c, 25, 600, WARN if hot else INK, "end")
    return o

def s_avg(step):
    rng = random.Random(7)
    o = T(160, 240, "Why an average over 482 genes is steadier than any one gene", 36, 700)
    o += R(160, 290, 520, 480, "#fff", 12, LINE, 2) + T(200, 345, "One gene", 30, 700) + L(420, 400, 420, 700, GREY, 16) + L(360, 550, 480, 550, INK, 3)
    o += f'<circle cx="420" cy="455" r="16" fill="{WARN}"/>' + T(200, 740, "could be off by a lot, either way", 25, fill=MUTE) + T(500, 558, "true level", 22, fill=MUTE)
    o += R(760, 290, 1000, 480, "#fff", 12, LINE, 2) + T(800, 345, "482 genes", 30, 700) + L(800, 550, 1720, 550, INK, 3)
    for i in range(240): o += f'<circle cx="{810 + i * 3.8:.0f}" cy="{550 + rng.gauss(0, 55):.0f}" r="5" fill="{GREY}"/>'
    o += L(800, 546, 1720, 546, WARN, 5, "14 8") + T(800, 740, "errors up and errors down cancel; the average lands close to the truth", 25, fill=MUTE)
    if step >= 1: o += T(960, 835, "This fails only if the errors line up with the gene list. So we tested whether they do.", 30, 600, WARN, "middle")
    return o

def s_tests(step):
    o = T(160, 240, "Test 1: the same tumours sequenced both ways", 36, 700)
    o += T(160, 290, "372 tumours from a public study, each sequenced by probe capture and by the standard method", 27, fill=MUTE)
    x0, sc = 700, 9000; X = lambda v: x0 + v * sc
    o += L(X(0), 320, X(0), 520, MUTE, 2) + T(X(0), 550, "0", 22, fill=MUTE, anchor="middle")
    o += T(x0 - 180, 388, "Change in the TEAD score", 26, anchor="end") + T(x0 - 180, 420, "caused by capture", 26, anchor="end") + R(X(-0.01), 365, 0.02 * sc, 50, GREY) + T(X(0.01) + 16, 400, "−0.01 to +0.01, centred on zero", 26, 600)
    o += T(x0 - 180, 478, "This tumour, above a typical", 26, anchor="end") + T(x0 - 180, 510, "mesothelioma", 26, anchor="end") + R(X(0), 455, 0.065 * sc, 50, UP) + T(X(0.065) + 16, 490, "+0.06 to +0.07", 26, 700)
    if step >= 1:
        o += T(160, 640, "Test 2: another patient on the same Caris test", 36, 700)
        a, b = 500, 1700; P = lambda p: a + p / 100 * (b - a)
        o += L(a, 760, b, 760, MUTE, 3) + "".join(L(P(p), 750, P(p), 770) + T(P(p), 805, f"{p}", 22, fill=MUTE, anchor="middle") for p in (0, 25, 50, 75, 100)) + T(a - 20, 768, "percentile among its own cancer type", 24, fill=MUTE, anchor="end")
        o += f'<circle cx="{P(12)}" cy="760" r="18" fill="{INK}"/>' + T(P(12), 722, "pancreatic control: 12th", 26, 700, anchor="middle")
        o += R(P(93), 742, P(99) - P(93), 36, UP, 8) + T(P(96), 722, "this tumour: 93rd to 99th", 26, 700, anchor="middle")
        o += T(960, 855, "If the Caris method pushed this score up, the control would be high too. It is low.", 28, fill=MUTE, anchor="middle")
    return o

def s_result(step):
    o = T(160, 240, "The result: where this tumour's TEAD score sits among mesotheliomas", 36, 700)
    for i, (n, p) in enumerate((("TCGA mesotheliomas", 93), ("MESOMICS mesotheliomas", 95), ("A third cohort (GSE327166)", 99))):
        y = 310 + i * 110
        o += T(640, y + 44, n, 28, anchor="end") + R(660, y, 1000, 64, "#fff", 0, LINE) + R(660, y, p * 10, 64, UP) + T(660 + p * 10 - 16, y + 44, f"{p}th percentile", 28, 700, "#fff", "end")
    o += T(160, 690, "Affected genes removed, ranks within the tumour. Removing the panel genes moved it from 94 to 93.", 27, fill=MUTE)
    if step >= 1: o += T(160, 760, "So the bias is not what makes the score high. The remaining question is how much a high score proves.", 30, 600, WARN)
    return o

def s_weak(step):
    o = T(160, 240, "Why it is still not strong evidence", 36, 700)
    cards = [("Random gene lists often look extreme here", "Lists of 482 random genes beat the real one 8 to 14 times in 100.", "The usual bar is fewer than 5 in 100."),
             ("Part of the score is a different signal", "25 to 44% comes from epithelial genes being low,", "the same thing that makes the tumour look sarcomatoid-leaning."),
             ("The classic YAP targets are not all raised", "ANKRD1 is high in all three cohorts; AMOTL2 and CTGF are middling; CYR61 is low.", "Mesotheliomas already run high on this pathway, and single genes are the least reliable readings here.")]
    for i, (a, b, c) in enumerate(cards[: step + 1]):
        y = 290 + i * 190
        o += R(160, y, 1600, 165, "#fff", 12, LINE, 2) + T(200, y + 58, a, 32, 700) + T(200, y + 102, b, 26) + T(200, y + 138, c, 26, fill=MUTE)
    return o

def s_sum(step):
    o = T(160, 240, "Where that leaves the Hippo-YAP question", 36, 700)
    o += R(260, 330, 1400, 26, "#e4e7eb", 13) + R(260, 330, 930, 26, UP, 13) + f'<circle cx="1190" cy="343" r="30" fill="{INK}"/>'
    o += T(260, 410, "YAP/TEAD not raised", 24, fill=MUTE) + T(1660, 410, "YAP/TEAD clearly raised", 24, fill=MUTE, anchor="end") + T(1190, 300, "leans this way, not confirmed", 28, 700, anchor="middle")
    o += T(160, 500, "Pointing towards raised", 28, 700, UP) + T(160, 545, "LATS1 frameshift with no intact copy apparent (DNA, unaffected by the RNA bias)", 26)
    o += T(160, 585, "TEAD score at the 93rd to 99th percentile; capture does not shift it; same-assay control is low", 26)
    if step >= 1:
        o += T(160, 665, "Holding it back", 28, 700, MUTE) + T(160, 710, "Does not clearly beat random gene lists; classic targets not all raised; LATS2 may still work; NF2 is intact", 26)
        o += T(160, 800, "A direct measurement would settle it: a YAP protein stain on the tissue shows whether YAP sits in the nucleus.", 28, 600, WARN)
    return o

HEAD, TITLE = "THE TEAD SIGNATURE AND THE HIPPO-YAP PATHWAY", "The TEAD signature and the Hippo-YAP pathway: narrated explanation"
BEATS = [
 (s_path, 0, "The pathway", "Start with the pathway itself. The Hippo pathway is a brake on growth. Two enzymes called LATS1 and LATS2 put a chemical tag on the proteins YAP and TAZ. Tagged, they are kept out of the nucleus and broken down, so the growth genes stay quiet."),
 (s_path, 1, "The pathway", "This tumour has lost LATS1. With less tagging, YAP gets into the nucleus, binds a protein called TEAD, and together they switch growth genes on. So losing LATS1 does not raise the Hippo pathway. It weakens the brake, which raises YAP and TEAD activity."),
 (s_sig, 0, "What the TEAD signature is", "We cannot see where YAP sits from RNA data. What we can see is the set of genes that TEAD controls. A published study lists 249 genes that rise when YAP and TEAD are active, and 233 that fall."),
 (s_sig, 1, "What the TEAD signature is", "The TEAD signature score asks: within this one tumour, do the risers rank high and the fallers rank low? It is a readout of the pathway's output. It is not a direct measurement of the pathway."),
 (s_layers, 0, "The problem: three kinds of distortion", "Now the problem. The Caris RNA data is distorted in three ways. First, about 720 cancer genes are inflated about six-fold. We removed them. Second, those genes take so much of the signal that everything else is squeezed down. Our scores use ranks, and a uniform squeeze does not change ranks."),
 (s_layers, 1, "The problem: three kinds of distortion", "The third is the hard one. Every gene is fished out by its own probes, so every gene is over-counted or under-counted by some unknown amount. This cannot be removed. We handle it by filtering, by averaging, and by testing."),
 (s_avg, 0, "Layer three: why averaging helps", "Here is why averaging helps. Any single gene could be off by a lot, in either direction. But across 482 genes, the errors up and the errors down largely cancel, and the average lands close to the truth."),
 (s_avg, 1, "Layer three: why averaging helps", "That only fails if the errors happen to line up with the gene list. So we tested whether they do."),
 (s_tests, 0, "Layer three: two tests", "Test one. A public study sequenced 372 tumours both ways: by probe capture, and by the standard method. Capture changed the TEAD score by about one hundredth in either direction, centred on zero. This tumour sits six to seven hundredths above a typical mesothelioma."),
 (s_tests, 1, "Layer three: two tests", "Test two. A pancreatic tumour run on the same Caris test scores at the twelfth percentile of pancreatic tumours. If the Caris method pushed this score up, that control would be high too. It is low."),
 (s_result, 0, "The result", "With that in place, the result. Among mesotheliomas in three separate cohorts, this tumour's TEAD score is at the 93rd, 95th and 99th percentile."),
 (s_result, 1, "The result", "Removing the inflated genes barely moved it. So the bias is not what makes the score high. The remaining question is how much a high score proves."),
 (s_weak, 0, "Why it is still not strong evidence", "And here it is weaker. In this tumour, random gene lists often look extreme too. A random list beats the real one eight to fourteen times in a hundred, and the usual bar is fewer than five."),
 (s_weak, 1, "Why it is still not strong evidence", "Second, a quarter to nearly half of the score comes from epithelial genes being low. That is the same signal that makes the tumour look sarcomatoid-leaning, not separate evidence of YAP activity."),
 (s_weak, 2, "Why it is still not strong evidence", "Third, the four classic YAP target genes are not all raised. One is clearly high, two are middling, and one is low. That does not contradict the signature. It just does not add to it."),
 (s_sum, 0, "Where that leaves it", "So, does it lean towards the Hippo-YAP pathway being switched on? Yes, it leans that way. The LATS1 mutation is in the DNA and is unaffected by the RNA bias, and the TEAD score is high in a way the sequencing method does not explain."),
 (s_sum, 1, "Where that leaves it", "But it is not confirmed. The score does not clearly beat chance, the classic targets are not all raised, the backup enzyme LATS2 may still work, and NF2 is intact. A YAP protein stain on the tissue would measure it directly."),
]
SAY = [(r"\bLATS1\b", "lats one"), (r"\bLATS2\b", "lats two"), (r"\bYAP\b", "yap"), (r"\bTAZ\b", "taz"), (r"\bTEAD\b", "teed"), (r"\bNF2\b", "N F two"),
       (r"\bCaris\b", "Carriss"), (r"\bDNA\b", "D N A")]
def spoken(t):
    for a, b in SAY: t = re.sub(a, b, t)
    return t
def frame(i, fn, step, title, text):
    lines = textwrap.wrap(text, 104)
    cap = "".join(T(90, 945 + k * 44 - (len(lines) - 3) * 10, l.replace("&", "&amp;"), 31, fill="#fff") for k, l in enumerate(lines))
    prog = "".join(R(90 + k * (1740 / len(BEATS)), 1062, 1740 / len(BEATS) - 4, 6, "#fff" if k <= i else "#4a515b") for k in range(len(BEATS)))
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">' + R(0, 0, W, H, "#fff") + T(90, 70, HEAD, 22, 600, MUTE)
           + T(1830, 70, f"{i + 1} / {len(BEATS)}", 22, fill=MUTE, anchor="end") + T(90, 140, title, 52, 700) + L(90, 168, 1830, 168, INK, 2) + fn(step) + R(0, 890, W, 190, INK) + cap + prog + "</svg>")
    html = FR / f"{i:02d}.html"; html.write_text(f'<!DOCTYPE html><html><body style="margin:0;background:#fff">{svg}</body></html>')
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--hide-scrollbars", f"--window-size={W},{H}", f"--screenshot={FR / f'{i:02d}.png'}", "file://" + str(html.resolve())], capture_output=True)
    html.unlink()
for i, b in enumerate(BEATS): frame(i, *b)
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent)); import narrate
(OUT / "script.md").write_text(f"# {TITLE}: script\n\n" + "\n\n".join(f"**{i + 1}. {b[2]}**\n\n{b[3]}" for i, b in enumerate(BEATS)) + "\n")
print(len(BEATS), "frames;", sum(len(b[3].split()) for b in BEATS), "words")
if "--frames-only" in sys.argv: sys.exit()
AUD = OUT / "web" / "audio"; AUD.mkdir(parents=True, exist_ok=True); (OUT / "web" / "frames").mkdir(exist_ok=True)
full = wave.open(str(FR / "full.wav"), "wb"); durs = []
for i, b in enumerate(BEATS):
    wav = FR / f"{i:02d}.wav"
    narrate.synth(spoken(b[3]), wav)
    w = wave.open(str(wav)); par = w.getparams(); data = w.readframes(w.getnframes()); w.close()
    if i == 0: full.setparams(par)
    pad = b"\0" * (int(par.framerate * 0.7) * par.sampwidth * par.nchannels)
    full.writeframes(data + pad); durs.append((len(data) + len(pad)) / (par.framerate * par.sampwidth * par.nchannels))
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(wav), "-c:a", "libmp3lame", "-b:a", "96k", str(AUD / f"{i:02d}.mp3")], check=True)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(FR / f"{i:02d}.png"), "-vf", "scale=1600:-1", "-q:v", "3", str(OUT / "web" / "frames" / f"{i:02d}.jpg")], check=True)
    wav.unlink()
full.close()
(FR / "list.txt").write_text("".join(f"file '{i:02d}.png'\nduration {d:.3f}\n" for i, d in enumerate(durs)) + f"file '{len(durs) - 1:02d}.png'\n")
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", str(FR / "list.txt"), "-i", str(FR / "full.wav"), "-vf", f"fps=25,scale={W}:{H},format=yuv420p",
                "-c:v", "libx264", "-g", "50", "-c:a", "aac", "-b:a", "160k", "-ar", "44100", "-ac", "2", "-t", f"{sum(durs):.3f}", "-movflags", "+faststart", str(OUT / "tead_explained.mp4")], check=True)
(FR / "full.wav").unlink(); (FR / "list.txt").unlink()
page = pathlib.Path("analysis/cdkn2a_video_player.html").read_text().replace("/*N*/", str(len(BEATS))).replace("/*TITLES*/", json.dumps([b[2] for b in BEATS])).replace("Why CDKN2A reads as deleted: narrated explanation", TITLE)
(OUT / "web" / "index.html").write_text(page)
print("wrote", OUT, f"{sum(durs):.0f}s")
