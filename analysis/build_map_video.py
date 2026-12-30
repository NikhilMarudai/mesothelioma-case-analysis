"""Narrated explainer: how the tumour's RNA was compared with public tumours, the normalisation used, and why
the result is believed. Same build as build_tead_video.py. Map panels are cropped from results/report-figures/fig_map_pancancer.png.
Numbers: notes/evidence-report-2026-12-29.md section 1.2 and results/report-figures/captions.md.
Run from the project root: python3 analysis/build_map_video.py [--frames-only]"""
import json, re, subprocess, sys, pathlib, random, textwrap, wave
OUT = pathlib.Path("results/report-figures/video-map"); FR = OUT / "frames"; FR.mkdir(parents=True, exist_ok=True)
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
PIPER = pathlib.Path("references/voices/en_GB-alan-medium.onnx")
W, H = 1920, 1080
INK, MUTE, LINE = "#1b1f24", "#5b6470", "#c8cdd4"
RED, GOLD, PALE, GREY, DGREY, BLUE, WARN = "#d0342c", "#e0a100", "#efd07e", "#c9cdd3", "#8d949c", "#2a6fbd", "#a15c00"
F = 'font-family="Helvetica Neue,Helvetica,Arial,sans-serif"'
def T(x, y, s, size=30, w=400, fill=INK, anchor="start"):
    return f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{w}" fill="{fill}" text-anchor="{anchor}" {F}>{s}</text>'
def R(x, y, w, h, fill, rx=0, stroke="none", sw=1):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
def L(x1, y1, x2, y2, stroke=MUTE, sw=2, dash=""):
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}" stroke-width="{sw}" {"stroke-dasharray=" + chr(34) + dash + chr(34) if dash else ""}/>'
def IMG(name, x, y, w, h):
    return f'<image href="file://{(OUT / name).resolve()}" x="{x}" y="{y}" width="{w}" height="{h}" preserveAspectRatio="xMidYMid meet"/>'
def squares(x, y, groups, label, size=58):
    o = T(x - 20, y + size * 0.68, label, 26, 600, anchor="end"); k = 0
    for n, c, name in groups:
        o += T(x + k * (size + 6) + n * (size + 6) / 2, y - 12, f"{n} {name}", 22, fill=MUTE, anchor="middle")
        for _ in range(n): o += R(x + k * (size + 6), y, size, size, c, 4); k += 1
    return o

def s_idea(step):
    rng = random.Random(3); o = T(160, 240, "Each cancer type uses its own set of genes. RNA shows which genes are in use.", 32)
    pats = {"Lung cancer": [rng.random() for _ in range(40)], "Mesothelioma": [rng.random() for _ in range(40)], "Bladder cancer": [rng.random() for _ in range(40)]}
    for i, (n, p) in enumerate(pats.items()):
        y = 300 + i * 120; o += T(430, y + 60, n, 28, anchor="end")
        for j, v in enumerate(p): o += R(460 + j * 30, y + 80 - v * 70, 22, v * 70, GREY if n != "Mesothelioma" else RED)
    if step >= 1:
        y = 700; o += T(430, y + 60, "This tumour", 28, 700, anchor="end")
        for j, v in enumerate(pats["Mesothelioma"]):
            v = max(0.03, min(1, v + rng.uniform(-0.12, 0.12))); o += R(460 + j * 30, y + 80 - v * 70, 22, v * 70, INK)
        o += T(460, y + 130, "Which known cancer does it resemble?", 28, fill=WARN, w=600)
    return o
def s_map(step):
    o = IMG("panelA.png", 130, 190, 900, 690)
    o += T(1090, 260, "3,041 tumours of known type", 34, 700) + T(1090, 310, "from the public TCGA collection, 33 cancer types", 26, fill=MUTE)
    o += T(1090, 400, "Each dot is one tumour.", 28) + T(1090, 445, "Tumours with similar RNA are", 28) + T(1090, 485, "drawn close together.", 28)
    o += T(1090, 560, "Cancer types form their own islands.", 28, 600)
    if step >= 1: o += IMG("panelB.png", 1090, 600, 380, 270) + T(1490, 700, "This tumour (star) lands", 26, 700) + T(1490, 738, "in the mesothelioma", 26, 700) + T(1490, 776, "island (red).", 26, 700)
    return o
def s_nn(step):
    o = T(160, 240, "The map is a flat picture of about 10,000 measurements. The real test uses all of them.", 32)
    o += T(160, 320, "Which 15 reference tumours are most similar to this one, across 10,749 genes?", 30, 600)
    o += squares(520, 420, [(15, RED, "mesothelioma")], "This tumour", 66)
    if step >= 1:
        o += T(160, 620, "The same method, checked on tumours whose type is known:", 28, fill=MUTE)
        o += T(160, 690, "91% of TCGA tumours get their own type as the commonest match (98% of mesotheliomas).", 28)
        o += T(160, 740, "Of 2,954 tumours of other types, 2 get mostly mesothelioma matches.", 28)
        o += T(160, 790, "Brain metastases of known origin: 108 of 121 labelled correctly.", 28)
    return o
def s_norm(step):
    o = T(160, 240, "The catch: Caris and the public data were sequenced differently", 34, 700)
    o += R(160, 290, 760, 250, "#fff", 12, LINE, 2) + T(200, 345, "Public tumours (TCGA)", 28, 700) + T(200, 390, "fresh-frozen tissue", 26) + T(200, 430, "every gene read in proportion", 26)
    o += R(1000, 290, 760, 250, "#fff", 12, WARN, 3) + T(1040, 345, "This tumour (Caris)", 28, 700) + T(1040, 390, "preserved in formalin", 26) + T(1040, 430, "genes fished out with probes;", 26) + T(1040, 470, "about 720 cancer genes inflated about six-fold", 26)
    if step >= 1:
        o += T(160, 620, "What we did before comparing", 30, 700)
        o += f'<circle cx="190" cy="680" r="22" fill="{INK}"/>' + T(190, 690, "1", 26, 700, "#fff", "middle") + T(230, 690, "Removed the genes most affected by the method: 17,710 genes down to 10,749.", 28)
        o += f'<circle cx="190" cy="745" r="22" fill="{INK}"/>' + T(190, 755, "2", 26, 700, "#fff", "middle") + T(230, 755, "Used each gene's rank within its own tumour, not its raw level.", 28)
        o += T(230, 815, "The list of genes to remove came from other studies, not from this tumour.", 26, fill=MUTE)
    return o
def s_ctrl(step):
    o = T(160, 240, "Does the Caris method itself push tumours onto mesothelioma?", 34, 700)
    o += T(160, 290, "Two other patients' tumours of known type, run on the same Caris test:", 28, fill=MUTE)
    o += squares(520, 380, [(15, RED, "mesothelioma")], "This tumour")
    o += squares(520, 510, [(6, GOLD, "pancreas"), (5, PALE, "bile duct"), (3, DGREY, "stomach"), (1, GREY, "colon")], "Pancreatic control")
    o += squares(520, 640, [(8, GREY, "rectum"), (7, DGREY, "colon")], "Rectal control")
    o += T(160, 770, "Both controls land with their own kind. Neither has a single mesothelioma match.", 30, 600)
    if step >= 1: o += T(160, 830, "And with no gene filter at all, this tumour still has 11 mesothelioma matches of 15.", 28, fill=WARN, w=600)
    return o
def s_alts(step):
    o = T(160, 240, "Tested against the specific concerns", 34, 700)
    cards = [("Meningioma", "a tumour of the brain's lining; the sample is from the brain", "493 meningiomas added as possible answers: still 15 of 15 mesothelioma. Nearest meningioma ranks 423rd."),
             ("Lung cancer, including adenocarcinoma", "the thoracic lymph nodes are involved", "On a mesothelioma-versus-lung score, 0 of 774 lung tumours look as mesothelioma-like as this one."),
             ("Brain tissue mixed into the sample", "the surgery was in the cerebellum", "Other tumours mixed with cerebellum by computer: 1 of 435 picks up mesothelioma matches.")]
    for i, (a, b, c) in enumerate(cards[: step + 1]):
        y = 290 + i * 190; o += R(160, y, 1600, 165, "#fff", 12, LINE, 2) + T(200, y + 58, a, 32, 700) + T(1720, y + 58, b, 24, fill=MUTE, anchor="end") + T(200, y + 118, c, 27)
    return o
def s_limits(step):
    o = T(160, 240, "What keeps this from being proof", 34, 700)
    rows = ["The tumour sits farther from its matches than nearly every reference tumour.",
            "Corrections for the Caris method: the mesothelioma majority held (10 to 15 of 15) under every well-behaved one.",
            "Only two control tumours exist on the same Caris test, both from the digestive tract.",
            "Two of three pathology laboratories read the tissue as carcinoma; WT1 and D2-40 stains are negative.",
            "Similarity is resemblance. It is not a probability of diagnosis."]
    for i, r in enumerate(rows[: 3 if step == 0 else 5]): o += f'<circle cx="185" cy="{322 + i * 82}" r="9" fill="{WARN}"/>' + T(215, 332 + i * 82, r, 29)
    return o
def s_sum(step):
    o = T(160, 240, "Three lines of evidence, pointing the same way", 34, 700)
    cards = [("DNA", "BAP1 lost and 9p21 deleted together:", "about 60 times more frequent", "in mesothelioma"), ("RNA", "15 of 15 closest matches", "are mesotheliomas; controls", "and alternatives tested"), ("Caris classifier", "mesothelial origin, 99%,", "within Caris's own database", "")]
    for i, (a, b, c, d) in enumerate(cards):
        x = 160 + i * 545; o += R(x, 300, 510, 250, "#fff", 12, INK if i == 1 else LINE, 4 if i == 1 else 2) + T(x + 30, 365, a, 34, 700) + T(x + 30, 425, b, 25) + T(x + 30, 465, c, 25) + T(x + 30, 505, d, 25)
    if step >= 1:
        o += T(960, 660, "The molecular evidence leans towards mesothelioma.", 40, 700, anchor="middle")
    return o

HEAD, TITLE = "WHERE THIS TUMOUR SITS AMONG KNOWN CANCERS", "Where this tumour sits among known cancers: narrated explanation"
BEATS = [
 (s_idea, 0, "The idea", "The question is what type of tumour this is. One way to ask it uses RNA. Every cancer type uses its own characteristic set of genes, and RNA shows which genes a tumour is using."),
 (s_idea, 1, "The idea", "So we can take this tumour's RNA pattern and ask which known cancers it most resembles."),
 (s_map, 0, "The reference map", "For reference we used 3,041 tumours of known type from the public TCGA collection, covering 33 cancer types. On this map each dot is one tumour, and tumours with similar RNA are drawn close together. Each cancer type forms its own island."),
 (s_map, 1, "The reference map", "The map was built without this tumour, and then the tumour was placed on it. It lands in the mesothelioma island."),
 (s_nn, 0, "The real test: closest matches", "A flat map squeezes ten thousand measurements into two, so it is only a picture. The real test uses all the genes. Of the fifteen reference tumours most similar to this one, all fifteen are mesotheliomas."),
 (s_nn, 1, "The real test: closest matches", "We checked the method on tumours whose type is known. It gets ninety-one percent of them right, and ninety-eight percent of mesotheliomas. Only two of nearly three thousand other tumours get mostly mesothelioma matches. And for brain metastases of known origin, it labels 108 of 121 correctly."),
 (s_norm, 0, "Making the comparison fair", "There is a catch. The public tumours were fresh-frozen and every gene was read in proportion. This tumour was preserved in formalin, and Caris fishes genes out with probes, which inflates about 720 cancer genes roughly six-fold."),
 (s_norm, 1, "Making the comparison fair", "So before comparing, we did two things. We removed the genes most affected by the method, leaving 10,749. And we used each gene's rank within its own tumour, not its raw level. The list of genes to remove came from other studies, not from this tumour."),
 (s_ctrl, 0, "Is it the Caris method?", "Could the Caris method itself push tumours onto mesothelioma? Two other patients' tumours, one pancreatic and one rectal, were run on the same Caris test. Put through the same steps, both land with their own kind. Neither has a single mesothelioma match."),
 (s_ctrl, 1, "Is it the Caris method?", "And if we skip the gene filter altogether, this tumour still has eleven mesothelioma matches out of fifteen."),
 (s_alts, 0, "Testing the alternatives", "Next, the specific concerns. Meningioma is a tumour of the brain's lining, and this sample came from the brain. With 493 meningiomas added as possible answers, the closest fifteen are still all mesotheliomas."),
 (s_alts, 1, "Testing the alternatives", "Lung cancer. On a score built to separate mesothelioma from lung cancer, none of 774 lung tumours looks as mesothelioma-like as this one."),
 (s_alts, 2, "Testing the alternatives", "And brain tissue in the sample. When other tumours are mixed with cerebellum by computer, only one of 435 picks up mesothelioma matches."),
 (s_limits, 0, "What keeps this from being proof", "Now the limits. The tumour sits farther from its matches than nearly every reference tumour. We also tried several corrections for the Caris method, and the mesothelioma majority held under every one that behaves properly on known tumours. And there are only two same-test controls."),
 (s_limits, 1, "What keeps this from being proof", "Two of three pathology laboratories read the tissue as carcinoma. And similarity is resemblance. It is not a probability of diagnosis."),
 (s_sum, 0, "Putting it together", "The RNA is one of three lines of evidence. The DNA carries a combination of changes about sixty times more frequent in mesothelioma. And Caris's own classifier, working inside its own database, calls it mesothelial at ninety-nine percent."),
 (s_sum, 1, "Putting it together", "Together, the molecular evidence leans towards mesothelioma."),
]
SAY = [(r"\bCaris\b", "Carriss"), (r"\bBAP1\b", "bap one"), (r"\bclaudin-4\b", "claudin four"), (r"\b3,041\b", "three thousand and forty-one"), (r"\b10,749\b", "ten thousand seven hundred and forty-nine")]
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
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--allow-file-access-from-files", f"--window-size={W},{H}", f"--screenshot={FR / f'{i:02d}.png'}", "file://" + str(html.resolve())], capture_output=True)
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
                "-c:v", "libx264", "-g", "50", "-c:a", "aac", "-b:a", "160k", "-ar", "44100", "-ac", "2", "-t", f"{sum(durs):.3f}", "-movflags", "+faststart", str(OUT / "map_explained.mp4")], check=True)
(FR / "full.wav").unlink(); (FR / "list.txt").unlink()
page = pathlib.Path("analysis/cdkn2a_video_player.html").read_text().replace("/*N*/", str(len(BEATS))).replace("/*TITLES*/", json.dumps([b[2] for b in BEATS])).replace("Why CDKN2A reads as deleted: narrated explanation", TITLE)
(OUT / "web" / "index.html").write_text(page)
print("wrote", OUT, f"{sum(durs):.0f}s")
