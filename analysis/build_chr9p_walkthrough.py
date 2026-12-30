"""Narrated, scene-by-scene walkthrough of the chromosome 9p read view.
Reuses the drawing code of analysis/chr9p_igv_template.html and the data assembled by plot_chr9p_igv.py.
Narration: analysis/chr9p_walkthrough_scenes.json. Voice: macOS `say` (offline), encoded with ffmpeg.
Output: results/cdkn2a-check/walkthrough/{index.html, audio/NN.mp3, script.md}
Run from the project root after plot_chr9p_igv.py:  python3 analysis/build_chr9p_walkthrough.py [--no-audio]"""
import json, re, subprocess, sys, pathlib
OUT = pathlib.Path("results/cdkn2a-check/walkthrough"); (OUT / "audio").mkdir(parents=True, exist_ok=True)
VOICE, RATE = "Samantha", "172"
scenes = json.load(open("analysis/chr9p_walkthrough_scenes.json"))
SAY = [(r"\bMTAP\b", "M-tap"), (r"\bCDKN2A\b", "C D K N 2 A"), (r"\b9p\b", "nine P"), (r"\bp16\b", "P sixteen"),
       (r"50 / 50", "fifty fifty"), (r"(\d+) / (\d+)", r"\1 to \2"), (r"(\d+)-fold", r"\1 fold"), (r"\bCaris\b", "Karis")]
def spoken(t):
    for a, b in SAY: t = re.sub(a, b, t)
    return t
if "--no-audio" not in sys.argv:
    for i, s in enumerate(scenes):
        aiff = OUT / "audio" / f"{i:02d}.aiff"
        subprocess.run(["say", "-v", VOICE, "-r", RATE, "-o", str(aiff), spoken(s["text"])], check=True)
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(aiff), "-ac", "1", "-c:a", "libmp3lame", "-b:a", "64k",
                        str(OUT / "audio" / f"{i:02d}.mp3")], check=True)
        aiff.unlink()
for s in scenes: s["say"] = spoken(s["text"])
built = open("results/cdkn2a-check/chr9p_igv_view.html").read()     # data already substituted
draw = built[built.index("<script>") + 8: built.rindex("</script>")]
html = open("analysis/chr9p_walkthrough_template.html").read().replace("/*DRAW*/", draw).replace("/*SCENES*/", json.dumps(scenes))
(OUT / "index.html").write_text(html)
(OUT / "script.md").write_text("# Chromosome 9p walkthrough: narration script\n\n" + "\n\n".join(
    f"**{i+1}. {s['title']}**\n\n{s['text']}" for i, s in enumerate(scenes)) + "\n")
print(len(scenes), "scenes;", sum(len(s["text"].split()) for s in scenes), "words")
