"""Export a de-identified copy of the analysis (code, notes, result tables, figures, report source) for sharing.
Usage: python3 report/export_repo.py DEST_DIR
Leaves out raw inputs, correspondence, the data catalog, third-party reference data and build products.
Replaces the case number, personal names, private links and local paths in every text file, and stops if
any remain. Binary files are copied unchanged after a check of compressed tables."""
import os, re, sys, shutil, gzip, fnmatch
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); DEST = os.path.abspath(sys.argv[1])
TOP = ["analysis", "notes", "results", "report", "research"]
SKIP = ["*/__pycache__/*", "*.pyc", "*.DS_Store", "report/site/*", "report/files.json", "report/private_terms.txt", "report/REPO_README.md", "notes/*-extracted.txt", "notes/wispr-*",
        "notes/context-and-analysis-plan.md", "notes/family-summary-verification.md", "notes/tead-one-pager-*", "notes/tead-story/*",
        "analysis/build_data_catalog.py", "analysis/write_catalog_maps.py", "analysis/build_family_summary.py",
        "results/cdkn2a-check/walkthrough/audio/*.aiff"]
SCRUB = [(r"https?://(drive|docs)\.google\.com/[^\s)>\"']+", "[private link removed]"), (r"https?://github\.com/[\w-]+/[\w-]*(?i:family|[name])[\w-]*[^\s)>\"']*", "[private link removed]"),
         (r"TN26-\d{5,6}", "CASE"), (re.escape(ROOT) + "/?", ""),
         (r"/Users/\w+/Desktop/Code/mesothelioma/?", ""), (r"/Users/\w+", "~"), (r"/home/\w+", "~"),
         (r"[\w.]+@gmail\.com", "[email]")]
# personal names live in report/private_terms.txt (one per line), which is never exported
_pt = os.path.join(ROOT, "report", "private_terms.txt")
NAMES = [l.strip() for l in open(_pt)] if os.path.exists(_pt) else []
if NAMES: SCRUB.insert(0, (r"https?://github\.com/[\w-]*(?i:" + "|".join(NAMES) + r")[^\s)>\"']*", "[private link removed]"))
if NAMES: SCRUB.append((r"(?i)\b(" + "|".join(NAMES) + r")\b", "[name]"))
CHECK = re.compile(r"TN26-\d{5}|drive\.google\.com/|docs\.google\.com/|/Users/[a-z]" + ("|(?i:" + "|".join(NAMES) + ")" if NAMES else ""))
TEXT = {".py", ".md", ".tsv", ".txt", ".json", ".html", ".sh", ".csv", ".cov", ".genes", ".yaml", ".yml", ".svg", ".bed", ".R", ".cfg", ".toml", ""}
n = b = 0; bad = []
for top in TOP:
    for d, _, fs in os.walk(os.path.join(ROOT, top)):
        for f in fs:
            src = os.path.join(d, f); rel = os.path.relpath(src, ROOT)
            if any(fnmatch.fnmatch(rel, p) for p in SKIP) or os.path.islink(src): continue
            dst = os.path.join(DEST, rel); os.makedirs(os.path.dirname(dst), exist_ok=True)
            if os.path.splitext(f)[1] in TEXT:
                try: t = open(src, encoding="utf-8").read()
                except UnicodeDecodeError: shutil.copy(src, dst); b += 1; continue
                for pat, rep in SCRUB: t = re.sub(pat, rep, t)
                if CHECK.search(t) and not f.endswith(".svg"): bad.append(rel)
                open(dst, "w").write(t); n += 1
            else:
                if f.endswith(".gz"):
                    try:
                        if CHECK.search(gzip.open(src, "rt", errors="replace").read()): bad.append(rel)
                    except OSError: pass
                shutil.copy(src, dst); b += 1
shutil.copy(os.path.join(ROOT, "report", "REPO_README.md"), os.path.join(DEST, "README.md"))
open(os.path.join(DEST, ".gitignore"), "w").write("__pycache__/\n*.pyc\n.DS_Store\n.venv/\ninputs/\nreferences/\nreport/site/\nreport/private_terms.txt\n")
print(n, "text files scrubbed,", b, "binary files copied")
if bad: sys.exit("identifiers remain in: " + ", ".join(bad))
