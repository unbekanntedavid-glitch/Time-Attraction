#!/usr/bin/env python3
"""make_package.py - writes SHA256SUMS and TAL_aether_scan_2026-12-15_v2_EN_HU.zip from an explicit file list (no work/,
__pycache__, logs or reference PDFs) and scans every packaged file, the PDF text and PDF metadata, and the metadata file
beside the ZIP for the forbidden words.  The metadata file is never put into the ZIP or SHA256SUMS.
Usage: python3 make_package.py [--check]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import glob, hashlib, json, os, re, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
ZIPN = "TAL_aether_scan_2026-12-15_v2_EN_HU.zip"; META = "ZENODO_ACADEMIA_METADATA_EN_HU.txt"; ROOT = "TAL_aether_scan_2026-12-15"
# the patterns are stored reversed so that this scanner does not match itself
WORDS = re.compile("|".join(re.escape(x[::-1]) for x in ['ősgév', 'segelgév', 'sejlet', 'ttezejefeb', 'etelpmoc', 'lanif']), re.I)
EXTRA = re.compile("|".join(re.escape(x[::-1]) for x in ['tnop-G', 'ytisned thgil', 'tfird emit', 'col_λ', 'col_adbmal', 'ecnerehoc ssensuoicsnoc', 'noisserpmoc emit/thgil']), re.I)
def files():
    L = ["README_EN_HU.txt", "tal_aether_scan_EN.pdf", "tal_aether_scan_HU.pdf", "refs/REFERENCES_LIST.txt"]
    L += sorted(os.path.relpath(p, TOP) for p in glob.glob(os.path.join(TOP, "fig*_*.png")))
    L += sorted(os.path.relpath(p, TOP) for p in glob.glob(os.path.join(TOP, "docs_src", "*.tex")))
    L += sorted(os.path.relpath(p, TOP) for p in glob.glob(os.path.join(TOP, "scripts", "*.py")))
    L += sorted(os.path.relpath(p, TOP) for p in glob.glob(os.path.join(TOP, "results", "*")) if os.path.isfile(p))
    return L
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def text_of(p):
    if p.endswith(".pdf"):
        t = subprocess.run(["pdftotext", p, "-"], capture_output=True, text=True, errors="replace").stdout
        return t + "\n" + subprocess.run(["pdfinfo", p], capture_output=True, text=True, errors="replace").stdout
    if p.endswith(".png"): return os.path.basename(p)
    return open(p, encoding="utf-8", errors="replace").read()
def scan(paths):
    hits = []
    for p in paths:
        t = text_of(p)
        for rx in (WORDS, EXTRA):
            for m in rx.finditer(t): hits.append(dict(file=os.path.relpath(p, TOP), match=m.group(0), context=t[max(0, m.start() - 40):m.end() + 40].replace("\n", " ")))
    return hits
def build():
    L = files()
    with open(os.path.join(TOP, "SHA256SUMS"), "w") as f:
        for p in L: f.write("%s  %s\n" % (sha(os.path.join(TOP, p)), p))
    zp = os.path.join(TOP, ZIPN)
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for p in L + ["SHA256SUMS"]:
            zi = zipfile.ZipInfo(ROOT + "/" + p, date_time=(2026, 12, 15, 12, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; zi.external_attr = 0o644 << 16
            z.writestr(zi, open(os.path.join(TOP, p), "rb").read())
    return L
def check():
    L = files(); ok = True
    S = dict((l.split("  ", 1)[1], l.split("  ", 1)[0]) for l in open(os.path.join(TOP, "SHA256SUMS")).read().splitlines())
    ok &= set(S) == set(L) and all(S[p] == sha(os.path.join(TOP, p)) for p in L); ok &= META not in S
    with zipfile.ZipFile(os.path.join(TOP, ZIPN)) as z:
        names = z.namelist(); ok &= z.testzip() is None
        ok &= sorted(names) == sorted(ROOT + "/" + p for p in L + ["SHA256SUMS"])
        ok &= not any(("work/" in n) or ("__pycache__" in n) or n.endswith(".log") or META in n for n in names)
    hits = scan([os.path.join(TOP, p) for p in L + ["SHA256SUMS"]] + [os.path.join(TOP, META)])
    hits += [dict(file=ZIPN, match=n) for n in names if WORDS.search(n)]
    ok &= not hits
    return ok, len(names), hits
if __name__ == "__main__":
    if "--check" not in sys.argv: L = build(); print("packaged", len(L) + 1, "files")
    ok, n, hits = check()
    zp = os.path.join(TOP, ZIPN)
    rep = dict(zip=zp, zip_bytes=os.path.getsize(zp), zip_sha256=sha(zp), zip_entries=n, forbidden_hits=hits, check=ok)
    json.dump(rep, open(os.path.join(TOP, "work", "package_report.json"), "w"), indent=1)
    print(json.dumps(rep, indent=1)); print("make_package check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
