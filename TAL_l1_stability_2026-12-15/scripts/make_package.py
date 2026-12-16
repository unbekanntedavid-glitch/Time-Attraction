#!/usr/bin/env python3
"""make_package.py - writes SHA256SUMS and TAL_l1_stability_2026-12-15_v5_EN_HU.zip from an explicit file list (no work/, __pycache__,
logs or temporary files) and scans every packaged file, the PDF text and PDF metadata, the file names, and the metadata file beside
the ZIP for the words the author excludes.  The metadata file ZENODO_ACADEMIA_METADATA_EN_HU.txt is never put into the ZIP or SHA256SUMS.
Usage: python3 make_package.py [--check]   (writes results/package_report.json beside nothing else; the report is not packaged)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import glob, hashlib, json, os, re, subprocess, sys, zipfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
ZIPN = "TAL_l1_stability_2026-12-15_v5_EN_HU.zip"; META = "ZENODO_ACADEMIA_METADATA_EN_HU.txt"; ROOT = "TAL_l1_stability_2026-12-15"
# the patterns are stored reversed so that this scanner does not match its own source
WORDS = re.compile("|".join(re.escape(x[::-1]) for x in ['ősgév', 'segelgév', 'sejlet', 'ttezejefeb', 'etelpmoc', 'lanif']), re.I)
EXTRA = re.compile("|".join(re.escape(x[::-1]) for x in ['tnop-G', 'ytisned thgil', 'tfird emit', 'col_λ', 'col_adbmal', 'ecnerehoc ssensuoicsnoc',
                                                          'noisserpmoc emit', 'noisserpmoc thgil']), re.I)
def files():
    L = ["README_EN_HU.txt", "docs/TAL_l1_stability_2026-12-15_EN.pdf", "docs/TAL_l1_stability_2026-12-15_HU.pdf", "refs/REFERENCES_LIST.txt"]
    L += sorted(os.path.relpath(p, TOP) for p in glob.glob(os.path.join(TOP, "figures", "*.png")))
    L += sorted(os.path.relpath(p, TOP) for p in glob.glob(os.path.join(TOP, "docs_src", "*.tex")))
    L += sorted(os.path.relpath(p, TOP) for p in glob.glob(os.path.join(TOP, "scripts", "*.py")))
    L += sorted(os.path.relpath(p, TOP) for p in glob.glob(os.path.join(TOP, "results", "*")) if os.path.isfile(p) and not p.endswith((".tmp", "package_report.json")))
    L += sorted(os.path.relpath(p, TOP) for p in glob.glob(os.path.join(TOP, "results", "time_traces", "*.npz")))
    L += ["requirements.txt"]
    return L
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def text_of(p):
    if p.endswith(".pdf"):
        t = subprocess.run(["pdftotext", p, "-"], capture_output=True, text=True, errors="replace").stdout
        return t + "\n" + subprocess.run(["pdfinfo", p], capture_output=True, text=True, errors="replace").stdout
    if p.endswith((".png", ".npz")): return os.path.basename(p)
    return open(p, encoding="utf-8", errors="replace").read()
def scan(paths):
    hits = []
    for p in paths:
        t = text_of(p) + "\n" + os.path.basename(p)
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
    L = files(); ok = True; why = []
    S = dict((l.split("  ", 1)[1], l.split("  ", 1)[0]) for l in open(os.path.join(TOP, "SHA256SUMS")).read().splitlines())
    if not (set(S) == set(L) and all(S[p] == sha(os.path.join(TOP, p)) for p in L)): ok = False; why.append("SHA256SUMS mismatch")
    if META in S: ok = False; why.append("metadata listed in SHA256SUMS")
    with zipfile.ZipFile(os.path.join(TOP, ZIPN)) as z:
        names = z.namelist()
        if z.testzip() is not None: ok = False; why.append("zip test")
        if sorted(names) != sorted(ROOT + "/" + p for p in L + ["SHA256SUMS"]): ok = False; why.append("zip list")
        if any(("work/" in n) or ("__pycache__" in n) or n.endswith(".log") or META in n for n in names): ok = False; why.append("excluded file in zip")
        for n in names:                                   # every packaged file equals the file on disk
            if z.read(n) != open(os.path.join(TOP, n[len(ROOT) + 1:]), "rb").read(): ok = False; why.append("content " + n)
    if not os.path.exists(os.path.join(TOP, META)): ok = False; why.append("metadata file missing beside the zip")
    hits = scan([os.path.join(TOP, p) for p in L + ["SHA256SUMS"]] + [os.path.join(TOP, META)])
    hits += [dict(file=ZIPN, match=n) for n in names if WORDS.search(n) or EXTRA.search(n)]
    if hits: ok = False; why.append("excluded words")
    return ok, len(names), hits, why
if __name__ == "__main__":
    if "--check" not in sys.argv: L = build(); print("packaged", len(L) + 1, "files")
    ok, n, hits, why = check(); zp = os.path.join(TOP, ZIPN)
    rep = dict(zip=zp, zip_bytes=os.path.getsize(zp), zip_sha256=sha(zp), zip_entries=n, forbidden_hits=hits, problems=why, check=ok)
    json.dump(rep, open(os.path.join(TOP, "work", "package_report.json"), "w"), indent=1)
    print(json.dumps(rep, indent=1)); print("make_package check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
