#!/usr/bin/env python3
"""Check every rounded number in the v2 EN and HU reports against the v2 JSON result files.

For each numeric token found in reports/*_v2_EN.tex and reports/*_v2_HU.tex (table cells and prose),
the script searches all numbers stored in results/*.json (and simple derived quantities listed in
DERIVED) for a value that rounds to the printed token at the printed precision (round-half-to-even,
with a small tolerance for decimal/binary representation). Tokens that are labels, identifiers,
settings or literature constants are listed in ALLOWED with a reason. Any other unmatched token is
reported and makes the script exit with status 1.

Usage (from the unpacked archive root):  python3 code/verify_reports_v2.py
"""
import glob
import json
import math
import os
import re
import sys
from decimal import Decimal, ROUND_HALF_EVEN

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
REP = os.path.join(ROOT, "reports")

# Tokens that are not results: identifiers, settings, literature values, dates.
ALLOWED = {
    # version / DOI / dates / ORCID
    "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "2026", "19", "12",
    "10.5281", "25411391", "0009", "0005", "6300", "074X",
    # EOS names and pulsar names
    "2009", "2013", "1937", "21", "1744", "1134", "1748", "2446", "25", "26", "20", "22", "24",
    # settings and grids
    "0.1", "0.10", "0.05", "0.025", "0.075", "0.15", "0.20", "0.2", "0.02", "0.01", "0.005", "0.002",
    "1000", "1500", "2000", "2400", "2500", "3000", "5000", "10000", "200", "280",
    "1.2", "1.27", "1.4", "1.8", "2.0", "36", "24", "27", "16", "17", "11",
    "227", "500", "100", "300", "642", "716",
    "1.5", "2.5", "3.6", "50",
    # literature constants and reference values
    "299792.458", "1080", "2.5", "1.5", "1.6", "1.5578", "4.0745", "2.08", "2.15", "2.44", "0.4",
    "90", "22", "44", "0", "95", "245.43", "641.93", "716.36",
    "6.508",   # v1 linearized 36-star Route 2 minimax quoted from v1 (10.5281/zenodo.25411391)
    "6.10", "20.50", "1000.2000",   # fragments of printed lists c1 in {...,6,10,20,50,...}e-6 and NR in {1000,2000,3000}
    "320", "150",   # v1 wording |k4| ~ 150-320, quoted as the v1 claim
}


def walk(o, out):
    if isinstance(o, dict):
        for v in o.values():
            walk(v, out)
    elif isinstance(o, list):
        for v in o:
            walk(v, out)
    elif isinstance(o, bool) or o is None:
        return
    elif isinstance(o, (int, float)):
        if math.isfinite(o):
            out.append(float(o))
    elif isinstance(o, str):
        try:
            v = float(o)
            if math.isfinite(v):
                out.append(v)
        except ValueError:
            pass


def load_values():
    vals = []
    for p in sorted(glob.glob(os.path.join(RES, "*.json"))):
        with open(p, encoding="utf-8") as fh:
            walk(json.load(fh), vals)
    base = list(vals)
    # simple derived quantities that the reports may compute from stored values
    for v in base:
        vals.append(abs(v))
    # percentage differences between linearized and non-linearized minimax, ratios to bounds
    try:
        mm = json.load(open(os.path.join(RES, "branch_b_minimax_nuclear.json"), encoding="utf-8"))
        rows = mm if isinstance(mm, list) else next((v for v in mm.values() if isinstance(v, list)), [])
        for r in rows:
            if isinstance(r, dict) and "linearized_1d_abs_alpha2" in r and "nonlinear_1d_abs_alpha2" in r:
                a, b = r["linearized_1d_abs_alpha2"], r["nonlinear_1d_abs_alpha2"]
                vals.append((b - a) / a * 100.0)
                for bound in (1.6e-9, 2.5e-8, 1.5e-8):
                    vals.append(b / bound)
    except Exception as exc:  # pragma: no cover
        print("warning: minimax derived values unavailable:", exc)
    # percentage change of BSk25 k4 between response meshes NR=2000 and NR=3000
    try:
        cv = {r["tag"]: r for r in json.load(open(os.path.join(RES, "convergence_apr_bsk25.json"), encoding="utf-8"))}
        vals.append((cv["BSk25_mesh_NR3000"]["k4"] - cv["BSk25_ng5000_v1"]["k4"]) / cv["BSk25_ng5000_v1"]["k4"] * 100.0)
    except Exception as exc:  # pragma: no cover
        print("warning: BSk25 mesh change unavailable:", exc)
    return vals


NUM = r"[+-]?\d+(?:[.,]\d+|\{,\}\d+)?"
SCI = re.compile(r"(" + NUM + r")\s*\\times\s*10\^\{?(-?\d+)\}?")
PLAIN = re.compile(r"(?<![\w.])(" + NUM + r")(?![\w])")


def norm(tok):
    return tok.replace("{,}", ".").replace(",", ".").lstrip("+")


def tokens(tex):
    # drop comments and non-content commands
    lines = []
    for ln in tex.split("\n"):
        ln = re.sub(r"(?<!\\)%.*$", "", ln)
        lines.append(ln)
    t = "\n".join(lines)
    t = re.sub(r"\\(?:label|ref|includegraphics|cite)\{[^}]*\}", " ", t)
    t = re.sub(r"10\.5281/zenodo\.\d+", " ", t)
    t = t.replace(r"\hspace{0pt}", "")
    out = []
    spans = []
    for m in SCI.finditer(t):
        mant = norm(m.group(1))
        e = int(m.group(2))
        dec = len(mant.split(".")[1]) if "." in mant else 0
        out.append((m.group(0), float(mant) * 10.0 ** e, dec - e, "sci"))
        spans.append(m.span())
    masked = list(t)
    for a, b in spans:
        for i in range(a, b):
            masked[i] = " "
    t2 = "".join(masked)
    t2 = re.sub(r"\\[a-zA-Z]+", " ", t2)
    for m in PLAIN.finditer(t2):
        tok = norm(m.group(1))
        dec = len(tok.split(".")[1]) if "." in tok else 0
        out.append((m.group(1), float(tok), dec, "plain"))
    return out


def rounds_to(v, target, dec):
    q = Decimal(1).scaleb(-dec)
    try:
        r = Decimal(repr(v)).quantize(q, rounding=ROUND_HALF_EVEN)
    except Exception:
        return False
    return abs(float(r) - target) <= 0.5 * 10.0 ** (-dec) * 1e-6 + 1e-300 or r == Decimal(repr(target)).quantize(q, rounding=ROUND_HALF_EVEN)


def main():
    vals = load_values()
    print("numeric values collected from results/*.json (incl. derived):", len(vals))
    ok_all = True
    summary = {}
    for lang in ("EN", "HU"):
        path = os.path.join(REP, "TAL_nuclear_eos_robustness_2026-12-19_v2_%s.tex" % lang)
        tex = open(path, encoding="utf-8").read()
        toks = tokens(tex)
        matched = allowed = 0
        unmatched = []
        for raw, val, dec, kind in toks:
            key = norm(raw)
            if rounds_to_any(val, dec, vals):
                matched += 1
            elif key.lstrip("-") in ALLOWED or key in ALLOWED or (kind == "sci" and norm(raw.split(chr(92))[0]) in ALLOWED):
                allowed += 1
            else:
                unmatched.append((raw, kind))
        summary[lang] = (len(toks), matched, allowed, unmatched)
        print("%s: %d numeric tokens; %d matched to JSON values at printed precision; %d allowed labels/settings/constants; %d unmatched"
              % (lang, len(toks), matched, allowed, len(unmatched)))
        for raw, kind in unmatched:
            print("   UNMATCHED", lang, kind, raw)
        if unmatched:
            ok_all = False
    print("RESULT:", "PASS" if ok_all else "FAIL")
    return 0 if ok_all else 1


def rounds_to_any(val, dec, vals):
    for v in vals:
        if rounds_to(v, val, dec) or rounds_to(abs(v), abs(val), dec) and (v < 0) == (val < 0):
            return True
        if rounds_to(v * 100.0, val, dec):  # fractions printed as percentages
            return True
    return False


if __name__ == "__main__":
    sys.exit(main())
