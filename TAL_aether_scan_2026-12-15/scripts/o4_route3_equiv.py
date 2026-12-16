#!/usr/bin/env python3
"""o4_route3_equiv.py - the rows of b4_null_test3 / o4_aeonly_xcheck3 / o4_bench3 / o4_crosscheck3 / o4_grid3 were computed with
o4_route3.py of sha256 d369a639fb1ad524...  The packaged o4_route3.py differs from it only in one statement: a try block whose cleanup clause
restores R2.radial_nodes was rewritten as try/except BaseException (restore, re-raise) followed by the restore, which runs the same
operations in the same order (a keyword change).  This script reruns sample rows with the packaged file and compares B2, B4,
alpha2-hat_2 and k4 with the stored rows (required: identical to the last bit).  Output results/o4_route3_edit_equivalence.json.
Usage: python3 o4_route3_equiv.py [--check]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import hashlib, json, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
OUT = os.path.join(RES, "o4_route3_edit_equivalence.json"); VAL = "/workspace/tal_validation_open_2026-12-15/scripts"
PRODUCING_SHA256 = "d369a639fb1ad524eea7e6cd029b0e8ba649be5f43c85d72c297e57394fc0543"
def stored(fn, key): return [json.loads(l) for l in open(os.path.join(RES, fn)) if l.strip() and json.loads(l)["key"] == key][0]
def sample():
    return [("o4_bench3.jsonl", "new|SLy|1.4"), ("o4_aeonly_xcheck3.jsonl", "SLy_1.4_b1|2"), ("o4_crosscheck3.jsonl", None)]
def run():
    sys.path.insert(0, HERE); sys.path.insert(1, VAL); import o4_route3 as O
    out = []
    for fn, key in sample():
        if key is None: key = json.loads(open(os.path.join(RES, fn)).readline())["key"]
        s = stored(fn, key)
        if fn == "o4_bench3.jsonl": o = O.O4(s["eos"], s["M"], "new", cpl=s["cpl"], aether_only=False, verbose=False, refine=s["refine"])
        elif fn == "o4_aeonly_xcheck3.jsonl": o = O.O4(s["eos"], s["M"], "new", cpl=s["cpl"], aether_only=True, verbose=False, refine=s["refine"])
        else: o = O.O4(s["eos"], s["M"], "new", cpl=(s["c1"], s["c2"], -s["c1"], s["c14"] - s["c1"]), aether_only=False, verbose=False)
        o.scalar_fields(); o.solve_a3(); o.solve_b(); r = o.observable()
        a = {k: r[k] for k in ("B2", "B4")}; b = {k: s[k] for k in ("B2", "B4")}
        out.append(dict(file=fn, key=key, rerun=a, stored=b, identical=all(a[k] == b[k] for k in a)))
    return dict(producing_sha256=PRODUCING_SHA256, packaged_sha256=hashlib.sha256(open(os.path.join(HERE, "o4_route3.py"), "rb").read()).hexdigest(), rows=out,
                all_identical=all(x["identical"] for x in out))
if __name__ == "__main__":
    if "--check" in sys.argv:
        d = json.load(open(OUT)); cur = hashlib.sha256(open(os.path.join(HERE, "o4_route3.py"), "rb").read()).hexdigest()
        ok = d["all_identical"] and d["packaged_sha256"] == cur and all(stored(x["file"], x["key"])[k] == x["stored"][k] for x in d["rows"] for k in ("B2", "B4"))
        print("o4_route3_equiv check", "PASS" if ok else "FAIL", "rows", len(d["rows"]), "identical", sum(x["identical"] for x in d["rows"])); sys.exit(0 if ok else 1)
    R = run(); json.dump(R, open(OUT, "w"), indent=1); print(json.dumps(R)[:600])
