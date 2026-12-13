#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Byte-identity check helper for make_figures.py, build_docs.py and build_texts.py.
Copies the package (without work/, the zip and SHA256SUMS) into a temporary folder, reruns the script there
and compares the files it produces with the ones in the package, byte by byte.
Author: David Szabolcsi (ORCID: 0009-0005-6300-074X). Licence: CC BY-NC 4.0 International."""
import filecmp, os, shutil, subprocess, sys, tempfile

SKIP = {"work", "__pycache__", "SHA256SUMS", "TAL_nyitott_ablak_MORE_2026-12-13_r2_EN_HU.zip"}

def run(script_path, targets):
    here = os.path.dirname(os.path.abspath(script_path)); name = os.path.basename(script_path)
    with tempfile.TemporaryDirectory(prefix="tal_ow_repro_") as tmp:
        dst = os.path.join(tmp, "pkg")
        shutil.copytree(here, dst, ignore=lambda d, names: [n for n in names if n in SKIP])
        for t in targets:
            p = os.path.join(dst, t)
            if os.path.exists(p):
                os.remove(p)
        r = subprocess.run([sys.executable, name], cwd=dst, capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stdout[-2000:], r.stderr[-2000:]); sys.exit(2)
        bad = [t for t in targets if not os.path.exists(os.path.join(dst, t)) or not filecmp.cmp(os.path.join(dst, t), os.path.join(here, t), shallow=False)]
    print("--check (%s): %d files regenerated, %d identical, %d differ %s" % (name, len(targets), len(targets) - len(bad), len(bad), bad))
    sys.exit(1 if bad else 0)
