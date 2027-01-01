#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Per-monomial gates for the mixed eps2^2 s^1 and eps2^2 s^2 coefficients.

The original 1002 checks are left unchanged. Every gate added here is stored in a
separate dictionary and counted separately. Only the pre-fixed acceptance limits
are used. Level 1 is evaluated at s=0, so it has no s^1 or s^2 monomial; its
eps2^2 coefficients are covered separately as s=0 coefficients.
"""
from __future__ import annotations
from fractions import Fraction
import math
from mpmath import mp
from jets5 import JetSpace
from fields import build_level1, build_level2, curvature_4d

BULK = ("EH", "I1", "I2", "I3", "I4")
BOUNDARY = ("GHY", "GHY_ref_kov_diag")
QUANTITIES = BULK + BOUNDARY
MIXED = tuple(f"v{iv}_e2_s{s}" for s in (1, 2) for iv in range(7))

def _sec(k):
    return "bulk" if k in BULK else "boundary"

def _stored_l2(rec, k, key):
    blk = rec["variations_s_ge_1"]
    return Fraction(blk[_sec(k)][k].get(key, "0"))

def _stored_l1(desc, k, key):
    return Fraction(desc[_sec(k)][k].get(key, "0"))

def _finite(x):
    try:
        return math.isfinite(float(x))
    except (TypeError, ValueError, OverflowError):
        return False

def _f(x):
    return float(x)


def _scale_from_record(rec, k):
    scale = 1.0
    for blk_name in ("base_s0", "variations_s_ge_1"):
        blk = rec.get(blk_name)
        if not isinstance(blk, dict):
            continue
        for val in blk[_sec(k)][k].values():
            scale = max(scale, abs(float(Fraction(val))))
    return scale

def _extract_float_record(case, xi2_val, component, sector, cfg, rec):
    import numpy as np
    import numeric_crosscheck as nc
    nv, ne, ns = int(cfg["nv"]), int(cfg["ne"]), int(cfg["ns"])
    rv, re_, rs = float(cfg["rv"]), float(cfg["re"]), float(cfg["rs"])
    wv = np.exp(2j * np.pi * np.arange(nv) / nv)
    we = np.exp(2j * np.pi * np.arange(ne) / ne)
    ws = np.exp(2j * np.pi * np.arange(ns) / ns)
    grid = np.zeros((nv, ne, ns, len(QUANTITIES)), dtype=complex)
    for i in range(nv):
        for j in range(ne):
            for m in range(ns):
                sample = nc.evaluate_level2(case, rv*wv[i], re_*we[j], rs*ws[m], mode="orig",
                                            xi2_val=xi2_val, component=component, sector=sector)
                nc.require_finite(sample, "mixed_extra", "grid", case)
                grid[i, j, m] = sample
    coeff = np.fft.fftn(grid, axes=(0, 1, 2)) / (nv * ne * ns)
    nc.require_finite(coeff, "mixed_extra", "Fourier", case)
    ext = {}
    for p in range(7):
        for q in range(3):
            for r_ord in range(3):
                scaled = coeff[p, q, r_ord] / ((rv**p) * (re_**q) * (rs**r_ord))
                nc.require_finite(scaled, "mixed_extra", "scaled Fourier", case)
                key = f"v{p}_e{q}_s{r_ord}"
                for n, k in enumerate(QUANTITIES):
                    ext[(k, key)] = complex(scaled[n])
    scales = {k: _scale_from_record(rec, k) for k in QUANTITIES}
    return ext, scales

def _mp_extra_worker(args):
    import numeric_crosscheck as nc
    case, xi2_frac, component, sector, dps, cfg = args
    nv, ne, ns = int(cfg["nv"]), int(cfg["ne"]), int(cfg["ns"])
    with mp.workdps(dps):
        rv = mp.mpf(str(cfg["rv"]))
        re_ = mp.mpf(str(cfg["re"]))
        rs = mp.mpf(str(cfg["rs"]))
        wv = [mp.exp(2j * mp.pi * i / nv) for i in range(nv)]
        we = [mp.exp(2j * mp.pi * j / ne) for j in range(ne)]
        ws = [mp.exp(2j * mp.pi * m / ns) for m in range(ns)]
        grid = [[[None]*ns for _ in range(ne)] for _ in range(nv)]
        xi2_mp = mp.mpf(xi2_frac.numerator) / mp.mpf(xi2_frac.denominator)
        for i in range(nv):
            for j in range(ne):
                for m in range(ns):
                    sample = nc._eval_level2_mp(case, rv*wv[i], re_*we[j], rs*ws[m], xi2_frac,
                                                component=component, sector=sector)
                    nc.require_finite_mp(sample, "mixed_extra_mp", "grid", case)
                    grid[i][j][m] = sample
        norm = mp.mpf(nv * ne * ns)
        extracted = {}
        for p in range(7):
            pv = [mp.exp(-2j * mp.pi * p * i / nv) for i in range(nv)]
            for q in range(3):
                pe = [mp.exp(-2j * mp.pi * q * j / ne) for j in range(ne)]
                for r_ord in range(3):
                    ps = [mp.exp(-2j * mp.pi * r_ord * m / ns) for m in range(ns)]
                    sums = [mp.mpc(0)] * len(QUANTITIES)
                    for i in range(nv):
                        for j in range(ne):
                            wve = pv[i] * pe[j]
                            for m in range(ns):
                                w = wve * ps[m]
                                g_ijm = grid[i][j][m]
                                for n in range(len(QUANTITIES)):
                                    sums[n] += g_ijm[n] * w
                    denom = norm * (rv**p) * (re_**q) * (rs**r_ord)
                    vals = [s_n / denom for s_n in sums]
                    nc.require_finite_mp(vals, "mixed_extra_mp", "scaled Fourier", case)
                    key = f"v{p}_e{q}_s{r_ord}"
                    for n, k in enumerate(QUANTITIES):
                        extracted[(k, key)] = vals[n]
    return (case, str(xi2_frac), component, sector, dps, extracted)

def _float_extra_worker(args):
    name, label, case, xi2_val, component, sector, cfg, rec = args
    ext, scales = _extract_float_record(case, xi2_val, component, sector, cfg, rec)
    return name, label, ext, scales

def compute_extra_numeric(l2, criteria):
    """Numeric extraction for stored individual variations and individual sectors."""
    from multiprocessing import Pool
    spec = criteria["settings_spec"]
    records = {}
    for name, rec in l2["records"].items():
        if rec["component"] != "all":
            records[name] = rec
    records.update(l2["sector_records"])
    out = {name: {"float": {}, "scale": {}, "mp": {}} for name in records}
    float_jobs = []
    for name, rec in records.items():
        case = int(rec["case"])
        xi2_val = float(Fraction(rec["xi2"]))
        for label, key in (
            ("float64_A", "level2_A_baseline"),
            ("float64_B", "level2_B_higher_samples"),
            ("float64_C", "level2_C_shifted_radii"),
        ):
            float_jobs.append((name, label, case, xi2_val, rec["component"], rec["sector"], spec[key], rec))
    if float_jobs:
        with Pool(processes=min(6, len(float_jobs))) as pool:
            for name, label, ext, scales in pool.map(_float_extra_worker, float_jobs):
                out[name]["float"][label] = ext
                out[name]["scale"][label] = scales

    jobs = []
    cfgD = spec["level2_D_mpmath"]
    for name, rec in records.items():
        if int(rec["case"]) != 0:
            continue
        xi2 = Fraction(rec["xi2"])
        for dps in cfgD["dps_list"]:
            jobs.append((0, xi2, rec["component"], rec["sector"], int(dps), cfgD, name))
    packed = [(case, xi2, component, sector, dps, cfg) for case, xi2, component, sector, dps, cfg, name in jobs]
    if packed:
        with Pool(processes=min(6, len(packed))) as pool:
            results = pool.map(_mp_extra_worker, packed)
        for job, result in zip(jobs, results):
            name = job[-1]
            dps = result[4]
            out[name]["mp"][dps] = result[5]
    return out

def build(l1_records, l2, criteria, cap):
    checks = {}
    rows = []
    tols = criteria["numeric_crosscheck_tolerances"]
    stab = criteria["stability_between_settings"]
    sp = JetSpace(max_v=6, max_e=2, max_s=2, spatial=2)

    def gate(name, ok):
        if name in checks:
            raise RuntimeError(f"duplicate mixed-term check {name}")
        checks[name] = bool(ok)
        return bool(ok)

    def numeric_gate(name, abs_err, scale, limit):
        finite = _finite(abs_err) and _finite(scale) and scale > 0
        scaled = (abs_err / scale) if finite else float("inf")
        ok = finite and _finite(scaled) and abs_err >= 0 and scaled <= limit
        gate(name, ok)
        return dict(abs_err=_f(abs_err) if finite else None,
                    scaled_err=_f(scaled) if finite and _finite(scaled) else None,
                    scale=_f(scale) if _finite(scale) else None,
                    limit=limit, passed=bool(ok))

    extra_numeric = compute_extra_numeric(l2, criteria)

    # ---------- Level 2 ----------
    l2_records = dict(l2["records"])
    l2_records.update(l2["sector_records"])

    def parse_name(name):
        # case{c}_{xi}_{component} or case{c}_xi0_all_{sector}
        parts = name.split("_")
        case = int(parts[0][4:])
        xi_label = parts[1]
        rest = parts[2:]
        if rest[-1] in ("H0", "H2", "KRW"):
            sector = rest[-1]
            component = "all"
        else:
            sector = "all"
            component = "_".join(rest)
        return case, xi_label, component, sector

    for name in sorted(l2_records):
        rec = l2_records[name]
        case = int(rec["case"])
        xi_label = "xi0" if Fraction(rec["xi2"]) == 0 else "xi1_4"
        component = rec["component"]
        sector = rec["sector"]
        xi2 = Fraction(rec["xi2"])
        c_tilde = curvature_4d(build_level2(sp, case=case, component=component, sector=sector, mode="tilde", xi2=xi2))
        combined = component == "all" and sector == "all"
        numeric_available = combined
        for k in QUANTITIES:
            for key in MIXED:
                iv = int(key.split("_")[0][1:])
                s_ord = int(key[-1])
                orig = _stored_l2(rec, k, key)
                tilde = c_tilde[k].get((iv, 2, s_ord), Fraction(0))
                eq_name = f"mixed_l2_{name}_{k}_{key}_orig_eq_tilde"
                eq_ok = gate(eq_name, orig == tilde)
                row = dict(
                    level=2, record=name, case=case, xi2=rec["xi2"], component=component, sector=sector,
                    section=_sec(k), quantity=k, monomial=key, s_order=s_ord,
                    stored_nonzero=orig != 0,
                    exact_orig=str(orig), exact_tilde=str(tilde),
                    gates={"exact_orig_eq_tilde": eq_ok},
                    numeric={},
                )
                if numeric_available:
                    tag = name
                    exact_f = float(orig)
                    # float64 settings A, B, C versus the exact rational coefficient
                    for label, ext, tol_key in (
                        ("float64_A", cap["extA"], "level2_float64_A_baseline_max_scaled_difference"),
                        ("float64_B", cap["extB"], "level2_float64_B_higher_samples_max_scaled_difference"),
                        ("float64_C", cap["extC"], "level2_float64_C_shifted_radii_max_scaled_difference"),
                    ):
                        val = ext[tag][(k, key)]
                        err = abs(val - exact_f)
                        scale = cap["scale_float"][label][tag][k]
                        limit = float(tols[tol_key])
                        row["numeric"][label] = numeric_gate(
                            f"mixed_l2_{name}_{k}_{key}_{label}_vs_exact", err, scale, limit)
                    # stability A/B and A/C
                    for label, other, tol_key in (
                        ("stability_A_vs_B", cap["extB"], "float64_A_vs_B_sample_sweep_max_scaled_difference"),
                        ("stability_A_vs_C", cap["extC"], "float64_A_vs_C_radius_sweep_max_scaled_difference"),
                    ):
                        diff = abs(cap["extA"][tag][(k, key)] - other[tag][(k, key)])
                        scale = cap["scale_float"]["float64_A"][tag][k]
                        limit = float(stab[tol_key])
                        row["numeric"][label] = numeric_gate(
                            f"mixed_l2_{name}_{k}_{key}_{label}", diff, scale, limit)
                    if case == 0:
                        for dps in (30, 40, 60):
                            with mp.workdps(dps + 10):
                                val = cap["extD"][(xi_label, dps)][(k, key)]
                                ex = mp.mpf(orig.numerator) / mp.mpf(orig.denominator)
                                err = abs(val - ex)
                                scale = cap["scaleD"][(xi_label, dps)][k]
                                scaled = err / scale
                            limit = float(tols[f"level2_mpmath_wp{dps}_max_scaled_difference"])
                            row["numeric"][f"mpmath_wp{dps}"] = numeric_gate(
                                f"mixed_l2_{name}_{k}_{key}_mpmath_wp{dps}_vs_exact", err, scale, limit)
                        # A versus mpmath 40
                        with mp.workdps(60):
                            vA = cap["extA"][tag][(k, key)]
                            dv = abs(mp.mpc(mp.mpf(vA.real), mp.mpf(vA.imag)) - cap["extD"][(xi_label, 40)][(k, key)])
                        scale = cap["scale_float"]["float64_A"][tag][k]
                        row["numeric"]["stability_A_vs_mpmath40"] = numeric_gate(
                            f"mixed_l2_{name}_{k}_{key}_stability_A_vs_mpmath40", dv, scale,
                            float(stab["float64_A_vs_mpmath40_max_scaled_difference"]))
                        for label, d1, d2, tol_key in (
                            ("precision_wp30_vs_wp40", 30, 40, "isolated_precision_wp30_vs_wp40_max_scaled_difference"),
                            ("precision_wp40_vs_wp60", 40, 60, "isolated_precision_wp40_vs_wp60_max_scaled_difference"),
                        ):
                            cmp_dps = 70
                            with mp.workdps(cmp_dps):
                                z1 = cap["extD"][(xi_label, d1)][(k, key)]
                                z2 = cap["extD"][(xi_label, d2)][(k, key)]
                                dv = abs(z1 - z2)
                                scale = cap["scaleD"][(xi_label, d2)][k]
                            row["numeric"][label] = numeric_gate(
                                f"mixed_l2_{name}_{k}_{key}_{label}", dv, scale, float(stab[tol_key]))
                    else:
                        row["numeric_note"] = "mpmath and precision sweeps were computed only for case 0, as in the original numerical design"
                else:
                    ex = extra_numeric[name]
                    exact_f = float(orig)
                    for label, tol_key in (
                        ("float64_A", "level2_float64_A_baseline_max_scaled_difference"),
                        ("float64_B", "level2_float64_B_higher_samples_max_scaled_difference"),
                        ("float64_C", "level2_float64_C_shifted_radii_max_scaled_difference"),
                    ):
                        val = ex["float"][label][(k, key)]
                        err = abs(val - exact_f)
                        scale = ex["scale"][label][k]
                        row["numeric"][label] = numeric_gate(
                            f"mixed_l2_{name}_{k}_{key}_{label}_vs_exact", err, scale, float(tols[tol_key]))
                    for label, other, tol_key in (
                        ("stability_A_vs_B", "float64_B", "float64_A_vs_B_sample_sweep_max_scaled_difference"),
                        ("stability_A_vs_C", "float64_C", "float64_A_vs_C_radius_sweep_max_scaled_difference"),
                    ):
                        diff = abs(ex["float"]["float64_A"][(k, key)] - ex["float"][other][(k, key)])
                        scale = ex["scale"]["float64_A"][k]
                        row["numeric"][label] = numeric_gate(
                            f"mixed_l2_{name}_{k}_{key}_{label}", diff, scale, float(stab[tol_key]))
                    if case == 0:
                        for dps in (30, 40, 60):
                            with mp.workdps(dps + 10):
                                val = ex["mp"][dps][(k, key)]
                                exact_mp = mp.mpf(orig.numerator) / mp.mpf(orig.denominator)
                                err = abs(val - exact_mp)
                                scale = mp.mpf(ex["scale"]["float64_A"][k])
                            limit = float(tols[f"level2_mpmath_wp{dps}_max_scaled_difference"])
                            row["numeric"][f"mpmath_wp{dps}"] = numeric_gate(
                                f"mixed_l2_{name}_{k}_{key}_mpmath_wp{dps}_vs_exact", err, scale, limit)
                        with mp.workdps(60):
                            vA = ex["float"]["float64_A"][(k, key)]
                            dv = abs(mp.mpc(mp.mpf(vA.real), mp.mpf(vA.imag)) - ex["mp"][40][(k, key)])
                        row["numeric"]["stability_A_vs_mpmath40"] = numeric_gate(
                            f"mixed_l2_{name}_{k}_{key}_stability_A_vs_mpmath40", dv, ex["scale"]["float64_A"][k],
                            float(stab["float64_A_vs_mpmath40_max_scaled_difference"]))
                        for label, d1, d2, tol_key in (
                            ("precision_wp30_vs_wp40", 30, 40, "isolated_precision_wp30_vs_wp40_max_scaled_difference"),
                            ("precision_wp40_vs_wp60", 40, 60, "isolated_precision_wp40_vs_wp60_max_scaled_difference"),
                        ):
                            with mp.workdps(70):
                                dv = abs(ex["mp"][d1][(k, key)] - ex["mp"][d2][(k, key)])
                                scale = mp.mpf(ex["scale"]["float64_A"][k])
                            row["numeric"][label] = numeric_gate(
                                f"mixed_l2_{name}_{k}_{key}_{label}", dv, scale, float(stab[tol_key]))
                    else:
                        row["numeric_note"] = "mpmath and precision sweeps were computed only for case 0, matching the original numerical design"
                rows.append(row)

    # ---------- Level 1 (s=0): eps2^2 coefficients, not mixed s terms ----------
    for name in sorted(l1_records):
        rec = l1_records[name]
        for k in QUANTITIES:
            for iv in range(7):
                key = f"v{iv}_e2"
                orig = _stored_l1(rec["original"], k, key)
                tilde = _stored_l1(rec["transformed"], k, key)
                eq_ok = gate(f"mixed_l1_{name}_{k}_{key}_orig_eq_tilde", orig == tilde)
                row = dict(
                    level=1, record=name, case=rec["case"], xi2=rec["xi2"], component="s0", sector=rec["sector"],
                    section=_sec(k), quantity=k, monomial=key, s_order=0,
                    stored_nonzero=orig != 0,
                    exact_orig=str(orig), exact_tilde=str(tilde),
                    gates={"exact_orig_eq_tilde": eq_ok},
                    numeric={},
                )
                if rec["sector"] == "all":
                    tag = name
                    for mode in ("orig", "tilde"):
                        val = cap["ext1"][(tag, mode)][(k, key)]
                        err = abs(val - float(orig))
                        scale = cap["scale1"][(tag, mode)][k]
                        row["numeric"][f"float64_{mode}"] = numeric_gate(
                            f"mixed_l1_{name}_{k}_{key}_float64_{mode}_vs_exact", err, scale,
                            float(tols["level1_2d_fft_float64_max_scaled_difference"]))
                else:
                    row["numeric_note"] = "Level-1 numerical crosscheck covers sector all only."
                rows.append(row)

    # Put the quantity into the path so the verifier can apply the existing
    # quantity-specific comparison tolerances (EH / aether / boundary).
    for row in rows:
        q = row["quantity"]
        row["numeric"] = {label: {q: item} for label, item in row["numeric"].items()}

    summary = summarize(rows, checks)
    return dict(
        note=(
            "Per-monomial gates added after the original 1002 checks. The original check list is unchanged. "
            "Each monomial v^n eps2^2 s^1 and v^n eps2^2 s^2, including omitted exact zeros, is gated separately. "
            "Scaled errors use the same quantity scale as the corresponding aggregate check. "
            "Only the pre-fixed acceptance limits are used. "
            "Level 1 is at s=0 and has no s^1 or s^2 monomial; its eps2^2 rows are s=0 coefficients. "
            "Exact s=0 and eps2=0 reductions do not verify these mixed terms."
        ),
        original_checks=1002,
        added_checks=len(checks),
        added_checks_all_passed=all(checks.values()),
        summary=summary,
        rows=rows,
        checks=checks,
    )

def summarize(rows, checks):
    blocks = {}
    def add(block, gate_name, item, scaled, abs_err, where=""):
        b = blocks.setdefault(block, {})
        g = b.setdefault(gate_name, dict(count=0, passed=0, max_scaled_err=0.0, max_abs_err=0.0, max_scaled_at=""))
        g["count"] += 1
        g["passed"] += int(bool(item))
        if scaled is not None and scaled > g["max_scaled_err"]:
            g["max_scaled_err"] = scaled
            g["max_scaled_at"] = where
        if abs_err is not None and abs_err > g["max_abs_err"]:
            g["max_abs_err"] = abs_err

    for row in rows:
        if row["level"] == 2:
            block = f"level2_eps2^2_s^{row['s_order']}"
            scope = "combined" if row["component"] == "all" and row["sector"] == "all" else "component_or_sector"
            block = block + "_" + scope
        else:
            block = "level1_eps2^2_s^0_" + ("sector_all" if row["sector"] == "all" else "individual_sector")
        where = f"{row['record']}/{row['quantity']}/{row['monomial']}"
        add(block, "exact_orig_eq_tilde", row["gates"]["exact_orig_eq_tilde"], None, None, where)
        for gname, wrapped in row["numeric"].items():
            item = wrapped[row["quantity"]]
            add(block, gname, item["passed"], item["scaled_err"], item["abs_err"], where)
    return dict(
        blocks=blocks,
        row_count=len(rows),
        added_checks=len(checks),
        added_passed=sum(1 for v in checks.values() if v is True),
    )
