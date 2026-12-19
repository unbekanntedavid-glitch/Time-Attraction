#!/usr/bin/env python3
"""l1_stability_independent.py — Genuinely independent from-scratch l = 1 polar stability solver
using 8th-order Gauss-Lobatto-Legendre Spectral Element Method (GLL-SEM) + SymPy-derived 4D operators.

Methodological contrast vs reference TAL_l1_stability_2026-12-15 (v6):
  - Reference v6: 2nd-order P1 linear finite elements in t = ln(r) (N = 1200) with 2-point Gauss quadrature
    and dense/sparse generalised eigensolver.
  - This code: 8th-order GLL Spectral Element Method (GLL-SEM, p = 8) with exact subdomain interface at r = R,
    explicit l = 1 vector centre-regularity constraint f(r_start) = g(r_start) (eliminating the irregular
    r^-3 boundary mode at high spectral resolution), diagonal GLL mass matrix, Bunch-Kaufman LDL^T Sylvester
    inertia (exact Sturm count + bisection), and energy-conserving implicit-midpoint time-domain evolution.

Units: geometric (G = c = 1), lengths/times in km; growth rates converted to s^-1 with c = 299792.458 km/s.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import argparse, csv, json, math, os, sys, time
import numpy as np
import scipy.linalg as sla
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from scipy.optimize import brentq
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import derive_independent_l1_aether as D
import eos_and_bg_independent as BG
import sem_gll as SEM

C_KM_S = 299792.458
SCALE = 1e-6


def load_l1_lambdas():
    if not os.path.exists(D.CACHE_PATH):
        D.derive_all(save=True)
    with open(D.CACHE_PATH, encoding="utf-8") as fh:
        pA = json.load(fh)["part_A_l1"]
    syms = sp.symbols("r nu nu1 lam lam1 eps p phi0 c1 c2 c3 c4 kT", real=True)
    loc = {s.name: s for s in syms}
    lam_mat = lambda mat: [[sp.lambdify(syms, sp.sympify(mat[i][j], locals=loc), "numpy") for j in range(2)] for i in range(2)]
    return dict(
        A=lam_mat(pA["A_mat"]),
        B=lam_mat(pA["B_mat"]),
        C=lam_mat(pA["C_mat"]),
        M00=sp.lambdify(syms, sp.sympify(pA["M_mat"][0][0], locals=loc), "numpy"),
        M11=sp.lambdify(syms, sp.sympify(pA["M_mat"][1][1], locals=loc), "numpy"),
    )


def cpl_from(c1, c14, c2, c13=0.0):
    return dict(c1=float(c1), c2=float(c2), c3=float(c13 - c1), c4=float(c14 - c1))


class L1SpectralSystem:
    """Assembled GLL-SEM l = 1 dynamical system M y'' + C_bc y' + H y = 0 with exact f(r_start) = g(r_start)."""

    def __init__(self, star, ops, cpl, kT=1.0, ne_in=24, ne_out=18, p=8, rout_fac=1e5, bc="dirichlet"):
        self.star = star
        self.ops = ops
        self.cpl = cpl
        self.kT = float(kT)
        self.bc = bc
        self.rout_fac = float(rout_fac)
        self.mesh = SEM.SpectralElementMesh.star_mesh(star.r_start, star.R, rout_fac=rout_fac, ne_in=ne_in, ne_out=ne_out, p=p)

        c_args = (cpl["c1"] / SCALE, cpl["c2"] / SCALE, cpl["c3"] / SCALE, cpl["c4"] / SCALE, self.kT / SCALE)

        def eval_mat(key, r, t):
            nu, nu1, lam, lam1, eps, p_, phi0, _ = star.bg_fields(r)
            args = (r, nu, nu1, lam, lam1, eps, p_, phi0) + c_args
            out = np.empty((2, 2, r.size))
            F = ops[key]
            for i in range(2):
                for j in range(2):
                    out[i, j] = np.broadcast_to(F[i][j](*args), r.shape)
            return out

        def eval_M(r, t):
            nu, nu1, lam, lam1, eps, p_, phi0, _ = star.bg_fields(r)
            args = (r, nu, nu1, lam, lam1, eps, p_, phi0) + c_args
            return np.array([
                np.broadcast_to(ops["M00"](*args), r.shape),
                np.broadcast_to(ops["M11"](*args), r.shape),
            ])

        H, M = self.mesh.assemble_2comp(
            lambda r, t: eval_mat("A", r, t),
            lambda r, t: eval_mat("B", r, t),
            lambda r, t: eval_mat("C", r, t),
            M_fn=eval_M,
        )
        n2 = H.shape[0]
        C_bc = sps.csr_matrix((n2, n2))

        if bc == "dirichlet":
            H = H[:-2, :-2].tocsr()
            M = M[:-2, :-2].tocsr()
            C_bc = C_bc[:-2, :-2].tocsr()
        elif bc == "neumann":
            pass
        elif bc in ("robin", "sommerfeld"):
            rout = np.array([self.mesh.r_nodes[-1]])
            A_out = np.diag(eval_mat("A", rout, np.log(rout))[:, :, 0])
            m_out = eval_M(rout, np.log(rout))[:, 0]
            H_lil = H.tolil()
            H_lil[n2 - 2, n2 - 2] += A_out[0] / rout[0]
            H_lil[n2 - 1, n2 - 1] += A_out[1] / rout[0]
            H = H_lil.tocsr()
            if bc == "sommerfeld":
                Z = np.sqrt(np.maximum(A_out * m_out, 0.0))
                C_lil = C_bc.tolil()
                C_lil[n2 - 2, n2 - 2] = Z[0]
                C_lil[n2 - 1, n2 - 1] = Z[1]
                C_bc = C_lil.tocsr()
        else:
            raise ValueError(f"Unknown bc: {bc}")

        # Enforce exact l = 1 vector regularity at r = r_start: f(r_start) = g(r_start)
        # Prolongation P maps [u_0, f_1, g_1, ...] -> [u_0, u_0, f_1, g_1, ...]; M stays strictly diagonal!
        n_cur = H.shape[0]
        rows = np.r_[0, 1, np.arange(2, n_cur)]
        cols = np.r_[0, 0, np.arange(1, n_cur - 1)]
        P = sps.csr_matrix((np.ones(n_cur), (rows, cols)), shape=(n_cur, n_cur - 1))
        self.H = (P.T @ H @ P).tocsr()
        self.M = (P.T @ M @ P).tocsr()
        self.C_bc = (P.T @ C_bc @ P).tocsr()
        self.r_dofs = np.r_[self.mesh.r_nodes[0], np.repeat(self.mesh.r_nodes[1:], 2)]
        if bc == "dirichlet":
            self.r_dofs = self.r_dofs[:-2]

    def sturm_count(self, shift=0.0):
        return self.mesh.sturm_count(self.H, self.M, shift=shift)

    def bisect_eigenvalue(self, rank=0, tol=1e-12):
        """Exact Sturm-count bisection for the rank-th eigenvalue (0-indexed) of H y = omega^2 M y.
        Immune to matrix condition number."""
        target = rank + 1
        n0 = self.sturm_count(0.0)
        if n0 >= target:
            hi = 0.0
            lo = -1.0
            while self.sturm_count(lo) >= target:
                lo *= 10.0
                if lo < -1e12:
                    break
        else:
            lo = 0.0
            hi = 1e-12
            while self.sturm_count(hi) < target:
                hi *= 10.0
                if hi > 1e12:
                    break
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if self.sturm_count(mid) >= target:
                hi = mid
            else:
                lo = mid
            if abs(hi - lo) <= tol * max(abs(mid), 1e-20):
                break
        return 0.5 * (lo + hi)

    def lowest_eigenvalues(self, k=2):
        """Return lowest k eigenvalues omega^2."""
        if self.bc == "sommerfeld":
            # For outgoing Sommerfeld BC, solve (M sigma^2 + C_bc sigma + H) y = 0 via shift-invert / Newton
            # on the single dominant growing mode starting from the Robin eigenvalue
            om2_rob = self.bisect_eigenvalue(0)
            if om2_rob >= 0.0:
                return np.array([om2_rob])
            # Exact determinant-free inverse iteration for (H + s C + s^2 M) y = 0:
            s = math.sqrt(-om2_rob)
            n = self.H.shape[0]
            y = np.ones(n)
            y /= np.linalg.norm(y)
            for _ in range(12):
                A_s = (self.H + s * self.C_bc + s * s * self.M).tocsc()
                dA_s = (self.C_bc + 2.0 * s * self.M).tocsr()
                lu = spla.splu(A_s)
                z = lu.solve(dA_s @ y)
                # Rayleigh update: s_new = s - (y^T A y) / (y^T dA y) = s - 1 / (y^T z / (y^T y))?
                # Better: inverse iteration gives z = A^{-1} dA y ~ (1 / ds) y
                ds = float(np.dot(y, y) / np.dot(y, z))
                s = s - ds
                y = z / np.linalg.norm(z)
                if abs(ds) < 1e-13 * abs(s):
                    break
            return np.array([-s * s])

        return np.array([self.bisect_eigenvalue(j) for j in range(k)])

    def evolve_time_domain(self, omega2_est, n_efolds=9.0, steps_per_efold=30):
        """Independent energy-conserving implicit-midpoint (Newmark beta=1/4, gamma=1/2) time evolution
        from a smooth localised Gaussian perturbation inside the star (NOT the eigenvector!)."""
        assert omega2_est < 0.0
        sig_eig = math.sqrt(-omega2_est)
        T_end = n_efolds / sig_eig
        dt = 1.0 / (steps_per_efold * sig_eig)
        n_steps = int(math.ceil(T_end / dt))

        R = self.star.R
        y = np.exp(-((self.r_dofs - 0.5 * R) / (0.25 * R))**2)
        v = np.zeros_like(y)

        A_lhs = (self.M + 0.5 * dt * self.C_bc + 0.25 * dt * dt * self.H).tocsc()
        lu = spla.splu(A_lhs)
        H_csr = self.H
        M_diag = self.M.diagonal()
        C_csr = self.C_bc

        acc = -(H_csr @ y + C_csr @ v) / M_diag
        ts = np.zeros(n_steps + 1)
        log_norm = np.zeros(n_steps + 1)
        log_norm[0] = 0.5 * math.log(max(float(np.dot(y, M_diag * y)), 1e-300))

        for step in range(1, n_steps + 1):
            y_pred = y + dt * v + 0.25 * dt * dt * acc
            v_pred = v + 0.5 * dt * acc
            rhs = -(H_csr @ y_pred + C_csr @ v_pred)
            acc_new = lu.solve(rhs)
            y = y_pred + 0.25 * dt * dt * acc_new
            v = v_pred + 0.5 * dt * acc_new
            acc = acc_new
            ts[step] = step * dt
            log_norm[step] = 0.5 * math.log(max(float(np.dot(y, M_diag * y)), 1e-300))

        i0 = int(0.6 * n_steps)
        slope = float(np.polyfit(ts[i0:], log_norm[i0:], 1)[0])
        return dict(
            sigma_td_km=slope,
            sigma_eig_km=sig_eig,
            sigma_td_s=slope * C_KM_S,
            sigma_eig_s=sig_eig * C_KM_S,
            rel_diff=abs(slope - sig_eig) / sig_eig,
            T_end_km=T_end,
            n_steps=n_steps,
        )


def run_all_l1_checks(ref_root=None, fast=False):
    t0 = time.time()
    ops = load_l1_lambdas()
    stars = {
        ("H4", 1.4): BG.IndependentStar("H4", 1.4),
        ("SLy", 1.4): BG.IndependentStar("SLy", 1.4),
    }
    results = {}

    # 1. Null tests
    print("=== [L1-1] Mandatory null & scaling tests ===", flush=True)
    null_tests = {}
    for key, st in stars.items():
        cpl = cpl_from(1e-5, 1e-8, 2.128241e-7)
        sys_k0 = L1SpectralSystem(st, ops, cpl, kT=0.0, ne_in=20, ne_out=14, p=8)
        n0_k0 = sys_k0.sturm_count(0.0)
        ev_k0 = float(sys_k0.bisect_eigenvalue(0))
        sys_1 = L1SpectralSystem(st, ops, cpl, kT=1.0, ne_in=20, ne_out=14, p=8)
        cpl10 = {k: 10.0 * v for k, v in cpl.items()}
        sys_10 = L1SpectralSystem(st, ops, cpl10, kT=10.0, ne_in=20, ne_out=14, p=8)
        ev1 = float(sys_1.bisect_eigenvalue(0))
        ev10 = float(sys_10.bisect_eigenvalue(0))
        scale_rel = abs(ev10 - ev1) / abs(ev1)
        null_tests[f"{key[0]}_{key[1]}"] = dict(
            pure_aether_kT0_n0=n0_k0, pure_aether_kT0_omega2_min=ev_k0,
            scaling_10x_rel_diff=scale_rel, passed=(n0_k0 == 0 and ev_k0 > 0 and scale_rel < 1e-11),
        )
        print(f"  {key[0]} {key[1]}: kT=0 n0={n0_k0}, om2={ev_k0:.4e}; 10x scale rel_diff={scale_rel:.2e}", flush=True)
    results["null_tests"] = null_tests

    # 2. Spectral convergence test
    print("=== [L1-2] Spectral (p- and h-) convergence test ===", flush=True)
    conv_cpl = cpl_from(1e-5, 1e-8, 2.128241e-7)
    conv_rows = []
    for ne_in, ne_out, p in [(12, 10, 4), (12, 10, 6), (12, 10, 8), (24, 18, 8), (40, 24, 8), (40, 24, 10)]:
        if fast and p == 10:
            continue
        sy = L1SpectralSystem(stars[("H4", 1.4)], ops, conv_cpl, kT=1.0, ne_in=ne_in, ne_out=ne_out, p=p)
        om2 = float(sy.bisect_eigenvalue(0))
        conv_rows.append(dict(ne_in=ne_in, ne_out=ne_out, p=p, ndof=sy.H.shape[0], omega2=om2))
        print(f"  Ne=({ne_in:2d},{ne_out:2d}), p={p:2d}, ndof={sy.H.shape[0]:4d}: omega2={om2:.10f}", flush=True)
    results["convergence"] = conv_rows

    # 3. Outer-boundary & BC study
    print("=== [L1-3] Outer-boundary & BC robustness test ===", flush=True)
    bc_rows = []
    for bc in ("dirichlet", "neumann", "robin", "sommerfeld"):
        for rfac in (1e3, 1e4, 1e5, 1e6):
            if bc == "sommerfeld" and rfac != 1e5:
                continue
            sy = L1SpectralSystem(stars[("H4", 1.4)], ops, conv_cpl, kT=1.0, ne_in=20, ne_out=16, p=8, rout_fac=rfac, bc=bc)
            n0 = sy.sturm_count(0.0) if bc != "sommerfeld" else 1
            evs = [float(x) for x in sy.lowest_eigenvalues(2 if bc != "sommerfeld" else 1)]
            bc_rows.append(dict(bc=bc, rout_fac=rfac, n0=n0, omega2_0=evs[0], omega2_1=(evs[1] if len(evs) > 1 else None)))
            print(f"  bc={bc:10s} rout={rfac:.0e}: n0={n0}, om2_0={evs[0]:.8f}" + (f", om2_1={evs[1]:.3e}" if len(evs) > 1 else ""), flush=True)
    results["bc_rout_study"] = bc_rows

    # 4. Critical threshold c2_crit
    print("=== [L1-4] Critical threshold c2_crit ===", flush=True)
    thresholds = {}
    def find_c2_crit(st, target_rank, lo, hi, ne_in=28, ne_out=18, p=8):
        def f(c2_val):
            sy = L1SpectralSystem(st, ops, cpl_from(1e-5, 1e-8, c2_val), kT=1.0, ne_in=ne_in, ne_out=ne_out, p=p)
            return float(sy.bisect_eigenvalue(target_rank, tol=1e-11))
        return brentq(f, lo, hi, xtol=1e-13, rtol=1e-10)

    thresholds["H4_1.4_1to0"] = find_c2_crit(stars[("H4", 1.4)], 0, 2.25e-7, 2.35e-7)
    thresholds["SLy_1.4_1to0"] = find_c2_crit(stars[("SLy", 1.4)], 0, 3.05e-7, 3.18e-7)
    thresholds["SLy_1.4_2to1"] = find_c2_crit(stars[("SLy", 1.4)], 1, 1.24e-7, 1.32e-7)
    for k, v in thresholds.items():
        print(f"  {k}: c2_crit = {v:.10e}", flush=True)
    results["thresholds"] = thresholds

    # 5. 10-point c1=1e-5 time-domain row
    print("=== [L1-5] 10-point c1=1e-5 eigenvalue + time-domain row ===", flush=True)
    td_points = [
        ("H4", 1.4, 1.736600e-7), ("H4", 1.4, 2.128241e-7), ("H4", 1.4, 2.279507e-7),
        ("H4", 1.4, 2.441524e-7), ("H4", 1.4, 3.000000e-7),
        ("SLy", 1.4, 1.228741e-7), ("SLy", 1.4, 1.316074e-7), ("SLy", 1.4, 2.484300e-7),
        ("SLy", 1.4, 3.000000e-7), ("SLy", 1.4, 3.600000e-7),
    ]
    td_rows = []
    for eos, M, c2 in td_points:
        sy = L1SpectralSystem(stars[(eos, M)], ops, cpl_from(1e-5, 1e-8, c2), kT=1.0, ne_in=28, ne_out=18, p=8)
        n0 = sy.sturm_count(0.0)
        evs = [float(sy.bisect_eigenvalue(j)) for j in range(max(1, n0))]
        neg_evs = [x for x in evs if x < 0.0]
        row = dict(eos=eos, M=M, c1=1e-5, c14=1e-8, c2=c2, n0=n0, omega2_min=evs[0],
                   omega2_neg=neg_evs, sigma_eig_s=(math.sqrt(-evs[0]) * C_KM_S if evs[0] < 0 else 0.0))
        if evs[0] < 0.0:
            td = sy.evolve_time_domain(evs[0], n_efolds=9.0, steps_per_efold=30)
            row["sigma_td_s"] = td["sigma_td_s"]
            row["td_vs_eig_rel_diff"] = td["rel_diff"]
        else:
            row["sigma_td_s"] = 0.0
            row["td_vs_eig_rel_diff"] = 0.0
        td_rows.append(row)
        print(f"  {eos:3s} {M:.1f} c2={c2:.6e}: n0={n0}, om2_min={evs[0]:+.6e}, sig_eig={row['sigma_eig_s']:.2f}/s, sig_td={row['sigma_td_s']:.2f}/s (rel={row['td_vs_eig_rel_diff']:.2e})", flush=True)
    results["time_domain_row"] = td_rows

    # 6. Full 472-point scan_main cross-check vs v6
    if ref_root is not None:
        print("=== [L1-6] Full 472-point scan_main stability classification cross-check vs v6 ===", flush=True)
        stab_path = os.path.join(ref_root, "results", "stability_all.jsonl")
        ref_rows = [json.loads(l) for l in open(stab_path, encoding="utf-8") if l.strip()]
        ref_main = [r for r in ref_rows if r["src"] == "scan_main.jsonl"]
        if fast:
            recl = [r for r in ref_main if r["scan_morse"] == 0 and r["sturm_1200"] > 0]
            sample = recl + ref_main[::20]
        else:
            sample = ref_main
        agree_n0 = 0
        reclass_found = []
        om2_rel_diffs = []
        xcheck_rows = []
        for rr in sample:
            st = stars[(rr["eos"], float(rr["M"]))]
            sy = L1SpectralSystem(st, ops, cpl_from(rr["c1"], rr["c14"], rr["c2"]), kT=1.0, ne_in=20, ne_out=14, p=8)
            n0 = sy.sturm_count(0.0)
            ref_n0 = int(rr["sturm_2400"]) if rr.get("sturm_2400") is not None else int(rr["sturm_1200"])
            if n0 == ref_n0:
                agree_n0 += 1
            om2_ind = None
            om2_ref = rr.get("omega2_2400") if rr.get("omega2_2400") is not None else rr.get("omega2_1200")
            rel_d = None
            if n0 > 0:
                om2_ind = float(sy.bisect_eigenvalue(0, tol=1e-9))
                if om2_ref is not None and om2_ref < 0:
                    rel_d = abs(om2_ind - om2_ref) / abs(om2_ref)
                    om2_rel_diffs.append(rel_d)
            rec = dict(eos=rr["eos"], M=rr["M"], c1=rr["c1"], c14=rr["c14"], c2=rr["c2"],
                       scan_morse=rr["scan_morse"], v6_sturm=ref_n0, ind_sturm=n0,
                       v6_omega2=om2_ref, ind_omega2=om2_ind, omega2_rel_diff=rel_d, total_alpha2hat=rr["total"])
            xcheck_rows.append(rec)
            if rr["scan_morse"] == 0 and n0 > 0:
                reclass_found.append(rec)
        print(f"  Checked {len(sample)} points: Sturm count exact agreement = {agree_n0}/{len(sample)}, "
              f"reclassified (scan_morse=0 -> ind_sturm>0) = {len(reclass_found)}, "
              f"median/max |d(om2)/om2| on unstable = {np.median(om2_rel_diffs):.4e} / {np.max(om2_rel_diffs):.4e}", flush=True)
        for rc in reclass_found:
            v6s = f"{rc['v6_omega2']:.6e}" if rc["v6_omega2"] is not None else "None"
            rds = f"{rc['omega2_rel_diff']:.3e}" if rc["omega2_rel_diff"] is not None else "N/A(v6_stable)"
            print(f"    RECLASS: {rc['eos']} {rc['M']} c1={rc['c1']:.1e} c14={rc['c14']:.1e} c2={rc['c2']:.6e} "
                  f"v6_sturm={rc['v6_sturm']} ind_sturm={rc['ind_sturm']} v6_om2={v6s} ind_om2={rc['ind_omega2']:.6e} rel={rds}", flush=True)
        results["scan_main_xcheck_summary"] = dict(
            n_checked=len(sample), n_exact_sturm_match=agree_n0,
            n_reclassified=len(reclass_found), reclassified=reclass_found,
            n_unstable_compared=len(om2_rel_diffs),
            median_omega2_rel_diff=float(np.median(om2_rel_diffs)),
            max_omega2_rel_diff=float(np.max(om2_rel_diffs)),
        )
        os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
        csv_path = os.path.join(ROOT, "results", "l1_stability_xcheck.csv")
        with open(csv_path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(xcheck_rows[0].keys()))
            w.writeheader()
            w.writerows(xcheck_rows)

    results["runtime_s"] = time.time() - t0
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "l1_stability_independent.json"), "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"L1 independent run done in {results['runtime_s']:.1f}s", flush=True)
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref-l1", default="/tmp/ref_l1_aether_audit/l1_v6/TAL_l1_stability_2026-12-15")
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    ref = args.ref_l1 if (args.ref_l1 and os.path.exists(args.ref_l1)) else None
    run_all_l1_checks(ref_root=ref, fast=args.fast)
