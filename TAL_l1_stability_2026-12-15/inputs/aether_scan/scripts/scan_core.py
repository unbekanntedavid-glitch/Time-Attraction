#!/usr/bin/env python3
"""scan_core.py - evaluate the v3 Route 2 spin-precession alpha2-hat (self-consistent aether rotation, 'self' state)
at an arbitrary Einstein-aether point (c1, c2, c3, c4) with the TAL scalar coupling fixed at the v3 value.
It imports the published v3 machinery (DOI 10.5281/zenodo.25229897) read-only from
inputs/v3/route2_full and changes nothing there.
Definitions (identical to v3 r2run.py, 'self' state):
  a = kinematic TAL term (kT = 0 dipole profile, no l = 2 deformation)
  b = change from the Hartle-Thorne l = 2 deformation (TAL + aether densities)
  c = remainder at the same order (coupled profile, aether Lagrangian, scalar (1,1) term)
  total = a + b + c;  aether_only = Route 2 with no TAL anywhere (kT = 0 profile and rotation)
alpha2-hat = 4 [L(0) - L(pi/2)] / (I Omega^2 w^2).
Usage: python3 scan_core.py --check   (reproduces the stored v3 SLy 1.4 'new' row; exit 0 on agreement)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
import numpy as np
V3 = os.environ.get("TAL_V3_DIR", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "v3"))
sys.path.insert(0, os.path.join(V3, "route2_full"))
import r2main as RM
import stab as STAB                      # v3 gaps_2026-12-14/stab.py (on the path through r2main)

class _Restore:
    def __init__(self, f): self.f = f
    def __enter__(self): return self
    def __exit__(self, *exc):
        np.linalg.solve = self.f; return False

def axial_inertia(m, kT):
    """Number of negative eigenvalues of the axial (0,1) aether-rotation stiffness matrix K that r2main.solve_a inverts
    (captured read-only by wrapping numpy.linalg.solve during the call)."""
    cap = {}; orig = np.linalg.solve
    def wrap(A, b):
        cap["K"] = np.array(A); return orig(A, b)
    np.linalg.solve = wrap
    with _Restore(orig):                 # numpy.linalg.solve is restored even if solve_a raises
        m.solve_a(kT, mode="self")
    K = cap["K"]; Ks = 0.5 * (K + K.T); d = np.sqrt(np.abs(np.diag(Ks))); ev = np.linalg.eigvalsh(Ks / d[:, None] / d[None, :])
    asym = float(np.max(np.abs(K - K.T)) / np.max(np.abs(K)))
    # the action is L = 1/2 a K a - b a with the sign convention of r2main (Lagrangian, not energy): count both signs
    return dict(n_pos=int(np.sum(ev > 1e-9)), n_neg=int(np.sum(ev < -1e-9)), n=int(ev.size), asym=asym)

GRID_V3 = dict(nth=20, nph=20, npan=(96, 64))
GRID_FAST = dict(nth=12, nph=12, npan=(64, 48))
# resolution needed for c1 >> c14, c2 (alpha2-hat is then a cancellation of O(c1) pieces; see a_resolution.py, resolution_study.py)
HIGH_RES = dict(grid=dict(nth=12, nph=12, npan=(512, 384)), w1=3200, a_n=(2400, 2400))
MID_RES = dict(grid=dict(nth=12, nph=12, npan=(256, 192)), w1=3200, a_n=(2400, 2400))

class Star:
    def __init__(self, eos, M, grid=GRID_V3, w1=1600, a_n=(300, 300)):
        """w1: nodes of the (1,0) dipole-profile solve (v3 default 1600); a_n: nodes of the (0,1) aether-rotation mesh inside /
        outside the star (v3 default (300, 300)).  Defaults reproduce v3; HIGH_RES below is needed when c1 >> c14, c2."""
        self.m = RM.Model(eos, M, "new", **grid); self.eos, self.M = eos, M; self.w1 = int(w1); self.a_n = tuple(a_n)
        self.zero = (self.m.t, np.zeros_like(self.m.t))

    def _profiles(self):
        m = self.m; m.prof = {}
        if self.w1 != 1600:                       # same construction as r2main.Model.profile, finer W1 mesh
            for kT in (0.0, 1.0):
                tw, f, g = RM.SB.W1(m.st, m.L, m.cpl, kT, self.w1); rw = np.exp(tw)
                m.prof[kT] = (tw, f, g, np.gradient(f, tw) / rw, np.gradient(g, tw) / rw)

    def solve_a(self, kT, mode="self"):
        return self.m.solve_a(kT, mode=mode, n=self.a_n)

    def eval(self, cpl, want_ae_only=True, want_terms=True, want_stab=True):
        m = self.m; t0 = time.time()
        m.cpl = dict(c1=float(cpl["c1"]), c2=float(cpl["c2"]), c3=float(cpl["c3"]), c4=float(cpl["c4"])); self._profiles()
        I = m.I; A = lambda k: 4 * k / I; zero = self.zero
        a_self1 = self.solve_a(1.0)
        phi02, phi11L = m.scalars(a_self1, 1.0)
        base = dict(a=a_self1, phi02=zero)
        out = dict(eos=self.eos, M=self.M, C=m.st.C, I=I, **m.cpl)
        T_tal = A(m.coef(dict(base, ht=0, ae=0, tal=1, kT_prof=1.0))) if want_terms else None
        H_tal = A(m.coef(dict(base, ht=1, ae=0, tal=1, kT_prof=1.0, phi02=phi02)))
        T_ae = A(m.coef(dict(base, ht=0, ae=1, tal=0, kT_prof=1.0))) if want_terms else None
        H_ae = A(m.coef(dict(base, ht=1, ae=1, tal=0, kT_prof=1.0)))
        p11 = A(-phi11L)
        total = H_tal + H_ae + p11
        out.update(H_tal=H_tal, T_tal=T_tal, H_ae=H_ae, T_ae=T_ae, p11=p11, total=total,
                   a_self_R=float(np.interp(math.log(m.st.R), *a_self1)))
        if want_terms:
            a_kin = A(m.coef(dict(base, ht=0, ae=0, tal=1, kT_prof=0.0)))
            b = (H_tal - T_tal) + (H_ae - T_ae)
            out.update(a=a_kin, b=b, c=total - a_kin - b)
        if want_ae_only:
            a_self0 = self.solve_a(0.0)
            out["aether_only"] = A(m.coef(dict(a=a_self0, phi02=zero, ht=1, ae=1, tal=0, kT_prof=0.0)))
        if want_stab:
            st = m.st; L = m.L
            H1 = STAB.hessian(st, L, m.cpl, 1.0, 1200); n1, e1 = STAB.inertia(H1)
            kcrit, nae = STAB.kT_crit(st, L, m.cpl, 1200)
            ax = axial_inertia(m, 1.0)
            out.update(polar_morse_kT1=n1, polar_evmin_kT1=e1, polar_kT_crit=kcrit, polar_morse_ae=nae,
                       axial_n_pos=ax["n_pos"], axial_n_neg=ax["n_neg"], axial_n=ax["n"], axial_asym=ax["asym"])
        out["runtime_s"] = time.time() - t0
        return out

def cpl_from(c1, c14, c2, c13=0.0):
    c3 = c13 - c1; c4 = c14 - c1
    return dict(c1=c1, c2=c2, c3=c3, c4=c4)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.check:
        ref = [q for q in json.load(open(os.path.join(V3, "route2_full", "r2full.json")))["rows"] if q["eos"] == "SLy" and q["M"] == 1.4 and q["bench"] == "new"][0]
        s = Star("SLy", 1.4); o = s.eval(dict(c1=5e-6, c2=4e-6, c3=-5e-6, c4=-4.9995e-6))
        dev = {k: abs(o[k] / ref["self"][k] - 1) for k in ("a", "b", "c", "total")}
        dev["aether_only"] = abs(o["aether_only"] / ref["aether_only_total"] - 1)
        ok = max(dev[k] for k in ("a", "b", "c", "total")) < 1e-6 and dev["aether_only"] < 1e-4   # v3 r2run recomputed the kT = 0 profile once more for aether_only (2.9e-6 relative)
        print("scan_core check", "PASS" if ok else "FAIL", json.dumps(dev), "runtime %.1f s" % o["runtime_s"]); sys.exit(0 if ok else 1)
