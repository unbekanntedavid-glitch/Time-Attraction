#!/usr/bin/env python3
"""observable.py - torque and precession rate from an orientation-dependent body Lagrangian (symbolic, sympy).
Steps (all asserted):
 1. Body Lagrangian at fixed spin rate: L(Omega, s) = I Omega^2 / 2 + dL,  dL = -K Omega^2 (w.s)^2 (w in units of c, s unit spin axis).
 2. Energy at fixed angular momentum J: E = Omega J - L with J = dL/dOmega. To first order in K, dE|_J = -dL|_Omega
    (checked by solving J = dL/dOmega for Omega and expanding).
 3. Spin equation of motion from the Poisson brackets {S_i, S_j} = eps_ijk S_k: dS/dt = (dE/dS) x S with E(S) = S^2/(2I) + (K/I^2)(w.S)^2.
    Result: dS/dt = Omega_p x S with Omega_p = (2 K Omega / I) (w.s) w, i.e. precession about w at |Omega_p| = (2K/I) Omega w^2 cos(psi).
 4. Shao et al. 2013 (arXiv:1307.2552) eq. (5): Omega_prec = -(alpha2hat/2) (2 pi/P) (w/c)^2 cos(psi), along w.
    Matching gives alpha2hat = -4K/I = 4 [L(psi=0) - L(psi=pi/2)] / (I Omega^2 w^2), the expression used by v3 and by ind_route2.py.
    The bound |alpha2hat| < 1.6e-9 constrains the magnitude, so the overall sign convention of Omega_prec does not affect the verdict.
 5. Weak-field reference: uniform aether through a rigidly rotating Newtonian body with matter coupled to g + 2 phi u u gives
    dL = int phi rho (w.v)^2 dV -> K = int phi rho r^2/3 dV and alpha2hat = -2 <phi>_I (I-weighted), the limit quoted in v3 Section 13.
Usage: python3 observable.py [--check]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import sys, json, os
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "results", "observable.json")
def run():
    I, K, Om, J, w, psi = sp.symbols("I K Omega J w psi", positive=True); a2 = sp.Symbol("alpha2hat", real=True)
    res = {}
    # step 2: energy at fixed J
    c2 = sp.cos(psi) ** 2
    L = I * Om ** 2 / 2 - K * Om ** 2 * w ** 2 * c2
    Jexpr = sp.diff(L, Om); Om_J = sp.solve(sp.Eq(J, Jexpr), Om)[0]
    E = sp.simplify((Om * J - L).subs(Om, Om_J))
    E1 = sp.series(E, K, 0, 2).removeO()
    dE = sp.simplify(E1 - E1.subs(K, 0)); dL_atJ = (-K * Om ** 2 * w ** 2 * c2).subs(Om, J / I)
    res["step2_dE_equals_minus_dL"] = bool(sp.simplify(dE + dL_atJ) == 0)
    # step 3: Poisson-bracket spin dynamics
    S = sp.Matrix(sp.symbols("S1 S2 S3", real=True)); wv = sp.Matrix(sp.symbols("w1 w2 w3", real=True))
    Eh = (S.dot(S)) / (2 * I) + (K / I ** 2) * (wv.dot(S)) ** 2
    grad = sp.Matrix([sp.diff(Eh, x) for x in S])
    dS = grad.cross(S)
    Omp = (2 * K / I ** 2) * wv.dot(S) * wv
    res["step3_precession_vector"] = bool(sp.simplify(dS - Omp.cross(S)) == sp.zeros(3, 1))
    # magnitude: |Omega_p| = (2K/I) Omega w^2 cos psi with S = I Omega s
    # step 4: match Shao eq. (5) magnitude (2 pi / P = Omega)
    sol = sp.solve(sp.Eq(2 * K / I, -a2 / 2), a2)
    res["step4_alpha2hat"] = str(sol[0])
    res["step4_matches_minus4K_over_I"] = bool(sp.simplify(sol[0] + 4 * K / I) == 0)
    L0 = L.subs(psi, 0); L90 = L.subs(psi, sp.pi / 2)
    res["step4_L_difference_form"] = bool(sp.simplify(4 * (L0 - L90) / (I * Om ** 2 * w ** 2) - sol[0]) == 0)
    # step 5: weak-field uniform aether: gamma_rel^2 at w^2 Omega^2 for v = Omega s x x averaged over directions of x
    th, ph = sp.symbols("theta phi", real=True); r = sp.Symbol("r", positive=True)
    n = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
    s_ = sp.Matrix([0, 0, 1]); wvec = w * sp.Matrix([sp.sin(psi), 0, sp.cos(psi)])
    v = Om * s_.cross(r * n)
    avg = sp.simplify(sp.integrate(sp.integrate((wvec.dot(v)) ** 2 * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)) / (4 * sp.pi))
    res["step5_angle_average_(w.v)^2"] = str(avg)
    res["step5_average_equals_r2Om2w2sin2psi_over_3"] = bool(sp.simplify(avg - (r ** 2 * Om ** 2 * w ** 2 / 3) * sp.sin(psi) ** 2) == 0)
    return res
if __name__ == "__main__":
    res = run(); json.dump(res, open(OUT, "w"), indent=1)
    for k, v in res.items(): print(k, v)
    if "--check" in sys.argv:
        ok = all(v for k, v in res.items() if isinstance(v, bool))
        print("observable check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
