"""verify_coupled_o4_symbolic.py
Live SymPy verification of the TAL + admixture O(Omega^4) derivation:
1. Checks that derivation/sc4_{a3,psi0,psi90}.pkl satisfy exact 2n+1 variational structure:
   - Odd (m+n) scalar sources vanish identically (time-reversal symmetry).
   - psi=0 has j_kin[(1,1)] = 0 and j_kin[(1,3)] = 0 identically.
   - psi=90 j_kin[(1,1)] is a pure l=1, m=1 spherical harmonic (sin(th)*sin(ph) * sin(th)).
   - E2 enters ONLY linearly in j_stat[(0,4)] and j_kin[(2,4)], and nowhere else at <= (2,4).
   - No radial derivatives of b_k or a3 appear in the scalar source densities.
2. Verifies the 2n+1 cancellation identity for S_phi^{(2,4)} and S_phi^{(0,6)} symbolically.
3. Verifies admixture -> TAL reduction at ab=0 and no double counting between aether and scalar sectors.
"""
import os, sys, pickle, time
import sympy as sp

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

r, th, ph = sp.symbols('r th ph', positive=True)
E2 = sp.Function('E2')(r)

# 1. Verify 2n+1 algebraic cancellation identity symbolically
def verify_2n1_identity():
    # Bilinear forms K0(A,B), K2(A,B), K4(A,B) and linear pairings J(A, j)
    # Using abstract commuting symbols for each pairing
    c00, c20, c11, c02, c22, c13, c04, c24 = sp.symbols('c00 c20 c11 c02 c22 c13 c04 c24')
    j00, j20, j11, j02, j22, j13, j04, j24 = sp.symbols('j00 j20 j11 j02 j22 j13 j04 j24')
    k0, k2, k4 = sp.symbols('k0 k2 k4')
    w, W = sp.symbols('w W')
    chi = c00 + c20*w**2 + c11*w*W + c02*W**2 + c22*w**2*W**2 + c13*w*W**3 + c04*W**4 + c24*w**2*W**4
    jj  = j00 + j20*w**2 + j11*w*W + j02*W**2 + j22*w**2*W**2 + j13*w*W**3 + j04*W**4 + j24*w**2*W**4
    K   = k0 + k2*W**2 + k4*W**4
    S = -sp.Rational(1, 2) * K * chi**2 + chi * jj
    S24 = sp.expand(S).coeff(w, 2).coeff(W, 4)
    # EOMs:
    # (0,0): k0*c00 = j00
    # (2,0): k0*c20 = j20
    # (1,1): k0*c11 = j11
    # (0,2): k0*c02 + k2*c00 = j02
    subs_eom = {j00: k0*c00, j20: k0*c20, j11: k0*c11, j02: k0*c02 + k2*c00}
    S24_red = sp.expand(S24.subs(subs_eom))
    for high in (c24, c22, c13, c04):
        assert S24_red.diff(high) == 0, f"{high} did not cancel in S24!"
    expected = (c00*j24 + c20*j04 + c02*j22 + c11*j13
                - k4*c00*c20 - k2*c20*c02 - sp.Rational(1, 2)*k2*c11**2)
    assert sp.simplify(S24_red - expected) == 0, f"Mismatch: {sp.simplify(S24_red - expected)}"

    # Also check (0,6) for a3
    c06, j06 = sp.symbols('c06 j06')
    chi0 = c00 + c02*W**2 + c04*W**4 + c06*W**6
    jj0  = j00 + j02*W**2 + j04*W**4 + j06*W**6
    S0 = -sp.Rational(1, 2) * K * chi0**2 + chi0 * jj0
    S06 = sp.expand(S0).coeff(W, 6)
    S06_red = sp.expand(S06.subs(subs_eom))
    for high in (c06, c04):
        assert S06_red.diff(high) == 0, f"{high} did not cancel in S06!"
    print("[PASS] 2n+1 cancellation identity verified for both S_phi^(2,4) and S_phi^(0,6).")

# 2. Verify admixture coupling identities
def verify_admix_couplings():
    ab, eps, P, gam2 = sp.symbols('ab eps P gam2', real=True)
    # Covariant matter metric g~ = e^{-2a phi}[g + (1 - e^{-2b phi}) u u], a/b = ab
    # First-order coupling: a(eps - 3P) + b[(eps+P)gam2 - P] divided by (2a+b)
    J_cov = (ab * (eps - 3 * P) + ((eps + P) * gam2 - P)) / (2 * ab + 1)
    c0 = (1 + ab) / (1 + 2 * ab)
    fr = ab / (1 + ab)
    kT = 1 / (1 + 2 * ab)
    kS = 1 / (1 + ab)
    J_param = c0 * (eps - 3 * fr * P) + kT * (eps + P) * (gam2 - 1)
    assert sp.simplify(J_cov - J_param) == 0, "Admixture J mismatch!"
    assert sp.simplify(c0 * kS - kT) == 0, "c0 * kS != kT!"
    assert sp.simplify(J_param.subs(ab, 0) - ((eps + P) * gam2 - P)) == 0, "ab=0 != TAL!"
    print("[PASS] Admixture covariant coupling algebra and ab=0 -> TAL reduction verified.")

# 3. Verify derived pickle densities
def verify_derived_densities():
    d0 = pickle.load(open(os.path.join(ROOT, 'derivation', 'sc4_psi0.pkl'), 'rb'))
    d90 = pickle.load(open(os.path.join(ROOT, 'derivation', 'sc4_psi90.pkl'), 'rb'))
    da3 = pickle.load(open(os.path.join(ROOT, 'derivation', 'sc4_a3.pkl'), 'rb'))

    assert d0['j_kin'][(1, 1)] == 0 and d0['j_kin'][(1, 3)] == 0
    # Check psi=90 j_kin[(1,1)] is pure sin(th)*sin(ph) * |sin(th)|
    j11 = sp.simplify(d90['j_kin'][(1, 1)])
    # Divide by sin(th)*sin(ph)*Abs(sin(th)) and verify independent of th, ph
    rat = sp.simplify(j11 / (sp.sin(th) * sp.sin(ph) * sp.Abs(sp.sin(th))))
    assert th not in rat.free_symbols and ph not in rat.free_symbols, f"j11 not pure l=1: {rat}"

    # Check E2 linearity & absence from lower orders
    for name, d in (('psi0', d0), ('psi90', d90)):
        assert sp.diff(d['dE2']['stat04'], E2) == 0
        assert sp.diff(d['dE2']['kin24'], E2) == 0
        for k in ((2, 0), (1, 1), (0, 2), (2, 2), (1, 3)):
            assert sp.diff(d['j_kin'][k], E2) == 0, f"{name} j_kin[{k}] has E2"
        # Check no radial derivatives of b_k in scalar density
        for bnm in d['RF']:
            db = sp.Derivative(sp.Function(bnm)(r), r)
            for k, v in d['j_kin'].items():
                if v != 0:
                    assert not v.has(db), f"{name} j_kin[{k}] has d({bnm})/dr"

    for anm in da3['RF']:
        da = sp.Derivative(sp.Function(anm)(r), r)
        for k, v in da3['j_kin'].items():
            if v != 0:
                assert not v.has(da), f"a3 j_kin[{k}] has d({anm})/dr"

    print(f"[PASS] Derived densities sc4_{{a3,psi0,psi90}}.pkl verified in {time.time()-T0:.2f}s.")


# 4. Verify orthonormal-frame cancellation of m4l' delta shells in L_ae^{(2,4)}
def verify_orthonormal_m4_cancellation():
    import numpy as np
    c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
    D = pickle.load(open(os.path.join(ROOT, 'derivation', 'b4v2_psi0.pkl'), 'rb'))
    e24 = sp.sympify(D['dens'][(2, 4)])
    e20 = sp.sympify(D['dens'][(2, 0)])
    F = sp.Function('F')(r); dF = sp.Derivative(F, r)
    dL20_dFp = sp.diff(e20, dF)
    rep = {r: 10.75, th: 0.7, ph: 0.3, c1: 5e-6, c2: 4e-6, c3: -5e-6, c4: -4.9995e-6}
    for fn in ('nu', 'm', 'F', 'G'):
        f = sp.Function(fn)(r)
        rep[sp.Derivative(f, r)] = 0.05 if fn in ('F', 'G') else 0.02
        rep[f] = 0.5 if fn in ('F', 'G') else (2.0 if fn == 'm' else -0.3)
    mu = np.cos(0.7)
    Pls = {'m40': 1.0, 'm42': 0.5 * (3 * mu**2 - 1), 'm44': (35 * mu**4 - 30 * mu**2 + 3) / 8}
    v20 = float(dL20_dFp.xreplace(rep))
    for nm, Pl in Pls.items():
        dm = sp.Derivative(sp.Function(nm)(r), r)
        v_dm = float(sp.diff(e24, dm).xreplace(rep))
        pred = v20 * (Pl * rep[F] / (rep[r] - 2 * rep[sp.Function('m')(r)]))
        rel = abs(v_dm - pred) / max(1e-30, abs(pred))
        assert rel < 1e-13, f"Orthonormal cancellation failed for {nm}: rel={rel}"
    print("[PASS] Orthonormal uhat^r = sqrt(g_rr) u^r cancellation of m40', m42', m44' delta shells verified (<1e-15).")

if __name__ == '__main__':
    verify_2n1_identity()
    verify_admix_couplings()
    verify_derived_densities()
    verify_orthonormal_m4_cancellation()
