#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Symbolic O(eps2^2) EH decomposition and intrinsic 3D Gauss-obstruction / Ricci formulas."""
from __future__ import annotations
import sympy as sp

def _tadd(a, b):
    return (a[0]+b[0], a[1]+b[1], a[2]+b[2])

def _tsub(a, b):
    return (a[0]-b[0], a[1]-b[1], a[2]-b[2])

def _tmul(a, b):
    return (a[0]*b[0],
            a[0]*b[1] + a[1]*b[0],
            a[0]*b[2] + a[1]*b[1] + a[2]*b[0])

def _tscale(a, c):
    return (a[0]*c, a[1]*c, a[2]*c)

def _tdiff(a, var):
    return (sp.diff(a[0], var), sp.diff(a[1], var), sp.diff(a[2], var))

def _tinv(a):
    # 1/(a0 + a1 e + a2 e^2) = 1/a0 - (a1/a0^2) e + (a1^2/a0^3 - a2/a0^2) e^2
    a0, a1, a2 = a
    return (1/a0, -a1/a0**2, a1**2/a0**3 - a2/a0**2)

def _tsqrt(a):
    # sqrt(a0 + a1 e + a2 e^2) = s0 + (a1/(2 s0)) e + (a2/(2 s0) - a1^2/(8 s0^3)) e^2
    a0, a1, a2 = a
    s0 = sp.sqrt(a0)
    return (s0, a1/(2*s0), a2/(2*s0) - a1**2/(8*s0**3))

def run():
    r, th, mu, v, e = sp.symbols("r theta mu v eps2", real=True)
    N = sp.Function("N", positive=True)(r)
    L = sp.Function("L", positive=True)(r)
    H0, H2, K = [sp.Function(n)(r) for n in ("H0", "H2", "K_RW")]
    A1, A3 = [sp.Function(n)(r) for n in ("A1", "A3")]
    P2 = (3*mu**2 - 1)/2
    P3 = (5*mu**3 - 3*mu)/2

    # 1. Shift-dependent EH density through O(eps2^2)
    sr_sym = sp.Symbol("s_r", real=True)
    ae = N**2*(1 + e*H0*P2)
    de = L**2*(1 + e*H2*P2)
    be = r**2*(1 + e*K*P2)
    ve_over_sin = N*L*r**2*sp.sqrt((1 + e*H0*P2)*(1 + e*H2*P2))*(1 + e*K*P2)
    shift_over_sin_gen = sp.simplify(ve_over_sin * ae * sr_sym**2 / (2*de*be))
    k_rw_absent_all_orders = not shift_over_sin_gen.has(K)

    ser_gen = sp.series(shift_over_sin_gen, e, 0, 3).removeO()
    shift_orders = {f"e{j}": str(sp.factor(sp.expand(ser_gen.coeff(e, j)))) for j in range(3)}

    # Integrated dmu (without 2*pi) through O(v^6, eps2^2)
    sr = sp.diff(A1, r)*v + sp.diff(A3, r)*v**3*sp.diff(P3, mu)
    shift_actual = shift_over_sin_gen.subs(sr_sym, sr)
    ser_act = sp.series(shift_actual, e, 0, 3).removeO()
    integrated_shift = {}
    for j in range(3):
        cj = sp.expand(ser_act.coeff(e, j))
        integ = sp.expand(sp.integrate(sp.expand((1 - mu**2)*cj), (mu, -1, 1)))
        for k in range(7):
            ck = sp.factor(integ.coeff(v, k))
            if ck != 0:
                integrated_shift[f"v{k}_e{j}"] = str(ck)

    # 2. Unshifted (A=0) EH density dmu integral through O(eps2^2) using fast 3-tuple e-series
    Z = (sp.Integer(0), sp.Integer(0), sp.Integer(0))
    A_t = (N**2, N**2*H0*P2, sp.Integer(0))
    D_t = (L**2, L**2*H2*P2, sp.Integer(0))
    B_t = (r**2, r**2*K*P2, sp.Integer(0))
    h_diag = [D_t, _tscale(B_t, 1/(1 - mu**2)), _tscale(B_t, 1 - mu**2)]
    hi = [_tinv(h_diag[0]), _tinv(h_diag[1]), _tinv(h_diag[2])]
    coords3 = [r, mu, sp.Symbol("phi")]

    Gam = [[[Z]*3 for _ in range(3)] for _ in range(3)]
    for m in range(3):
        for i in range(3):
            for j in range(i, 3):
                val = Z
                if m == i and j < 2: val = _tadd(val, _tdiff(h_diag[m], coords3[j]))
                if m == j and i < 2: val = _tadd(val, _tdiff(h_diag[m], coords3[i]))
                if i == j and m < 2: val = _tsub(val, _tdiff(h_diag[i], coords3[m]))
                if val != Z:
                    Gam[m][i][j] = Gam[m][j][i] = _tscale(_tmul(val, hi[m]), sp.Rational(1, 2))

    tr = [Z, Z, Z]
    for l in range(2):
        s_tr = Z
        for m in range(3):
            s_tr = _tadd(s_tr, Gam[m][m][l])
        tr[l] = s_tr

    R3_h = Z
    for i in range(3):
        z = Z
        for k in (0, 1):
            z = _tadd(z, _tdiff(Gam[k][i][i], coords3[k]))
        if i < 2:
            z = _tsub(z, _tdiff(tr[i], coords3[i]))
        for l in (0, 1):
            if tr[l] != Z and Gam[l][i][i] != Z:
                z = _tadd(z, _tmul(tr[l], Gam[l][i][i]))
        for m in range(3):
            for l in range(3):
                if Gam[m][i][l] != Z and Gam[l][i][m] != Z:
                    z = _tsub(z, _tmul(Gam[m][i][l], Gam[l][i][m]))
        R3_h = _tadd(R3_h, _tmul(hi[i], z))

    sqrt_h = _tmul(_tsqrt(D_t), B_t)
    alpha = _tsqrt(A_t)
    vol_over_sin = _tmul(alpha, sqrt_h)
    div_r = _tdiff(_tmul(_tmul(sqrt_h, hi[0]), _tdiff(alpha, r)), r)
    div_mu = _tdiff(_tmul(_tmul(sqrt_h, hi[1]), _tdiff(alpha, mu)), mu)
    EH_unshifted = _tsub(_tmul(vol_over_sin, R3_h), _tscale(_tadd(div_r, div_mu), 2))

    unshifted_dmu = {}
    for j in range(3):
        # Expand in mu as polynomial (cancel any (1-mu^2) factors first)
        cj = sp.expand(sp.cancel(EH_unshifted[j]))
        integ = sp.cancel(sp.integrate(cj, (mu, -1, 1)))
        unshifted_dmu[f"e{j}"] = str(integ)

    # 3. Intrinsic 3D boundary geometry on r = const: Gauss obstruction & R3[gamma]
    A_s = sp.Function("A")(th)
    B_s = sp.Function("B")(th)
    gam = sp.diag(-A_s, B_s, B_s*sp.sin(th)**2)
    gi3 = sp.diag(-1/A_s, 1/B_s, 1/(B_s*sp.sin(th)**2))
    ct = [sp.Symbol("t"), th, sp.Symbol("phi")]
    G3 = [[[sp.Integer(0)]*3 for _ in range(3)] for _ in range(3)]
    for m in range(3):
        for i in range(3):
            for j in range(3):
                G3[m][i][j] = sp.cancel(sum(
                    gi3[m, k]*(sp.diff(gam[k, j], ct[i]) + sp.diff(gam[k, i], ct[j]) - sp.diff(gam[i, j], ct[k]))/2
                    for k in range(3)))
    def Rup3(a, b, c, d):
        z = sp.diff(G3[a][b][d], ct[c]) - sp.diff(G3[a][b][c], ct[d])
        for m in range(3):
            z += G3[a][c][m]*G3[m][b][d] - G3[a][d][m]*G3[m][b][c]
        return sp.cancel(z)
    R_tthth = sp.cancel(gam[0, 0]*Rup3(0, 1, 0, 1))
    R_tphitphi = sp.cancel(gam[0, 0]*Rup3(0, 2, 0, 2))
    R3_gam = sp.cancel(sum(gi3[i, j]*sum(Rup3(k, i, k, j) for k in range(3)) for i in range(3) for j in range(3)))
    P2t = (3*sp.cos(th)**2 - 1)/2
    sub = {A_s: N**2*(1 + e*H0*P2t), B_s: r**2*(1 + e*K*P2t)}
    tf = sp.cancel(((R_tthth - R_tphitphi/sp.sin(th)**2)/2).subs(sub).doit())
    r3g = sp.cancel(R3_gam.subs(sub).doit())
    tf_ser = sp.series(tf, e, 0, 3).removeO()
    r3_ser = sp.series(r3g, e, 0, 3).removeO()
    gauss_orders = {f"e{j}": str(sp.trigsimp(sp.cancel(tf_ser.coeff(e, j)))) for j in range(3)}
    r3_orders = {f"e{j}": str(sp.trigsimp(sp.cancel(r3_ser.coeff(e, j)))) for j in range(3)}

    checks = {
        "symbolic_K_RW_absent_in_EH_shift_all_eps2_orders": bool(k_rw_absent_all_orders),
        "symbolic_EH_shift_v4_e0_integral_zero": "v4_e0" not in integrated_shift,
        "symbolic_EH_shift_v4_e2_integral_zero": "v4_e2" not in integrated_shift,
        "symbolic_EH_shift_v6_e2_nonzero": "v6_e2" in integrated_shift,
        "symbolic_unshifted_EH_e1_dmu_integral_zero": unshifted_dmu["e1"] == "0",
        "symbolic_unshifted_EH_e2_dmu_integral_nonzero": unshifted_dmu["e2"] != "0",
        "symbolic_gauss_obstruction_e0_zero": gauss_orders["e0"] == "0",
        "symbolic_gauss_obstruction_e1_nonzero": gauss_orders["e1"] != "0",
        "symbolic_gauss_obstruction_e2_nonzero": gauss_orders["e2"] != "0",
        "symbolic_R3_gamma_e0_equals_2_over_r2": r3_orders["e0"] == "2/r**2",
    }
    return dict(
        shift_EH_over_sin_orders=shift_orders,
        integrated_shift_dmu=integrated_shift,
        unshifted_EH_dmu_orders=unshifted_dmu,
        gauss_obstruction_tf_orders=gauss_orders,
        R3_gamma_orders=r3_orders,
        checks=checks,
    )

if __name__ == "__main__":
    import time, json
    t = time.time()
    d = run()
    print(f"elapsed: {time.time()-t:.2f}s")
    print(json.dumps(d, indent=2))
