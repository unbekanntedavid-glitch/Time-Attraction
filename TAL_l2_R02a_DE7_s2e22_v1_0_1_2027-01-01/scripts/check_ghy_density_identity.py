#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""S22-01 erratum check of the GHY density identity and its multiplicative normalisation.

This script checks only the GHY trace/divergence density identity
  K*sqrt(|gamma|) = ||nabla F|| * d_mu(sqrt(-g) n^mu)
and which normalisation factor (multiplication or division by ||nabla F||) is correct.
It is NOT a Gauss-Codazzi proof and NOT a check of an EH-Gauss-Codazzi decomposition:
no R^(4), R^(3), extrinsic-quadratic or divergence-term decomposition is computed here.

Part A (SymPy derivation, generic symmetric 4x4 metric):
  surface F = r - Delta(theta), adapted coordinate rho = r - Delta(theta), Jacobian determinant 1.
  det(g) * g^{rho rho} = det(gamma)  and  g^{rho rho} = ||grad F||^2,
  hence sqrt(|gamma|) = ||grad F|| * sqrt(-g).
  With K = nabla_mu n^mu = (1/sqrt(-g)) d_mu(sqrt(-g) n^mu):
  K*sqrt(|gamma|) = ||grad F|| * d_mu(sqrt(-g) n^mu)      (multiplicative form)
  The divided form d_mu(sqrt(-g) n^mu)/||grad F|| equals K*sqrt(|gamma|) only if ||grad F|| = 1.
  In general the divided and multiplicative right-hand sides differ by a factor ||grad F||^2.

Part B (exact rational jets of this package, same routines as scripts/fields.py):
  for the level-1 and level-2 evaluations on xi2=0 and xi2=1/4, recompute
  K*sqrt(|gamma|), ||grad F|| * d_mu(sqrt(-g) n^mu) and d_mu(sqrt(-g) n^mu)/||grad F||,
  and check sqrt(|gamma|) = ||grad F|| * sqrt(-g) and that ||grad F|| != 1.

Exit code 0 if every check holds, 1 otherwise. This script reads no stored result and writes no file.
"""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from jets5 import JetSpace, total5
from fields import build_level1, build_level2, curvature_4d

R4 = range(4)


def symbolic_part():
    import sympy as sp
    g = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"g{min(i, j)}{max(i, j)}"))
    Dp = sp.Symbol("Delta_theta")
    jac = sp.eye(4)
    jac[1, 2] = Dp                      # d r / d theta at fixed rho
    g_adapted = jac.T * g * jac
    g_inv = g.inv()
    dF = sp.Matrix([0, 1, -Dp, 0])
    norm2 = sp.expand((dF.T * g_inv * dF)[0])
    tangents = [sp.Matrix([1, 0, 0, 0]), sp.Matrix([0, Dp, 1, 0]), sp.Matrix([0, 0, 0, 1])]
    gamma = sp.Matrix(3, 3, lambda a, b: (tangents[a].T * g * tangents[b])[0])
    checks = {}
    checks["jacobian_determinant_is_1"] = sp.simplify(jac.det() - 1) == 0
    checks["adapted_inverse_rho_rho_equals_norm_grad_F_squared"] = sp.simplify(g_adapted.inv()[1, 1] - norm2) == 0
    checks["det_g_times_norm_grad_F_squared_equals_det_gamma"] = sp.simplify(g_adapted.det() * norm2 - gamma.det()) == 0
    # Exact rational sample with Lorentzian signature, to fix the square-root branch of the determinant relation.
    sample = {g[0, 0]: -2, g[0, 1]: sp.Rational(1, 3), g[0, 2]: sp.Rational(-1, 5), g[0, 3]: 0,
              g[1, 1]: 3, g[1, 2]: sp.Rational(2, 7), g[1, 3]: sp.Rational(1, 4),
              g[2, 2]: 4, g[2, 3]: sp.Rational(-1, 6), g[3, 3]: 5, Dp: sp.Rational(2, 3)}
    dg = g.subs(sample).det()
    dgam = gamma.subs(sample).det()
    n2 = norm2.subs(sample)
    checks["sample_lorentzian_signature"] = dg < 0 and dgam < 0 and n2 > 0
    sq_gamma = sp.sqrt(-dgam)
    sq_g = sp.sqrt(-dg)
    nf = sp.sqrt(n2)
    checks["sample_sqrt_gamma_equals_norm_grad_F_times_sqrt_minus_g"] = sp.simplify(sq_gamma - nf * sq_g) == 0
    checks["sample_norm_grad_F_not_1"] = sp.simplify(nf - 1) != 0
    checks["sample_divided_volume_relation_fails"] = sp.simplify(sq_gamma - sq_g / nf) != 0
    return checks, {"sample_norm_grad_F": str(sp.simplify(nf)), "sample_det_g": str(dg), "sample_det_gamma": str(dgam)}


def surface_quantities(obj):
    """Recompute the surface quantities exactly as scripts/fields.py curvature_4d does."""
    spc = obj["sp"]
    g, gi, vol, sin = obj["g"], obj["gi"], obj["vol"], obj["sin"]
    Delta_th = obj.get("Delta_th", spc.zero())

    def d(f, axis):
        if axis == 1:
            return f.diff(1)
        if axis == 2:
            return f.diff(2) - Delta_th * f.diff(1) if Delta_th else f.diff(2)
        return spc.zero()

    dF = [spc.zero(), spc.const(1), -Delta_th, spc.zero()]
    s_norm = total5(spc, (gi[a][b] * dF[a] * dF[b] for a in (1, 2) for b in (1, 2) if gi[a][b] and dF[a] and dF[b]))
    norm_F = s_norm.sqrt()
    n_cov = [dF[a] / norm_F for a in R4]
    n_vec = [total5(spc, (gi[m][a] * n_cov[a] for a in (1, 2) if gi[m][a] and n_cov[a])) for m in R4]
    flux = [vol * n_vec[m] for m in R4]
    div_flux = total5(spc, (d(flux[m], m) for m in (1, 2)))
    return norm_F, div_flux


def jet_part():
    sp1 = JetSpace(max_v=6, max_e=2, max_s=0, spatial=2)
    sp2 = JetSpace(max_v=6, max_e=2, max_s=2, spatial=2)
    cases = []
    for case in (0, 1):
        for xi2 in (F(0), F(1, 4)):
            for mode in ("orig", "tilde", "naive"):
                for sector in ("all", "H0", "H2", "KRW"):
                    cases.append((f"level1_case{case}_xi{xi2}_{mode}_{sector}",
                                  build_level1(sp1, case=case, mode=mode, sector=sector, xi2=xi2)))
            for mode in ("orig", "tilde"):
                cases.append((f"level2_case{case}_xi{xi2}_{mode}_all",
                              build_level2(sp2, case=case, component="all", sector="all", mode=mode, xi2=xi2)))
            for comp in ("Delta_thth", "eps_r", "eps_rth"):
                cases.append((f"level2_case{case}_xi{xi2}_orig_{comp}",
                              build_level2(sp2, case=case, component=comp, sector="all", mode="orig", xi2=xi2)))
        for sector in ("H0", "H2", "KRW"):
            cases.append((f"level2_case{case}_xi0_orig_all_{sector}",
                          build_level2(sp2, case=case, component="all", sector=sector, mode="orig", xi2=F(0))))
    rows = []
    for label, obj in cases:
        norm_F, div_flux = surface_quantities(obj)
        c = curvature_4d(obj)
        ghy = c["GHY"]
        mult = (div_flux * norm_F).point()
        divd = (div_flux / norm_F).point()
        vol_rel = (obj["vol"] * norm_F).point()
        sq = c["sqrt_gamma"]
        nf = norm_F.point()
        row = dict(
            label=label,
            multiplicative_form_holds=(ghy == mult),
            divided_form_holds=(ghy == divd),
            volume_relation_holds=(vol_rel == sq),
            norm_grad_F_equals_1=(nf == {(0, 0, 0): 1}),
            norm_grad_F_constant=str(nf.get((0, 0, 0))),
            stored_ghy_density_defect_zero=(not bool(c["gauss_codazzi_defect"])),
        )
        rows.append(row)
    return rows


def main():
    sym, info = symbolic_part()
    for k, v in sym.items():
        print(f"[ghy-density] symbolic {k}: {v}", flush=True)
    print(f"[ghy-density] symbolic sample: {info}", flush=True)
    rows = jet_part()
    ok_rows = 0
    for r in rows:
        good = (r["multiplicative_form_holds"] and not r["divided_form_holds"] and r["volume_relation_holds"]
                and not r["norm_grad_F_equals_1"] and r["stored_ghy_density_defect_zero"])
        ok_rows += good
        print(f"[ghy-density] {r['label']}: multiplicative={r['multiplicative_form_holds']} divided={r['divided_form_holds']} "
              f"sqrt_gamma=norm_F*sqrt(-g):{r['volume_relation_holds']} ||grad F||_const={r['norm_grad_F_constant']} ok={good}", flush=True)
    sym_ok = all(bool(v) for v in sym.values())
    print(f"[ghy-density] symbolic checks: {sum(bool(v) for v in sym.values())}/{len(sym)}; jet evaluations: {ok_rows}/{len(rows)}", flush=True)
    print("[ghy-density] implemented and correct form of the GHY density identity: K*sqrt(|gamma|) = ||nabla F|| * d_mu(sqrt(-g) n^mu); "
          "the criteria text d_mu(sqrt(-g) n^mu)/||nabla F|| is not satisfied on these surfaces.", flush=True)
    print("[ghy-density] scope: GHY trace/divergence and density consistency only; not a Gauss-Codazzi or EH decomposition check.", flush=True)
    return 0 if sym_ok and ok_rows == len(rows) else 1


if __name__ == "__main__":
    try:
        rc = main()
    except Exception as exc:
        print(f"[ghy-density] ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        rc = 1
    raise SystemExit(rc)
