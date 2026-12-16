#!/usr/bin/env python3
"""normalisation_check.py - checks, by a derivation separate from the v3 code, that the v3 observable
    alpha2-hat = 4 [L(0) - L(pi/2)] / (I Omega^2 w^2)
is the quantity bounded by Shao et al. 2013 (precession rate Omega_prec = -(alpha2-hat / 2) (2 pi / P) (w / c)^2 cos psi, their Eq. (5)).
(1) Torque: for an orientation energy V(psi) = -L(psi) = -C cos^2 psi with C = L(0) - L(pi/2), the spin S = I Omega precesses at
    |Omega_prec| = |dV/dpsi| / (S sin psi) = 2 C cos psi / (I Omega); equating with Eq. (5) gives alpha2-hat = 4 C / (I Omega^2 w^2).
(2) Weak-field limit: with the PPN alpha2 Lagrangian (Shao Eq. (4), Will 1993), the w^2 part of a body's self-Lagrangian is
    L_w = (alpha2 w^2 / 2) W_ww  (W_ij = -1/2 sum G m_a m_b n_i n_j / r_ab, the potential-energy tensor).  For a uniformly rotating
    homogeneous Maclaurin spheroid the index symbols (Chandrasekhar 1969) give W_33 - W_11 exactly; the formula must return alpha2.
Usage: python3 normalisation_check.py [--check]   (prints the ratio alpha2-hat / alpha2 for several eccentricities; must be 1)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, sys, json, os
def maclaurin(e, G=1.0, rho=1.0, a=1.0):
    s = math.sqrt(1 - e * e); c = a * s; M = 4 * math.pi / 3 * rho * a * a * c
    A1 = s / e ** 3 * math.asin(e) - (1 - e * e) / e ** 2; A3 = 2 / e ** 2 - 2 * s / e ** 3 * math.asin(e)
    I11 = M * a * a / 5; I33 = M * c * c / 5                       # I_ij = int rho x_i x_j dV
    W11 = -2 * math.pi * G * rho * A1 * I11; W33 = -2 * math.pi * G * rho * A3 * I33
    Om2 = math.pi * G * rho * (2 * s * (3 - 2 * e * e) * math.asin(e) / e ** 3 - 6 * (1 - e * e) / e ** 2)
    Iz = 2 * I11                                                    # moment of inertia about the spin axis
    alpha2, w = 1.0, 1.0
    C = 0.5 * alpha2 * w * w * (W33 - W11)                          # L(psi = 0) - L(psi = pi/2)
    return 4 * C / (Iz * Om2 * w * w) / alpha2
if __name__ == "__main__":
    es = [0.01, 0.05, 0.1, 0.3, 0.5]; rat = {e: maclaurin(e) for e in es}
    ok = all(abs(v - 1) < 1e-6 for v in rat.values())
    print("normalisation check", "PASS" if ok else "FAIL", {str(k): v for k, v in rat.items()})
    if "--check" not in sys.argv:
        out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "normalisation_check.json")
        json.dump(dict(ratio_alpha2hat_over_alpha2={str(k): v for k, v in rat.items()}, ok=ok), open(out, "w"), indent=1)
    sys.exit(0 if ok else 1)
