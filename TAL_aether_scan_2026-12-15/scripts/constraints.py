#!/usr/bin/env python3
"""constraints.py - observational and theoretical constraints on the Einstein-aether couplings in the TAL U2-Y action, each with
its verified source (the source texts are kept in refs/; v3 = DOI 10.5281/zenodo.25229897).  Convention: c13 = 0 exactly
(c3 = -c1), c4 = c14 - c1; free directions (c1, c14, c2).
Usage: python3 constraints.py --check   (algebraic identities and the two v3 benchmarks)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, sys
X_TAL = 3.73965680325e-06            # v3 / micro-action x_bench
SOURCES = {
 "gw170817": "Oost, Mukohyama & Wang 2018, PRD 97 124023, arXiv:1802.04303, Eq. (1.4): |c13| < 1e-15 (from -3e-15 < cT - 1 < 7e-16)",
 "ppn": "Oost et al. 2018 Eq. (1.1) (alpha1, alpha2 of Foster & Jacobson 2006) and Eq. (1.2): |alpha1| <= 1e-4, |alpha2| <= 1e-7; with c13 = 0: alpha1 = -4 c14, Eq. (3.12), alpha2 Eq. (3.21)",
 "speeds": "Jacobson 2008, arXiv:0801.1547, Eqs. (4.1)-(4.3) mode speeds; squared speeds >= 1 (vacuum Cherenkov, Elliott, Moore & Stoica 2005, arXiv:hep-ph/0505211) with slack 1e-15 (Oost et al. Eq. (3.5))",
 "energy": "Jacobson 2008 Sec. 4 and Eling 2006 arXiv:gr-qc/0507059: spin-1 energy sign of (2c1 - c1^2 + c3^2)/(1 - c13), spin-0 sign of c14 (2 - c14); both > 0",
 "bbn": "Jacobson 2008 Eq. (3.2) and Oost et al. Eq. (3.7): |Gcosmo/GN - 1| < 1/8, Gcosmo/GN = (2 - c14)/(2 + c13 + 3 c2)",
 "gupta": "Gupta et al. 2021, CQG, arXiv:2104.04596, Sec. 6.3: alpha1 > -2.4e-5 (95 %, binary pulsars + PSR J0337+1715), derived for pure Einstein-aether",
 "tal_tilt": "TAL micro-action / v3 test 'tilt': c1 >= 12 x C_max^2 = 3.544e-6 (aether tilt stability T3)",
 "tal_a1hat": "TAL micro-action / v3: c14 <= 5.547e-6 keeps alpha1-hat(J1738, TAL + aether) inside the Shao & Wex 2012 (arXiv:1209.4503) 95 % range",
 "tal_a1weak": "TAL: weak-field alpha1_total = alpha1_TAL (-1.4959e-5) - 4 c14, |alpha1_total| <= 1e-4",
 "stability": "static l = 1 dipole (polar) Morse index = 0 for the coupled TAL + aether star (v3 stab.py, outer Dirichlet condition, conditional)",
}
C_TILT = 3.54412736871e-06; C14_ROOM = 5.54665952179e-06; A1_TAL = -1.49585712731e-05

def alpha1(c1, c14, c2): return -4.0 * c14
def alpha2(c1, c14, c2): return c14 * (c14 + 2 * c2 * c14 - c2) / (c2 * (2 - c14))
def speeds2(c1, c14, c2, c13=0.0):
    c3 = c13 - c1
    return dict(s2=1 / (1 - c13), s1=(2 * c1 - c1 ** 2 + c3 ** 2) / (2 * c14 * (1 - c13)), s0=(c1 + c2 + c3) * (2 - c14) / (c14 * (1 - c13) * (2 + c13 + 3 * c2)))
def c2_min(c14): return c14 / (1 - 2 * c14)                    # spin-0 speed exactly 1 (alpha2 = 0)
def c2_for_alpha2(c14, a2):
    # alpha2 = c14 (c14 + 2 c2 c14 - c2) / (c2 (2 - c14))  ->  c2 = c14^2 / (a2 (2 - c14) + c14 (1 - 2 c14))
    return c14 ** 2 / (a2 * (2 - c14) + c14 * (1 - 2 * c14))

def checks(c1, c14, c2, a2_bound=1e-7, strict_gupta=False):
    sp = speeds2(c1, c14, c2); g = (2 - c14) / (2 + 3 * c2)
    ok = dict(c13=True, c14_pos=c14 > 0, speeds=min(sp.values()) >= 1 - 1e-15,
              energy=(2 * c1 - c1 ** 2 + c1 ** 2) > 0 and c14 * (2 - c14) > 0,
              alpha1=abs(alpha1(c1, c14, c2)) <= 1e-4, alpha2=abs(alpha2(c1, c14, c2)) <= a2_bound,
              bbn=abs(g - 1) < 1 / 8, tal_tilt=c1 >= C_TILT, tal_a1hat=c14 <= C14_ROOM,
              tal_a1weak=abs(A1_TAL - 4 * c14) <= 1e-4,
              gupta=(A1_TAL - 4 * c14 >= -2.4e-5) if strict_gupta else (-4 * c14 >= -2.4e-5))
    return ok

if __name__ == "__main__":
    if "--check" in sys.argv:
        n = 0
        for c14 in (1e-9, 1e-7, 4e-6):
            c2 = c2_min(c14); assert abs(speeds2(1e-5, c14, c2)["s0"] - 1) < 1e-12; assert abs(alpha2(1e-5, c14, c2)) < 1e-18; n += 2
            c2b = c2_for_alpha2(c14, -1e-7); assert abs(alpha2(1e-5, c14, c2b) + 1e-7) < 1e-15; n += 1
        new = checks(5e-6, 5e-10, 4e-6); old = checks(5e-6, 4e-6, 4.00103200026e-06 - 0 * 1)
        assert all(new.values()), new; n += 1
        # v3 old benchmark: c13 = 5e-16, alpha2 = -5.0e-10 (v3 test 'a2weak'); here with c13 = 0 the same c2 gives:
        a2o = alpha2(5e-6, 4e-6, 4.00103200026e-06); assert abs(a2o / -5.0e-10 - 1) < 0.01, a2o; n += 1
        print("constraints check PASS (%d assertions); old benchmark under strict Gupta reading:" % n, checks(5e-6, 4e-6, 4.00103200026e-06, strict_gupta=True)["gupta"])
        sys.exit(0)
