#!/usr/bin/env python3
"""pulsar_mc.py - independent re-implementation of the Monte Carlo of Shao et al. 2013 (CQG 30 165019, arXiv:1307.2552,
Sec. 4, Eq. (12) and Table 1) for the solitary millisecond pulsars PSR B1937+21 and PSR J1744-1134, then the TAL-specific use:
  alpha2-hat = -2 A (dW/dt) / [ (2 pi / P) (w / c)^2 cos(psi) cos(theta) ],  A = sin(W/2) / [2 cot(lambda) cos(W/2) + 2 cot(alpha)]
  lambda = 180 deg - zeta,  w = v_PSR-SSB + w_SSB (CMB frame, |w_SSB| = 369.0 +- 0.9 km/s towards (l, b) = (263.99, 48.26) deg),
  radial velocity ~ N(0, 100 km/s), spin azimuth eta ~ U(0, 360 deg), Table 1 errors (asymmetric errors as split normals).
Outputs results/pulsar_mc.json: per-pulsar 95 % limits, the combined limit (product of the two PDFs, i.e. the Shao assumption that
both pulsars have the same alpha2-hat), the combined limit when the two pulsars have alpha2-hat values that differ by a factor k
(TAL: alpha2-hat depends on mass and EOS), and the rejection confidence of given TAL predictions.
Usage: python3 pulsar_mc.py [--n 4000000] ;  python3 pulsar_mc.py --check (small run; reproduces Shao's limits within 35 %)
Verbatim copy of scripts/pulsar_mc.py of the TAL aether-scan package (2026-12-15); used here only through draws() and combined_limit().
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
D2R = math.pi / 180; C_KMS = 299792.458; KMS_PER_MASYR_KPC = 4.740470; YR = 365.25 * 86400
T_ICRS2GAL = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                       [0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
                       [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669]])
# Shao et al. 2013 Table 1 (MP1 for B1937+21, as used for its limit (13))
PSR = {
 "B1937+21": dict(ra="19:39:38.561297", dec="+21:34:59.12950", P=1.55780653910e-3, mua=(0.072, 0.001), mud=(-0.415, 0.002),
                  dist_kpc=("uniform", 3.6, 4.8), alpha=(75.0, 8.0, 6.0), zeta=(80.0, 3.0, 3.0), W50=(8.281, 0.009), dWdt=(-3.2e-3, 3.4e-3)),
 "J1744-1134": dict(ra="17:44:29.403209", dec="-11:34:54.6606", P=4.074545940854022e-3, mua=(18.804, 0.008), mud=(-9.40, 0.03),
                    dist_kpc=("parallax", 2.4, 0.1), alpha=(51.0, 16.0, 19.0), zeta=(85.0, 3.0, 12.0), W50=(12.53, 0.03), dWdt=(1.3e-3, 7.2e-3)),
}
SHAO = {"B1937+21": 2.5e-8, "J1744-1134": 1.5e-8, "combined": 1.6e-9}
def hms(s):
    h, m, x = [float(v) for v in s.split(":")]; return (h + m / 60 + x / 3600) * 15 * D2R
def dms(s):
    sg = -1 if s.strip().startswith("-") else 1; d, m, x = [abs(float(v)) for v in s.split(":")]; return sg * (d + m / 60 + x / 3600) * D2R
def split_normal(rng, c, up, lo, n):
    z = rng.standard_normal(n); return np.where(z >= 0, c + up * z, c + lo * z)
def w_ssb_icrs():
    l, b = 263.99 * D2R, 48.26 * D2R; vg = np.array([math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
    return T_ICRS2GAL.T @ vg
def draws(name, n, rng, frame_scale=1.0):
    p = PSR[name]; ra, de = hms(p["ra"]), dms(p["dec"])
    K = np.array([math.cos(de) * math.cos(ra), math.cos(de) * math.sin(ra), math.sin(de)])
    I = np.array([-math.sin(ra), math.cos(ra), 0.0]); J = np.cross(K, I)
    if p["dist_kpc"][0] == "uniform": d = rng.uniform(p["dist_kpc"][1], p["dist_kpc"][2], n)
    else: d = 1.0 / np.clip(rng.normal(p["dist_kpc"][1], p["dist_kpc"][2], n), 1e-3, None)
    mua = rng.normal(*p["mua"], n); mud = rng.normal(*p["mud"], n); vr = rng.normal(0.0, 100.0, n)
    v = (vr[:, None] * K + (KMS_PER_MASYR_KPC * d * mua)[:, None] * I + (KMS_PER_MASYR_KPC * d * mud)[:, None] * J)
    wv = v + frame_scale * rng.normal(369.0, 0.9, n)[:, None] * w_ssb_icrs()[None, :]
    wabs = np.linalg.norm(wv, axis=1); what = wv / wabs[:, None]
    zeta = split_normal(rng, *p["zeta"], n) * D2R; lam = math.pi - zeta; alp = split_normal(rng, *p["alpha"], n) * D2R
    eta = rng.uniform(0, 2 * math.pi, n)
    s = np.cos(lam)[:, None] * K + (np.sin(lam) * np.cos(eta))[:, None] * I + (np.sin(lam) * np.sin(eta))[:, None] * J
    e = np.cross(K[None, :], s); e /= np.linalg.norm(e, axis=1)[:, None]
    cpsi = np.sum(what * s, axis=1); cth = np.sum(what * e, axis=1)
    W = rng.normal(*p["W50"], n) * D2R
    A = np.sin(W / 2) / (2 / np.tan(lam) * np.cos(W / 2) + 2 / np.tan(alp))
    dWdt = rng.normal(*p["dWdt"], n) * D2R / YR
    a2 = -2 * A * dWdt / ((2 * math.pi / p["P"]) * (wabs / C_KMS) ** 2 * cpsi * cth)
    return a2, dict(w_kms_median=float(np.median(wabs)), w_kms_p05=float(np.percentile(wabs, 5)), w_kms_p95=float(np.percentile(wabs, 95)))
def limit95(x): return float(np.percentile(np.abs(x), 95))
def hist_pdf(x, edges):
    h, _ = np.histogram(x, bins=edges); return h.astype(float)
def combined_limit(xB, xJ, kB=1.0, kJ=1.0, half=2e-7, nb=200001):
    """alpha2-hat values aB = kB a, aJ = kJ a; posterior in a ~ p_B(kB a) p_J(kJ a) (flat prior); 95 % limit on |a|."""
    edges = np.linspace(-half, half, nb); mid = 0.5 * (edges[1:] + edges[:-1])
    pB = hist_pdf(xB / kB, edges); pJ = hist_pdf(xJ / kJ, edges); pc = pB * pJ
    if pc.sum() == 0: return float("nan")
    order = np.argsort(np.abs(mid)); cum = np.cumsum(pc[order]) / pc.sum()
    return float(np.abs(mid[order])[np.searchsorted(cum, 0.95)])
def reject_cl(x, a):
    """Shao Fig. 9 reading: confidence level to reject |alpha2-hat| = a from one pulsar = fraction of draws with |x| < a."""
    return float(np.mean(np.abs(x) < a))
def run(n, seed=20261215):
    rng = np.random.default_rng(seed); out = dict(n=n, seed=seed, shao_published=SHAO); X = {}
    for name in PSR:
        X[name], info = draws(name, n, rng); out[name] = dict(limit95=limit95(X[name]), **info)
    out["combined_same_value"] = combined_limit(X["B1937+21"], X["J1744-1134"])
    out["frame_scan"] = []
    for f in (1.0, 0.5, 0.25, 0.1, 0.0):
        r2 = np.random.default_rng(seed + 1); xb, ib = draws("B1937+21", n // 4, r2, f); xj, ij = draws("J1744-1134", n // 4, r2, f)
        out["frame_scan"].append(dict(frame_scale=f, note="aether frame velocity relative to the SSB = frame_scale x CMB dipole velocity",
                                      B1937_limit95=limit95(xb), J1744_limit95=limit95(xj), combined=combined_limit(xb, xj, half=2e-6),
                                      w_B_median=ib["w_kms_median"], w_J_median=ij["w_kms_median"]))
    out["combined_ratio_scan"] = [dict(k_B_over_J=k, limit95_on_J=combined_limit(X["B1937+21"], X["J1744-1134"], kB=k, kJ=1.0)) for k in (0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.4)]
    return out, X
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int, default=4000000); ap.add_argument("--check", action="store_true")
    ap.add_argument("--tal", default="", help="JSON file with TAL alpha2-hat predictions per pulsar: {label: [aB, aJ], ...}"); a = ap.parse_args()
    if a.check:
        o, _ = run(400000)
        rel = {k: o[k]["limit95"] / SHAO[k] for k in ("B1937+21", "J1744-1134")}; rel["combined"] = o["combined_same_value"] / SHAO["combined"]
        ok = all(0.65 < v < 1.35 for v in rel.values())
        print("pulsar_mc check", "PASS" if ok else "FAIL", json.dumps(rel)); sys.exit(0 if ok else 1)
    o, X = run(a.n)
    if a.tal:
        T = json.load(open(a.tal)); o["tal"] = {}
        for lab, (aB, aJ) in T.items():
            cB, cJ = reject_cl(X["B1937+21"], abs(aB)), reject_cl(X["J1744-1134"], abs(aJ))
            o["tal"][lab] = dict(aB=aB, aJ=aJ, reject_cl_B=cB, reject_cl_J=cJ, prob_both_unrejected=(1 - cB) * (1 - cJ),
                                 combined_limit_with_ratio=combined_limit(X["B1937+21"], X["J1744-1134"], kB=abs(aB / aJ), kJ=1.0))
    os.makedirs(os.path.join(TOP, "results"), exist_ok=True)
    json.dump(o, open(os.path.join(TOP, "results", "pulsar_mc.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in o.items() if k != "combined_ratio_scan"}, indent=1)[:3000])
