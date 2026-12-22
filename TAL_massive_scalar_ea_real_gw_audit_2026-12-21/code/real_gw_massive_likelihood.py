#!/usr/bin/env python3
"""real_gw_massive_likelihood.py — Real-strain frequency-domain Bayesian likelihood
for massive-scalar dipole radiation on public GWOSC / LVK data:
  - GW170817 (H1 + L1, O2 4096 Hz)
  - GW190425 (L1, O3a 4096 Hz)
  - GW230529_181500 (L1, O4a 4096 Hz)

Uses 3.5PN TaylorF2 point-particle + spin-orbit/spin-spin + 5PN tidal phase,
augmented with the exact stationary-phase massive-scalar dipole shift
Delta Psi_massive(f; Delta_alpha, f_c).
"""
import math
import os
import sys
import h5py
import numpy as np
from scipy.optimize import minimize
from scipy.signal import welch
from scipy.signal.windows import tukey

# Physical constants
T_SUN_S = 4.9254909476412675e-6  # G M_sun / c^3 [s]
C_KM_S = 299792.458
GAMMA_E = 0.5772156649015329

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")


def taylorf2_phase_3p5pn(
    freqs: np.ndarray,
    mc_det: float,
    eta: float,
    chi_eff: float,
    lambda_tilde: float = 0.0,
) -> np.ndarray:
    """3.5PN TaylorF2 inspiral phase (Buonanno et al. 2009; Wade et al. 2014)
    including 1.5PN/2.5PN aligned spin-orbit and 5PN tidal terms, up to (2 pi f t_c - phi_c).
    """
    eta = float(np.clip(eta, 0.02, 0.25))
    M_det = mc_det * (eta ** (-0.6))
    M_s = M_det * T_SUN_S
    v = (math.pi * M_s * freqs) ** (1.0 / 3.0)
    logv = np.log(v)

    # Point-particle 0PN..3.5PN coefficients
    phi0 = 1.0
    phi2 = 3715.0 / 756.0 + (55.0 / 9.0) * eta
    # 1.5PN point-particle + leading aligned spin-orbit (symmetric approximation chi_s ~ chi_eff)
    beta_15 = (113.0 / 3.0 - (76.0 / 3.0) * eta) * chi_eff
    phi3 = -16.0 * math.pi + beta_15

    # 2PN point-particle + leading quadrupole-monopole / spin-spin approximation
    sigma_2 = (-81.0 / 8.0 + 40.0 * eta) * (chi_eff ** 2)
    phi4 = 15293365.0 / 508032.0 + (27145.0 / 504.0) * eta + (3085.0 / 72.0) * (eta ** 2) + sigma_2

    # 2.5PN + spin-orbit 2.5PN
    beta_25 = ((-732985.0 / 2268.0) - (24260.0 / 81.0) * eta - (340.0 / 9.0) * (eta ** 2)) * chi_eff
    phi5_log = (38645.0 / 756.0 - (65.0 / 9.0) * eta) * math.pi + beta_25 * 0.25
    phi5 = phi5_log * (1.0 + 3.0 * logv)

    # 3PN
    phi6 = (
        11583231236531.0 / 4694215680.0
        - (640.0 / 3.0) * (math.pi ** 2)
        - (6848.0 / 21.0) * (GAMMA_E + np.log(4.0 * v))
        + (-15737765635.0 / 3048192.0 + (2255.0 / 12.0) * (math.pi ** 2)) * eta
        + (76055.0 / 1728.0) * (eta ** 2)
        - (127825.0 / 1296.0) * (eta ** 3)
    )

    # 3.5PN
    phi7 = (
        77096675.0 / 254016.0
        + (378515.0 / 1512.0) * eta
        - (74045.0 / 756.0) * (eta ** 2)
    ) * math.pi

    pref = 3.0 / (128.0 * eta * (v ** 5))
    psi = pref * (
        phi0
        + phi2 * (v ** 2)
        + phi3 * (v ** 3)
        + phi4 * (v ** 4)
        + phi5 * (v ** 5)
        + phi6 * (v ** 6)
        + phi7 * (v ** 7)
    )

    # Leading 5PN tidal phase (Flanagan & Hinderer 2008; Wade et al. 2014)
    if lambda_tilde != 0.0:
        psi = psi - (39.0 / (8.0 * eta)) * lambda_tilde * (v ** 5)

    return psi


def massive_dipole_unit_phase(
    freqs: np.ndarray,
    mc_det: float,
    eta: float,
    f_c_hz: float,
) -> np.ndarray:
    """Exact SPA massive-scalar dipole phase per unit (Delta_alpha)^2, i.e.
    Delta Psi_massive(f) = (Delta_alpha)^2 * massive_dipole_unit_phase(f).
    Matches family1_massive_scalar_ea.massive_dipole_phase to machine precision.
    """
    eta = float(np.clip(eta, 0.02, 0.25))
    M_det = mc_det * (eta ** (-0.6))
    M_s = M_det * T_SUN_S
    Mc_s = mc_det * T_SUN_S
    f = np.asarray(freqs, dtype=float)
    v = (math.pi * M_s * f) ** (1.0 / 3.0)
    f_dot_gr = (96.0 / 5.0) * (math.pi ** (8.0 / 3.0)) * (Mc_s ** (5.0 / 3.0)) * (f ** (11.0 / 3.0))

    if f_c_hz <= 0.0:
        # Exact analytic massless -1PN limit: -5 / (7168 * eta * v^7)
        return -5.0 / (7168.0 * eta * (v ** 7))

    mask = f > f_c_hz
    phase_space = np.zeros_like(f)
    if np.any(mask):
        phase_space[mask] = (1.0 - (f_c_hz / f[mask]) ** 2) ** 1.5

    B_unit = 5.0 / 96.0
    d2_dpsi = -(2.0 * math.pi / f_dot_gr) * (B_unit / (v ** 2)) * phase_space

    f_rev = f[::-1]
    y_rev = d2_dpsi[::-1]
    df_rev = np.diff(f_rev)
    first = np.zeros_like(f_rev)
    first[1:] = np.cumsum(0.5 * (y_rev[:-1] + y_rev[1:]) * df_rev)
    second = np.zeros_like(f_rev)
    second[1:] = np.cumsum(0.5 * (first[:-1] + first[1:]) * df_rev)
    return second[::-1]


def load_gwosc_strain_segment(
    hdf5_path: str,
    t_center: float,
    duration_s: float,
    post_merger_s: float = 4.0,
    psd_offset_s: float = None,
    psd_duration_s: float = 1024.0,
    glitch_gate: tuple = None,
    f_low: float = 23.0,
    f_high: float = 1024.0,
) -> dict:
    """Load real GWOSC strain segment ending at t_center + post_merger_s,
    compute real median-averaged Welch PSD from off-source data in the same file,
    and return frequency-domain data d(f), PSD S_n(f), and metadata.
    """
    with h5py.File(hdf5_path, "r") as f:
        st = f["strain/Strain"]
        t0_file = float(st.attrs["Xstart"])
        dt = float(st.attrs["Xspacing"])
        fs = 1.0 / dt
        n_total = int(st.shape[0])

        t_end = t_center + post_merger_s
        t_start = t_end - duration_s
        i_start = int(round((t_start - t0_file) * fs))
        n_seg = int(round(duration_s * fs))
        if i_start < 0 or i_start + n_seg > n_total:
            raise ValueError(f"Requested segment [{t_start}, {t_end}] outside file [{t0_file}, {t0_file + n_total*dt}]")
        seg = np.array(st[i_start : i_start + n_seg], dtype=np.float64)
        seg_t0 = t0_file + i_start * dt

        # Optional time-domain inverse-Tukey glitch gate (used for GW170817 L1 glitch at t_c - 1.1 s)
        if glitch_gate is not None:
            g_center, g_half_width = glitch_gate
            t_arr = seg_t0 + np.arange(n_seg) * dt
            mask_g = np.abs(t_arr - g_center) <= g_half_width
            idx_g = np.where(mask_g)[0]
            if len(idx_g) > 4:
                win_g = 1.0 - tukey(len(idx_g), alpha=0.5)
                seg[idx_g] *= win_g

        # Off-source real strain for median-averaged Welch PSD
        if psd_offset_s is None:
            # Choose whichever side has more room
            if (t_start - 64.0) - t0_file >= psd_duration_s:
                psd_t0 = t_start - 64.0 - psd_duration_s
            else:
                psd_t0 = t_end + 64.0
        else:
            psd_t0 = t_center + psd_offset_s

        p_start = int(round((psd_t0 - t0_file) * fs))
        n_psd = int(round(psd_duration_s * fs))
        p_start = max(0, min(p_start, n_total - n_psd))
        psd_strain = np.array(st[p_start : p_start + n_psd], dtype=np.float64)

    # Median-averaged Welch PSD (4 s segments -> 0.25 Hz resolution, robust against glitches)
    nperseg = int(round(4.0 * fs))
    f_w, psd_w = welch(
        psd_strain,
        fs=fs,
        window="hann",
        nperseg=nperseg,
        noverlap=nperseg // 2,
        average="median",
    )

    # Windowed rFFT of analysis segment
    seg = seg - np.mean(seg)
    alpha_win = min(0.1, 4.0 / duration_s)
    win = tukey(n_seg, alpha=alpha_win)
    d_tilde = np.fft.rfft(seg * win) * dt
    freqs = np.fft.rfftfreq(n_seg, d=dt)
    df = freqs[1] - freqs[0]

    # Interpolate PSD onto analysis frequency grid
    psd_interp = np.interp(freqs, f_w, psd_w)
    band = (freqs >= f_low) & (freqs <= f_high) & np.isfinite(psd_interp) & (psd_interp > 0.0)

    return {
        "hdf5_path": hdf5_path,
        "seg_t0": seg_t0,
        "duration_s": duration_s,
        "dt": dt,
        "fs": fs,
        "df": df,
        "freqs": freqs,
        "d_tilde": d_tilde,
        "psd": psd_interp,
        "band": band,
        "f_low": f_low,
        "f_high": f_high,
        "t_center_rel": t_center - seg_t0,
    }


def matched_filter_snr_single(
    det_data: dict,
    mc_det: float,
    eta: float,
    chi_eff: float,
    lambda_tilde: float = 0.0,
    delta_alpha_sq: float = 0.0,
    f_c_hz: float = 0.0,
    t_window_s: float = 0.15,
    t_target_rel: float = None,
) -> tuple:
    """Compute exact complex matched-filter SNR maximized over (amplitude, phase, t_c)
    within +/- t_window_s of t_target_rel via zero-padded IFFT.
    Returns (max_snr, best_t_rel, best_phase).
    """
    freqs = det_data["freqs"]
    band = det_data["band"]
    f_b = freqs[band]
    df = det_data["df"]
    psd_b = det_data["psd"][band]
    d_b = det_data["d_tilde"][band]

    # Cut off at ISCO
    M_det = mc_det * (eta ** (-0.6))
    f_isco = 1.0 / (6.0 ** 1.5 * math.pi * M_det * T_SUN_S)
    m_isco = f_b <= f_isco
    if np.sum(m_isco) < 20:
        return 0.0, det_data["t_center_rel"], 0.0

    f_use = f_b[m_isco]
    psd_use = psd_b[m_isco]
    d_use = d_b[m_isco]

    amp = f_use ** (-7.0 / 6.0)
    psi = taylorf2_phase_3p5pn(f_use, mc_det, eta, chi_eff, lambda_tilde=lambda_tilde)
    if delta_alpha_sq != 0.0:
        psi = psi + delta_alpha_sq * massive_dipole_unit_phase(f_use, mc_det, eta, f_c_hz)

    h_unit = amp * np.exp(-1j * psi)
    sigma_sq = 4.0 * df * np.sum((amp ** 2) / psd_use)
    if sigma_sq <= 0.0:
        return 0.0, det_data["t_center_rel"], 0.0
    sigma = math.sqrt(sigma_sq)

    # Full positive-frequency correlation array for IFFT -> exact t_c search
    n_rfft = len(freqs)
    n_time = 2 * (n_rfft - 1)
    integrand = np.zeros(n_rfft, dtype=np.complex128)
    idx_band = np.where(band)[0][m_isco]
    integrand[idx_band] = d_use * np.conj(h_unit) / psd_use

    # z(t) = 4 df sum_k (d_k h*_k / S_k) exp(+2 pi i f_k t)
    # np.fft.ifft computes (1/N) sum_k X_k exp(+2 pi i k n / N)
    # Since df = 1/(N dt) = fs / N, 4 * df * N = 4 * fs
    z_t = (4.0 / (det_data["dt"] * sigma)) * np.fft.ifft(integrand, n=n_time)

    t_ref = det_data["t_center_rel"] if t_target_rel is None else t_target_rel
    i_center = int(round(t_ref / det_data["dt"]))
    half_n = int(round(t_window_s / det_data["dt"]))
    i0 = max(0, i_center - half_n)
    i1 = min(n_time, i_center + half_n + 1)
    abs_z = np.abs(z_t[i0:i1])
    k_best = int(np.argmax(abs_z))
    idx_best = i0 + k_best

    # Parabolic sub-sample refinement around peak
    if 0 < idx_best < n_time - 1:
        y0, y1, y2 = abs(z_t[idx_best - 1]), abs(z_t[idx_best]), abs(z_t[idx_best + 1])
        denom = (y0 - 2.0 * y1 + y2)
        delta = 0.5 * (y0 - y2) / denom if abs(denom) > 1e-12 else 0.0
        delta = float(np.clip(delta, -0.5, 0.5))
        snr_peak = float(y1 - 0.25 * (y0 - y2) * delta)
        t_best = (idx_best + delta) * det_data["dt"]
    else:
        snr_peak = float(abs_z[k_best])
        t_best = idx_best * det_data["dt"]

    phase_best = float(np.angle(z_t[idx_best]))
    return snr_peak, t_best, phase_best


def profile_log_likelihood_event(
    det_list: list,
    init_params: dict,
    delta_alpha_sq: float,
    f_c_hz: float,
    t_window_s: float = 0.15,
    maxiter: int = 120,
    thorough: bool = False,
) -> dict:
    """Profile exact frequency-domain Whittle log-likelihood over
    (Mc_det, eta, chi_eff) plus analytic maximization over (A, phi_c, t_c)
    for a given (delta_alpha_sq, f_c_hz).
    """
    mc0 = init_params["mc_det"]
    eta0 = init_params["eta"]
    chi0 = init_params["chi_eff"]
    lam_t = init_params.get("lambda_tilde", 0.0)
    mc_span = init_params.get("mc_span", 0.008)
    eta_bounds = init_params.get("eta_bounds", (0.12, 0.25))
    chi_bounds = init_params.get("chi_bounds", (-0.5, 0.5))

    def neg_logL(x):
        mc = mc0 + x[0] * 1e-4
        eta = eta0 + x[1] * 0.01
        chi = chi0 + x[2] * 0.02
        if abs(mc - mc0) > mc_span or not (eta_bounds[0] <= eta <= eta_bounds[1]) or not (chi_bounds[0] <= chi <= chi_bounds[1]):
            return 1e6
        snr_sq_tot = 0.0
        for det in det_list:
            snr, _, _ = matched_filter_snr_single(
                det, mc, eta, chi,
                lambda_tilde=lam_t,
                delta_alpha_sq=delta_alpha_sq,
                f_c_hz=f_c_hz,
                t_window_s=t_window_s,
            )
            snr_sq_tot += snr * snr
        return -0.5 * snr_sq_tot

    x_start = np.array([0.0, 0.0, 0.0])
    if thorough:
        r1 = minimize(
            neg_logL, x0=x_start, method="Powell",
            options={"maxiter": max(200, maxiter), "xtol": 1e-3, "ftol": 1e-4},
        )
        x_start = r1.x
    res = minimize(
        neg_logL,
        x0=x_start,
        method="Nelder-Mead",
        options={"maxiter": maxiter, "xatol": 1e-3, "fatol": 1e-4},
    )
    mc_b = mc0 + res.x[0] * 1e-4
    eta_b = float(np.clip(eta0 + res.x[1] * 0.01, eta_bounds[0], eta_bounds[1]))
    chi_b = float(np.clip(chi0 + res.x[2] * 0.02, chi_bounds[0], chi_bounds[1]))
    per_det = []
    snr_sq_tot = 0.0
    for det in det_list:
        snr, t_b, ph_b = matched_filter_snr_single(
            det, mc_b, eta_b, chi_b,
            lambda_tilde=lam_t,
            delta_alpha_sq=delta_alpha_sq,
            f_c_hz=f_c_hz,
            t_window_s=t_window_s,
        )
        per_det.append({"snr": snr, "t_gps": det["seg_t0"] + t_b, "phase": ph_b})
        snr_sq_tot += snr * snr

    return {
        "logL": 0.5 * snr_sq_tot,
        "network_snr": math.sqrt(snr_sq_tot),
        "mc_det": mc_b,
        "eta": eta_b,
        "chi_eff": chi_b,
        "per_det": per_det,
    }


def compute_da2_profile_curve(
    det_list: list,
    gr_fit: dict,
    init_params: dict,
    f_c_hz: float,
    da_grid: np.ndarray,
    t_window_s: float = 0.15,
    maxiter: int = 70,
) -> dict:
    """Compute exact real-strain profile log-likelihood Delta ln L(da^2; f_c)
    across a grid of |Delta_alpha| values, plus Bayes factor ln B_massive_GR
    (with uniform prior on da^2 in [0, da_max^2]) and 90%/95% CL upper bounds on |Delta_alpha|.
    """
    logL_gr = gr_fit["logL"]
    warm_init = dict(init_params)
    warm_init["mc_det"] = gr_fit["mc_det"]
    warm_init["eta"] = gr_fit["eta"]
    warm_init["chi_eff"] = gr_fit["chi_eff"]

    da2_vals = []
    dlogL_vals = []
    for da in da_grid:
        da2 = float(da * da)
        if da2 == 0.0:
            da2_vals.append(0.0)
            dlogL_vals.append(0.0)
            continue
        fit = profile_log_likelihood_event(
            det_list, warm_init, delta_alpha_sq=da2, f_c_hz=f_c_hz,
            t_window_s=t_window_s, maxiter=maxiter,
        )
        dlogL = fit["logL"] - logL_gr
        da2_vals.append(da2)
        dlogL_vals.append(dlogL)
        # Warm-start next point if still close to peak
        if dlogL > -30.0:
            warm_init["mc_det"] = fit["mc_det"]
            warm_init["eta"] = fit["eta"]
            warm_init["chi_eff"] = fit["chi_eff"]

    da2_arr = np.array(da2_vals, dtype=float)
    dl_arr = np.array(dlogL_vals, dtype=float)

    # Fine interpolation in da^2 for posterior normalization, CL bounds, and Bayes factor
    da2_fine = np.linspace(0.0, float(da2_arr[-1]), 2000)
    dl_fine = np.interp(da2_fine, da2_arr, dl_arr)
    dl_max = float(np.max(dl_fine))
    like = np.exp(np.clip(dl_fine - dl_max, -700.0, 0.0))
    # Bayes factor under uniform prior on da^2 in [0, da2_max]
    integral = float(np.trapezoid(like, da2_fine))
    prior_width = float(da2_fine[-1] - da2_fine[0])
    ln_bf = dl_max + math.log(max(integral / prior_width, 1e-300))

    # Cumulative posterior on da^2 >= 0 -> 90% and 95% CL upper bounds on |Delta_alpha|
    cdf = np.zeros_like(da2_fine)
    cdf[1:] = np.cumsum(0.5 * (like[:-1] + like[1:]) * np.diff(da2_fine))
    if cdf[-1] > 0.0:
        cdf /= cdf[-1]
    da2_90 = float(np.interp(0.90, cdf, da2_fine))
    da2_95 = float(np.interp(0.95, cdf, da2_fine))

    return {
        "f_c_hz": float(f_c_hz),
        "lambda_phi_km": float(C_KM_S / (math.pi * f_c_hz)) if f_c_hz > 0.0 else float("inf"),
        "da_grid": [float(x) for x in da_grid],
        "da2_grid": [float(x) for x in da2_arr],
        "dlogL_grid": [float(x) for x in dl_arr],
        "max_dlogL": float(np.max(dl_arr)),
        "ln_B_massive_GR": float(ln_bf),
        "da_90_cl": math.sqrt(da2_90),
        "da_95_cl": math.sqrt(da2_95),
        "da2_90_cl": da2_90,
        "da2_95_cl": da2_95,
    }


def load_all_three_events() -> dict:
    """Load real GWOSC strain segments and real Welch PSDs for GW170817, GW190425, GW230529."""
    gw17_h1 = load_gwosc_strain_segment(
        os.path.join(DATA_DIR, "H-H1_GWOSC_O2_4KHZ_R1-1187008512-4096.hdf5"),
        t_center=1187008882.43, duration_s=128.0, post_merger_s=4.0,
        psd_offset_s=120.0, psd_duration_s=1024.0,
        f_low=25.0, f_high=1024.0,
    )
    gw17_l1 = load_gwosc_strain_segment(
        os.path.join(DATA_DIR, "L-L1_GWOSC_O2_4KHZ_R1-1187008512-4096.hdf5"),
        t_center=1187008882.43, duration_s=128.0, post_merger_s=4.0,
        psd_offset_s=120.0, psd_duration_s=1024.0,
        glitch_gate=(1187008882.43 - 1.10, 0.20),
        f_low=25.0, f_high=1024.0,
    )
    gw19_l1 = load_gwosc_strain_segment(
        os.path.join(DATA_DIR, "L-L1_GWOSC_O3a_4KHZ_R1-1240211456-4096.hdf5"),
        t_center=1240215503.01, duration_s=128.0, post_merger_s=4.0,
        psd_offset_s=-1300.0, psd_duration_s=1024.0,
        f_low=20.0, f_high=1024.0,
    )
    gw23_l1 = load_gwosc_strain_segment(
        os.path.join(DATA_DIR, "L-L1_GWOSC_O4a_4KHZ_R1-1369415680-4096.hdf5"),
        t_center=1369419318.745, duration_s=64.0, post_merger_s=4.0,
        psd_offset_s=-1300.0, psd_duration_s=1024.0,
        f_low=20.0, f_high=1024.0,
    )
    return {
        "GW170817": {
            "detectors": [gw17_h1, gw17_l1],
            "init": {
                "mc_det": 1.1975,
                "eta": 0.248,
                "chi_eff": 0.005,
                "lambda_tilde": 300.0,
                "mc_span": 0.006,
                "eta_bounds": (0.20, 0.25),
                "chi_bounds": (-0.15, 0.15),
            },
        },
        "GW190425": {
            "detectors": [gw19_l1],
            "init": {
                "mc_det": 1.4868,
                "eta": 0.248,
                "chi_eff": 0.015,
                "lambda_tilde": 100.0,
                "mc_span": 0.010,
                "eta_bounds": (0.18, 0.25),
                "chi_bounds": (-0.25, 0.35),
            },
        },
        "GW230529_181500": {
            "detectors": [gw23_l1],
            "init": {
                "mc_det": 2.0260,
                "eta": 0.202,
                "chi_eff": -0.10,
                "lambda_tilde": 0.0,
                "mc_span": 0.015,
                "eta_bounds": (0.14, 0.25),
                "chi_bounds": (-0.45, 0.25),
            },
        },
    }


if __name__ == "__main__":
    evts = load_all_three_events()
    for name, ed in evts.items():
        fit = profile_log_likelihood_event(ed["detectors"], ed["init"], 0.0, 0.0, maxiter=200, thorough=True)
        print(f"[LOCK-ON] {name}: network_SNR={fit['network_snr']:.3f}, "
              f"Mc_det={fit['mc_det']:.5f}, eta={fit['eta']:.4f}, chi_eff={fit['chi_eff']:.4f}")
        for i, pd in enumerate(fit["per_det"]):
            print(f"   det[{i}]: SNR={pd['snr']:.3f}, t_gps={pd['t_gps']:.4f}")
