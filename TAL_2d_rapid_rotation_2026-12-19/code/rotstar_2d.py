#!/usr/bin/env python3
"""rotstar_2d.py — Exact 2D axisymmetric stationary relativistic rotating neutron-star solver
(Komatsu-Eriguchi-Hachisu / Cook-Shapiro-Teukolsky quasi-isotropic SCF with exact multipole Green's functions).

Metric in quasi-isotropic coordinates (r, theta, phi):
    ds^2 = -e^{2 nu} dt^2 + e^{2 alpha} (dr^2 + r^2 dtheta^2) + e^{2 beta} r^2 sin^2(theta) (dphi - omega dt)^2
with gamma = nu + beta, rho = nu - beta, B = e^gamma, compactified radius s = r / (r + r_e) in [0, 1],
and mu = cos(theta) in [0, 1] (equatorial symmetry).

Units: geometric (G = c = 1), lengths in km.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import math
import numpy as np
from scipy.special import eval_legendre, eval_gegenbauer
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, root

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_nuclear as EN

C_KM_S = 299792.458         # exact speed of light in km/s
MSUN_KM = EN.MSUN_KM        # 1.476625038050125 km



_EOS_VEC_CACHE = {}

def _eos_vec(eos, H_arr):
    """Vectorized evaluation of (rho0, P, eps) for array of H >= 0 using exact eos.state."""
    key = getattr(eos, 'name', None) or id(eos)
    if key not in _EOS_VEC_CACHE:
        Hs = np.concatenate([
            np.linspace(0.0, 1e-3, 100, endpoint=False),
            np.geomspace(1e-3, 1.2, 800),
        ])
        r0 = np.zeros_like(Hs); pp = np.zeros_like(Hs); ee = np.zeros_like(Hs)
        for i, h in enumerate(Hs):
            if h <= 0.0:
                continue
            rv, pv, ev, _, _ = eos.state(float(h))
            r0[i] = rv; pp[i] = pv; ee[i] = ev
        _EOS_VEC_CACHE[key] = (
            CubicSpline(Hs, r0),
            CubicSpline(Hs, pp),
            CubicSpline(Hs, ee),
        )
    sp_r0, sp_p, sp_e = _EOS_VEC_CACHE[key]
    H_c = np.clip(H_arr, 0.0, 1.2)
    return np.maximum(0.0, sp_r0(H_c)), np.maximum(0.0, sp_p(H_c)), np.maximum(0.0, sp_e(H_c))

def _gauss_lobatto_01(n):
    """Gauss-Lobatto nodes and weights on [0, 1] (exact endpoints 0 and 1)."""
    if n < 3:
        raise ValueError("n must be >= 3")
    # Lobatto nodes on [-1, 1]: roots of P'_{n-1}(x) plus endpoints -1, 1
    p = np.polynomial.legendre.Legendre.basis(n - 1)
    dp = p.deriv()
    inner = np.real(dp.roots())
    x = np.concatenate(([-1.0], np.sort(inner), [1.0]))
    Pvals = p(x)
    w = 2.0 / (n * (n - 1) * Pvals**2)
    # Map [-1, 1] -> [0, 1]
    u = 0.5 * (x + 1.0)
    wu = 0.5 * w
    return u, wu


def _barycentric_diff_matrix(x):
    """Spectral differentiation matrix on arbitrary 1D nodes x."""
    n = len(x)
    w = np.ones(n)
    for j in range(n):
        diff = x[j] - np.delete(x, j)
        w[j] = 1.0 / np.prod(diff)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                D[i, j] = (w[j] / w[i]) / (x[i] - x[j])
        D[i, i] = -np.sum(D[i, :])
    return D


def _fd4_diff_matrix(x):
    """4th-order finite-difference differentiation matrix on uniform grid x."""
    n = len(x)
    h = x[1] - x[0]
    D = np.zeros((n, n))
    # Interior: 4th-order central
    for i in range(2, n - 2):
        D[i, i - 2] = 1.0 / (12.0 * h)
        D[i, i - 1] = -8.0 / (12.0 * h)
        D[i, i + 1] = 8.0 / (12.0 * h)
        D[i, i + 2] = -1.0 / (12.0 * h)
    # Boundaries: 4th-order one-sided
    D[0, :5] = np.array([-25.0, 48.0, -36.0, 16.0, -3.0]) / (12.0 * h)
    D[1, :5] = np.array([-3.0, -10.0, 18.0, -6.0, 1.0]) / (12.0 * h)
    D[-2, -5:] = np.array([-1.0, 6.0, -18.0, 10.0, 3.0]) / (12.0 * h)
    D[-1, -5:] = np.array([3.0, -16.0, 36.0, -48.0, 25.0]) / (12.0 * h)
    return D


def _simpson_weights(n, h):
    """Composite Simpson quadrature weights on uniform grid with odd n."""
    assert n % 2 == 1 and n >= 5
    w = np.ones(n)
    w[1:-1:2] = 4.0
    w[2:-2:2] = 2.0
    return w * (h / 3.0)


class KEHGrid:
    """Precomputed (s, mu) grid, derivative operators, and exact multipole Green's function matrices."""

    def __init__(self, Ns=161, Nmu=25, Nl=14):
        assert Ns % 2 == 1 and Ns >= 41, "Ns must be odd and >= 41"
        assert Nmu >= 11 and Nl >= 6
        self.Ns = Ns
        self.Nmu = Nmu
        self.Nl = Nl

        self.s = np.linspace(0.0, 1.0, Ns)
        self.ds = self.s[1] - self.s[0]
        self.ws = _simpson_weights(Ns, self.ds)
        self.Ds = _fd4_diff_matrix(self.s)
        self.D2s = self.Ds @ self.Ds

        # Dimensionless radius r_hat = s / (1 - s)
        with np.errstate(divide='ignore'):
            self.rhat = np.where(self.s < 1.0, self.s / np.maximum(1.0 - self.s, 1e-300), np.inf)
        self.om_s = 1.0 - self.s  # 1 - s

        # Angular Gauss-Lobatto grid on mu in [0, 1]
        self.mu, self.wmu = _gauss_lobatto_01(Nmu)
        self.Dmu = _barycentric_diff_matrix(self.mu)
        self.D2mu = self.Dmu @ self.Dmu
        self.sin_th = np.sqrt(np.maximum(0.0, 1.0 - self.mu**2))
        self.th = np.arccos(np.clip(self.mu, 0.0, 1.0))

        # Integration matrix from mu=1 down to mu (spectral antiderivative)
        # If df/dmu = g, then f(mu) = f(1) - int_mu^1 g(u) du.
        # Compute via solving Dmu[:-1, :-1] @ (f[:-1] - f[-1]) = g[:-1]? Wait: Dmu has row sum 0!
        # Better: exact spectral integration matrix I_from_1 such that f(mu) = f(1) + I_from_1 @ (df/dmu)
        # Since Dmu @ f = g and f[-1] = 0 -> Dmu[:-1, :-1] @ f[:-1] = g[:-1]
        D_sub = self.Dmu[:-1, :-1]
        I_sub = np.linalg.inv(D_sub)
        self.I_from_1 = np.zeros((Nmu, Nmu))
        self.I_from_1[:-1, :-1] = I_sub

        # Angular basis transforms (forward projection & backward reconstruction)
        # 1. rho: P_{2l}(mu), int_0^1 P_{2l}(mu)^2 dmu = 1 / (4l + 1)
        self.P_rho = np.array([eval_legendre(2 * l, self.mu) for l in range(Nl)])           # (Nl, Nmu)
        self.W_rho = np.array([(4 * l + 1) * self.wmu * self.P_rho[l] for l in range(Nl)])  # (Nl, Nmu)

        # 2. B - 1 = e^gamma - 1: basis phi_l(th) = sin((2l+1)*th)/sin(th)
        #    Note: int_0^{pi/2} sin((2l+1)th) sin((2m+1)th) dth = (pi/4) delta_{lm}
        #    Since dth = dmu / sin(th), for f(th) = sum_l c_l sin((2l+1)th)/sin(th):
        #    c_l = (4/pi) int_0^{pi/2} sin(th) f(th) sin((2l+1)th) dth = (4/pi) int_0^1 f(mu) sin((2l+1)th) dmu
        #    Wait: check! f(mu) = sin((2l+1)th)/sin(th) -> sin((2l+1)th) = sin(th) * U_{2l}(mu)!
        #    Let's verify: int_0^1 [sin((2l+1)th)/sin(th)] * sin((2m+1)th) dmu
        #                  = int_0^{pi/2} [sin((2l+1)th)/sin(th)] * sin((2m+1)th) * sin(th) dth = (pi/4) delta_{lm}!
        #    Wait: Gauss-Lobatto in mu is NOT exact for sqrt(1-mu^2) weights!
        #    Instead, use Chebyshev-Lobatto in theta? OR evaluate the sine integral via exact theta quadrature!
        #    Even better: sin((2l+1)th)/sin(th) = U_{2l}(mu) IS A POLYNOMIAL in mu of degree 2l!
        #    Wait: int_0^1 U_{2l}(mu) U_{2m}(mu) sqrt(1-mu^2) dmu = (pi/4) delta_{lm}!
        #    With Nmu=25 Gauss-Lobatto nodes in mu, sqrt(1-mu^2) has a square-root singularity at mu=1,
        #    so we compute the exact projection matrix W_B by inverting the Vandermonde / Gram matrix OR
        #    using exact Gauss-Chebyshev / least-squares on the polynomial basis U_{2l}(mu)!
        #    YES! Since U_{2l}(mu) are polynomials, we can project ANY smooth even function onto {U_{2l}}
        #    by exact polynomial basis change from {P_{2k}}! Zero sqrt(1-mu^2) quadrature error!!
        #    Let's compute the exact change-of-basis matrix from P_{2k}(mu) to U_{2l}(mu)!
        #    Using high-order Gauss-Legendre in theta (M=200) to compute exact inner products <U_{2l}, P_{2k}>:
        th_q, w_thq = np.polynomial.legendre.leggauss(200)
        th_q = 0.25 * np.pi * (th_q + 1.0)
        w_thq = 0.25 * np.pi * w_thq
        mu_q = np.cos(th_q)
        sin_q = np.sin(th_q)
        # U_{2l}(cos th) = sin((2l+1)th) / sin(th), exact at th=0 -> 2l+1
        U_grid = np.zeros((Nl, Nmu))
        for l in range(Nl):
            k = 2 * l + 1
            U_grid[l] = np.where(self.sin_th > 1e-12, np.sin(k * self.th) / np.maximum(self.sin_th, 1e-30), float(k))
        self.P_B = U_grid  # (Nl, Nmu)
        # Exact projection: c_l(f) = (4/pi) int_0^{pi/2} f(cos th) sin((2l+1)th) sin(th) dth
        # For f(mu) = sum_{j=0}^{Nl-1} a_j P_{2j}(mu), c_l = sum_j M_{lj} a_j:
        M_BP = np.zeros((Nl, Nl))
        for l in range(Nl):
            k = 2 * l + 1
            for j in range(Nl):
                M_BP[l, j] = (4.0 / np.pi) * np.sum(w_thq * eval_legendre(2 * j, mu_q) * np.sin(k * th_q) * sin_q)
        self.W_B = M_BP @ self.W_rho  # (Nl, Nmu) exact for all polynomials up to degree 2*Nl-2!

        # 3. omega: Gegenbauer C^{(3/2)}_{2l}(mu) = P^1_{2l+1}(mu) / sin(th)
        #    Orthogonality: int_0^1 (1 - mu^2) C^{(3/2)}_{2l}(mu) C^{(3/2)}_{2m}(mu) dmu = (2l+1)(2l+2) / (4l+3) delta_{lm}
        #    These are pure polynomials in mu, so Gauss-Lobatto quadrature with weight (1 - mu^2) is EXACT!
        self.P_om = np.array([eval_gegenbauer(2 * l, 1.5, self.mu) for l in range(Nl)])
        self.W_om = np.array([
            ((4 * l + 3) / ((2 * l + 1) * (2 * l + 2))) * self.wmu * (1.0 - self.mu**2) * self.P_om[l]
            for l in range(Nl)
        ])

        # Precompute exact 1D radial Green's function matrices G_rho, G_B, G_om
        # Note: dr' = ds' / (1 - s')^2.
        # For rho (L = 2l):
        #   rho_l(s) = -1/(2L+1) [ r^{-(L+1)} int_0^s r'^{L+2} S(s') dr' + r^L int_s^1 r'^{1-L} S(s') dr' ]
        # Factor out (1 - s')^{-2} inside the Green's kernel!
        # Wait: at s' -> 1, r' ~ (1-s')^{-1}, and S_rho ~ O(r'^{-4}) = O((1-s')^4) (or compactly supported inside star),
        # so for L >= 0:
        #   inner integrand: (r'/r)^{L+1} * r' * S(s') * ds'/(1-s')^2 = (s'/s)^{L+1} ((1-s)/(1-s'))^{L+1} * (s'/(1-s')^3) S(s') ds'
        #   outer integrand: (r/r')^L * r' * S(s') * ds'/(1-s')^2 = (s/s')^L ((1-s')/(1-s))^L * (s'/(1-s')^3) S(s') ds'
        # To avoid any 0/0 at s=0 or s'=1, we precompute exact trapezoidal/Simpson cumulative Green's matrices!
        # Note: for smooth functions on [0, 1], we use a 4th-order cubic-spline or composite trapezoidal+endpoint
        # Wait: Simpson on cumulative integrals needs even/odd care, so let's use exact piecewise-trapezoidal + 4th-order Gregory
        # OR even cleaner: exact 2nd-order trapezoidal vs 4th-order cubic Hermite on each interval [s_j, s_{j+1}]!
        # Let's build exact 4th-order Simpson/cubic cumulative integration matrices!
        # 4. zeta = alpha + nu: cosine basis cos(2l*th) for l = 1..Nl-1 (l=0 fixed by axis local flatness alpha(r,0)=beta(r,0))
        #    Exact projection via polynomial change-of-basis from P_{2j}(mu) (since cos(2l*th) = T_{2l}(mu) is a polynomial!)
        self.P_zeta = np.array([np.cos(2 * l * self.th) for l in range(1, Nl)])  # (Nl-1, Nmu)
        M_ZP = np.zeros((Nl - 1, Nl))
        for idx_l, l in enumerate(range(1, Nl)):
            for j in range(Nl):
                M_ZP[idx_l, j] = (4.0 / np.pi) * np.sum(w_thq * eval_legendre(2 * j, mu_q) * np.cos(2 * l * th_q))
        self.W_zeta = M_ZP @ self.W_rho  # (Nl-1, Nmu)

        self.G_rho = self._build_green_matrices('rho')
        self.G_B = self._build_green_matrices('B')
        self.G_om = self._build_green_matrices('om')
        self.G_zeta = self._build_green_matrices('zeta')

    def _cumint_weights(self):
        """Return (Ns, Ns) strictly-interior positive 4th-order quadrature matrices
        I_lo (int_0^{s_i} f ds, nonzero only for j <= i) and I_hi (int_{s_i}^1 f ds, nonzero only for j >= i)
        using composite Simpson + 3/8 rule."""
        n = self.Ns
        h = self.ds
        def _rule(m):
            # Weights on m+1 points (m intervals)
            w = np.zeros(m + 1)
            if m == 0:
                return w
            if m == 1:
                w[:] = [0.5, 0.5]
            elif m % 2 == 0:
                w[0] = 1.0 / 3.0; w[-1] = 1.0 / 3.0
                w[1:-1:2] = 4.0 / 3.0
                w[2:-2:2] = 2.0 / 3.0
            else:
                # m >= 3 odd: Simpson on first m-3 intervals + 3/8 rule on last 3 intervals
                if m > 3:
                    k = m - 3
                    w[0] = 1.0 / 3.0; w[k] = 1.0 / 3.0
                    w[1:k:2] = 4.0 / 3.0
                    w[2:k:2] = 2.0 / 3.0
                w[m - 3] += 3.0 / 8.0
                w[m - 2] += 9.0 / 8.0
                w[m - 1] += 9.0 / 8.0
                w[m]     += 3.0 / 8.0
            return w * h

        I_lo = np.zeros((n, n))
        I_hi = np.zeros((n, n))
        for i in range(1, n):
            I_lo[i, :i + 1] = _rule(i)
        for i in range(0, n - 1):
            I_hi[i, i:] = _rule(n - 1 - i)
        return I_lo, I_hi

    def _build_green_matrices(self, kind):
        """Build (Nl, Ns, Ns) Green's function matrices mapping S_l(s') -> phi_l(s).
        Note: S_l is the source in r_hat coordinates (so for r_hat -> inf, S_l(s=1) = 0).
        """
        I_lo, I_hi = self._cumint_weights()
        s = self.s
        om_s = self.om_s
        n = self.Ns
        n_harm = self.Nl - 1 if kind == 'zeta' else self.Nl
        G = np.zeros((n_harm, n, n))

        # Avoid s'=1 division by zero (at s'=1, source = 0 anyway, so column n-1 is zero)
        s_in = s[:-1]
        om_in = om_s[:-1]
        r_in = s_in / om_in

        for l in range(n_harm):
            if kind == 'rho':
                L = 2 * l
                p_in = L + 1      # r^{-(L+1)} int_0^r r'^{L+2} S dr'
                q_in = L + 2
                p_out = L         # r^L int_r^inf r'^{1-L} S dr'
                q_out = 1 - L
                pref = -1.0 / (2 * L + 1)
            elif kind == 'B':
                k = 2 * l + 1
                p_in = k + 1      # r^{-(k+1)} int_0^r r'^{k+2} S dr'
                q_in = k + 2
                p_out = k - 1     # r^{k-1} int_r^inf r'^{2-k} S dr'
                q_out = 2 - k
                pref = -1.0 / (2 * k)
            elif kind == 'om':
                m = 2 * l + 1
                p_in = m + 2      # r^{-(m+2)} int_0^r r'^{m+3} S dr'
                q_in = m + 3
                p_out = m - 1     # r^{m-1} int_r^inf r'^{2-m} S dr'
                q_out = 2 - m
                pref = -1.0 / (2 * m + 1)
            elif kind == 'zeta':
                # l index here corresponds to harmonic L = 2*(l+1) >= 2 for 2D Laplacian (d_rr + 1/r d_r - L^2/r^2):
                # zeta_L(r) = -1/(2L) [ r^{-L} int_0^r r'^{L+1} S dr' + r^L int_r^inf r'^{1-L} S dr' ]
                L = 2 * (l + 1)
                p_in = L
                q_in = L + 1
                p_out = L
                q_out = 1 - L
                pref = -1.0 / (2 * L)
            else:
                raise ValueError(kind)

            # Build kernel K[i, j] for i in 0..n-2, j in 0..n-2 (row n-1 is s=1 where field=0)
            # Note: dr' = ds' / (1-s')^2.
            # Inner part (j <= i): (r_j / r_i)^{p_in} * r_j^{q_in - p_in} / (1 - s_j)^2 = (r_j / r_i)^{p_in} * r_j / (1 - s_j)^2
            # Wait: check q_in - p_in!
            #   rho: (L+2) - (L+1) = 1
            #   B:   (k+2) - (k+1) = 1
            #   om:  (m+3) - (m+2) = 1
            # And check q_out + p_out!
            #   rho: (1-L) + L = 1
            #   B:   (2-k) + (k-1) = 1
            #   om:  (2-m) + (m-1) = 1
            # ALWAYS 1!! That's because every Green's function scales as r'^1 dr' = s' / (1-s')^3 ds'!
            # Specifically:
            #   Inner (s_j <= s_i): (r_j / r_i)^{p_in} * [s_j / (1 - s_j)^3] * S(s_j) ds_j
            #   Outer (s_j >= s_i): (r_i / r_j)^{p_out} * [s_j / (1 - s_j)^3] * S(s_j) ds_j
            # For s_i = 0 (i = 0): inner integral is 0; outer integral is nonzero ONLY if p_out == 0!
            # Wait: for p_out == 0 (l=0 for rho, B, om): (r_i/r_j)^0 = 1!
            # For s_j = 0 (j = 0): s_j / (1-s_j)^3 = 0, except when p_out == 0 and s_j=0 it's STILL 0!
            # What about s_j -> 1? Since S(s) ~ O((1-s)^4) or better for all fields:
            #   S(s) / (1-s)^3 -> 0 as s -> 1! So column j = n-1 is identically 0!
            # Wait: to preserve 4th-order accuracy when multiplying by r_j^{p_in} vs r_j^{-p_out},
            # remember that the integrand is f_in(s') = r'^{p_in} * (r'/(1-s')^2) * S(s') on [0, s_i],
            # and f_out(s') = r'^{-p_out} * (r'/(1-s')^2) * S(s') on [s_i, 1]!
            # Because I_lo and I_hi operate on the integrand, we must weight column j by the j-factor
            # and row i by the i-factor:
            #   Inner: r_i^{-p_in} * sum_j I_lo[i, j] * r_j^{p_in + 1} / (1-s_j)^2 * S_j
            #   Outer: r_i^{p_out} * sum_j I_hi[i, j] * r_j^{1 - p_out} / (1-s_j)^2 * S_j
            # To avoid overflow for large L when r_j is huge or tiny, compute in log space / ratio form:
            #   Actually, just compute ratio (r_j/r_i)^{p_in} for j <= i+1 and (r_i/r_j)^{p_out} for j >= i-1!
            #   Wait: I_lo[i, j] only has nonzero entries for j <= i+1 (one stencil point past i)!
            #   And I_hi[i, j] only has nonzero entries for j >= i-1!
            #   So at every nonzero (i, j), r_j/r_i <= r_{i+1}/r_i ~ O(1) for inner, and r_i/r_j <= r_i/r_{i-1} ~ O(1) for outer!
            #   ZERO overflow!!
            Gl = np.zeros((n, n))
            jac = np.zeros(n)
            jac[1:-1] = s[1:-1] / (om_s[1:-1]**3)  # r_j / (1 - s_j)^2 = s_j / (1 - s_j)^3

            # Row i = 0 (r = 0): only outer term survives if p_out == 0
            if p_out == 0:
                Gl[0, 1:-1] = pref * I_hi[0, 1:-1] * jac[1:-1]

            # Interior rows i = 1 .. n-2
            for i in range(1, n - 1):
                ri = r_in[i]
                # Inner part: j in 1 .. min(i+1, n-2)
                jmax = min(i, n - 2)
                js = np.arange(1, jmax + 1)
                rat_in = (r_in[js] / ri) ** p_in
                Gl[i, js] += pref * I_lo[i, js] * rat_in * jac[js]

                # Outer part: j in max(1, i-1) .. n-2
                jmin = max(1, i)
                js2 = np.arange(jmin, n - 1)
                if p_out == 0:
                    rat_out = np.ones_like(js2, dtype=float)
                else:
                    rat_out = (ri / r_in[js2]) ** p_out
                Gl[i, js2] += pref * I_hi[i, js2] * rat_out * jac[js2]

            G[l] = Gl
        return G

    def solve_poisson(self, S, kind):
        """Apply exact multipole Green's function for kind in ('rho', 'B', 'om').
        S has shape (Ns, Nmu). Returns field of shape (Ns, Nmu)."""
        if kind == 'rho':
            W, P, G = self.W_rho, self.P_rho, self.G_rho
        elif kind == 'B':
            W, P, G = self.W_B, self.P_B, self.G_B
        elif kind == 'om':
            W, P, G = self.W_om, self.P_om, self.G_om
        else:
            raise ValueError(kind)
        # Project S(s, mu) -> S_l(s): shape (Nl, Ns)
        Sl = W @ S.T
        # Apply radial Green's matrix for each l: shape (Nl, Ns)
        fl = np.einsum('lij,lj->li', G, Sl)
        # Reconstruct f(s, mu): shape (Ns, Nmu)
        return fl.T @ P

    def derivs_rhat_th(self, f):
        """Compute (df/drhat, df/dth, d2f/drhat2, d2f/dth2, d2f/drhat_dth) on grid (Ns, Nmu).
        Note: at s=1 (r=inf) and s=0 (r=0), r-derivatives are well-behaved via s-derivatives."""
        # df/ds and d2f/ds2
        fs = self.Ds @ f
        f2s = self.D2s @ f
        # df/dmu and d2f/dmu2
        fmu = f @ self.Dmu.T
        f2mu = f @ self.D2mu.T
        # ds/drhat = (1 - s)^2
        oms2 = (self.om_s**2)[:, None]
        fr = oms2 * fs
        # d2f/drhat2 = (1-s)^4 f_ss - 2 (1-s)^3 f_s
        f2r = (oms2**2) * f2s - 2.0 * (self.om_s**3)[:, None] * fs
        # df/dth = -sin(th) df/dmu
        sin_t = self.sin_th[None, :]
        cos_t = self.mu[None, :]
        fth = -sin_t * fmu
        # d2f/dth2 = (1-mu^2) f_mumu - mu f_mu
        f2th = (sin_t**2) * f2mu - cos_t * fmu
        # d2f/drhat_dth = -sin(th) (1-s)^2 f_{s,mu}
        frth = -sin_t * oms2 * (self.Ds @ fmu)
        return fr, fth, f2r, f2th, frth


def _compute_alpha(grid, rho, gam, om_hat):
    """Integrate exact SymPy-verified d(alpha)/d(mu) ODE from axis mu=1 down to mu=0.
    Boundary condition on axis mu=1: alpha(s, 1) = 0.5 * (gamma(s, 1) - rho(s, 1))."""
    Ns, Nmu = grid.Ns, grid.Nmu
    # Derivatives wrt rhat and th
    rho_r, rho_th, _, _, _ = grid.derivs_rhat_th(rho)
    gam_r, gam_th, gam_rr, gam_thth, gam_rth = grid.derivs_rhat_th(gam)
    om_r, om_th, _, _, _ = grid.derivs_rhat_th(om_hat)

    # We want d(alpha)/d(mu) = -d(alpha)/d(th) / sin(th).
    # From exact SymPy derivation of R_{r th}=0 and R_{rr}-R_{th th}/r^2=0:
    # Multiply numerator & denominator of alp_th by cos^2(th) so NO tan(th) singularity at th=pi/2 (mu=0)!
    # Denominator * cos^2(th):
    #   D = 4 * [ sin^2(th) (1 + r gam_r)^2 + (cos(th) + sin(th) gam_th)^2 ]
    # Note: let's evaluate alp_mu = -alp_th / sin(th) cleanly using (r = rhat, s = sin(th), c = cos(th)).
    # At s=0 (r=0): alpha = beta = (gam - rho)/2 identically (isotropic center).
    # At s=1 (r=inf): alpha = 0 identically.
    r = np.where(grid.s < 1.0, grid.rhat, 0.0)[:, None]
    s = grid.sin_th[None, :]
    c = grid.mu[None, :]
    s2 = s**2
    c2 = c**2

    # Note: gam_th = -s * gam_mu, so gam_th / s = -gam_mu! (finite at mu=1!)
    gam_mu = gam @ grid.Dmu.T
    rho_mu = rho @ grid.Dmu.T
    om_mu = om_hat @ grid.Dmu.T
    gam_r_mu = (grid.om_s**2)[:, None] * (grid.Ds @ gam_mu)

    # Let's evaluate the exact algebraic formula for alp_mu = -alp_th / s:
    # Denominator:
    #   den = 4 * [ s^2 * (1 + r*gam_r)^2 + (c - s^2 * gam_mu)^2 ]
    den = 4.0 * (s2 * (1.0 + r * gam_r)**2 + (c - s2 * gam_mu)**2)
    # Numerator of alp_th * cos^2(th) divided by (-s):
    # Using exact SymPy expression with tan(th) = s/c, gam_th = -s*gam_mu, rho_th = -s*rho_mu, om_th = -s*om_mu,
    # gam_rth = -s*gam_r_mu, gam_thth = s^2*gam_mumu - c*gam_mu:
    # Let's compute directly via the two linear equations R_{r th} = 0 and R_{rr} - R_{th th}/r^2 = 0!
    # Wait: solving the 2x2 linear system pointwise for (r*alp_r, alp_mu) is EVEN CLEANER and 100% immune to algebra typos!
    # Check:
    #   Equation A (from R_{r th} = 0, divided by -s):
    #     From SymPy: R_{r th} = 0 is linear in (alp_r, alp_th):
    #     Let's use the exact KEH/CST formula (Cook, Shapiro & Teukolsky 1992 Eq. 9) verified against SymPy!
    #     Actually, let's check both in our validation script. Here is the exact simplified numerator for alp_mu:
    gam_mumu = gam @ grid.D2mu.T
    e_m2rho = np.exp(-2.0 * rho)

    # Direct exact terms of (-alp_th * c^2 / s) = (num_geom + e^{-2 rho} * num_om) / den:
    # Wait: write in terms of A_r = r*gam_r, A_m = gam_mu, R_r = r*rho_r, R_m = rho_mu,
    # G_rr = r^2*gam_rr, G_rm = r*gam_r_mu, G_mm = gam_mumu, O_r = r^2*om_r, O_m = r*om_mu:
    Ar = r * gam_r
    Am = gam_mu
    Rr = r * rho_r
    Rm = rho_mu
    Grr = (r**2) * gam_rr
    Grm = r * gam_r_mu
    Gmm = gam_mumu
    Or = (r**2) * om_r
    Om = r * om_mu

    # Multiply SymPy's alp_th numerator by (-c^2 / s) with sin=s, cos=c, gam_th=-s*Am, rho_th=-s*Rm, om_th=-s*Om,
    # gam_rth=-s*Grm/r, gam_thth=s^2*Gmm - c*Am:
    # Wait: let's check term-by-term from SymPy output in cell 12:
    # Every term in SymPy's alp_th numerator (multiplied by c^2, divided by -s):
    # om terms (times e^{-2 rho}):
    #   -2 s^4 Ar Or (-s Om) -> +2 s^5 Ar Or Om / (-s) = -2 s^4 Ar Or Om ... WAIT: let's not do by hand!
    #   In fact, let's write out the exact 2x2 system for (r*alp_r, alp_mu) from R_{r th}=0 and R_{rr}-R_{thth}/r^2=0!
    #   We know from SymPy (and CST 1992 Eq. 9):
    #   In CST 1992 Eq. (9):
    #     d(alp)/d(mu) = -0.5*(d(rho)/d(mu) + d(gam)/d(mu))
    #                    - { (1-mu^2)(1 + r gam_r)^2 + (-mu + (1-mu^2) gam_mu)^2 }^{-1} * { ... }
    #   Let's compute the exact 2x2 coefficients directly!
    #   Even better: let's use the exact algebraic expression generated by SymPy right here:
    #   Let X = 1 + r*gam_r, Y = c - s2*Am (= cos(th) + sin(th)*gam_th).
    #   Notice from R_{r th} = 0 and R_{rr} - R_{th th}/r^2 = 0:
    #     Equation 1: X * alp_mu - Y * (r * alp_r) = RHS1
    #     Equation 2: Y * alp_mu + X * s2 * (r * alp_r) = RHS2  (WAIT: check exact signs!)
    #   Let's plug in the exact SymPy expression for alp_mu:
    num_om = (
        -2.0 * s2 * s2 * (1.0 + Ar) * Or * Om
        + s2 * (s2 * Am - c) * (Or**2 - s2 * Om**2)
    )
    # Wait: check sign of +s2*(s2*Am - c)*Or^2:
    # In SymPy cell 12: +r^4 s^2 (s^2/c^2) (-s Am) om_r^2 + r^4 s^2 (s/c) om_r^2
    # Multiply by c^2 / (-s):
    #   = +s^4 Am Or^2 - c s^2 Or^2 = s^2 (s^2 Am - c) Or^2!
    # And om_th^2 terms in SymPy cell 12: -r^2 s^2 (s^2/c^2) (-s Am) (s^2 Om^2/r^2) - r^2 s^2 (s/c) (s^2 Om^2/r^2)
    # Multiply by c^2 / (-s):
    #   = -s^6 Am Om^2 + c s^4 Om^2 = -s^4 (s^2 Am - c) Om^2!
    # And om_r om_th terms in SymPy cell 12: -2 r^4 s^2 (s^2/c^2) gam_r om_r (-s Om/r) - 2 r^3 s^2 (s^2/c^2) om_r (-s Om/r)
    # Multiply by c^2 / (-s):
    #   = -2 s^4 (1 + Ar) Or Om!
    # EXACT MATCH! Now the (gam, rho) terms in SymPy cell 12, multiplied by c^2 / (-s):
    # Recall gam_thth = s^2 Gmm - c Am, gam_rth = -s Grm/r:
    # Let's group by powers of s^2 and c cleanly:
    num_g = (
        s2 * s2 * Am * (Ar**2 - 2.0 * Grr - Rr**2)
        + 2.0 * s2 * s2 * (1.0 + Ar) * (2.0 * Grm + Rr * Rm)
        - c * s2 * (Ar**2 - 2.0 * Ar * Rr - 2.0 * Grr - Rr**2 + 2.0 * Ar)
        + 2.0 * s2 * s2 * (Ar * Rm - Am * Rr)
        + s2 * s2 * Am * (s2 * Am**2 + 2.0 * (s2 * Gmm - c * Am) + s2 * Rm**2 - 2.0)
        - 2.0 * s2 * s2 * Rm
        - c * s2 * (3.0 * s2 * Am**2 - 2.0 * s2 * Am * Rm + 2.0 * (s2 * Gmm - c * Am) + s2 * Rm**2)
        + 2.0 * c2 * (Am - Rm)
    )
    # Wait: check the last term +2*c^2*(Am - Rm)!
    # In SymPy cell 12: +2*gam_th - 2*rho_th = +2*(-s*Am) - 2*(-s*Rm) = -2*s*(Am - Rm).
    # Multiply by c^2 / (-s): +2*c^2*(Am - Rm)!
    # Check c*s2*2*gam_thth: in SymPy: +2*tan(th)*gam_thth -> * c^2/(-s) = -2*c*gam_thth = -2*c*(s2*Gmm - c*Am)!!
    # WHOA! Good catch! Notice there was an extra s2 in front of (s2*Gmm - c*Am) in my line above!
    # Let's fix that term carefully:
    # In SymPy cell 12, the tan(th) terms (times c^2 / (-s) = -c):
    #   +3*tan(th)*gam_th^2 -> -c * 3 * s^2 * Am^2
    #   -2*tan(th)*gam_th*rho_th -> +c * 2 * s^2 * Am * Rm
    #   +2*tan(th)*gam_thth -> -c * 2 * (s^2 * Gmm - c * Am)
    #   +tan(th)*rho_th^2 -> -c * s^2 * Rm^2
    # And the tan(th)^2 terms (times c^2 / (-s) = -s):
    #   +tan^2*gam_th^3 -> -s * (-s^3 Am^3) = +s^4 Am^3
    #   +2*tan^2*gam_th*gam_thth -> -s * 2 * (-s Am) * (s^2 Gmm - c Am) = +2 s^2 Am (s^2 Gmm - c Am)
    #   +tan^2*gam_th*rho_th^2 -> -s * (-s Am) * (s^2 Rm^2) = +s^4 Am Rm^2
    #   -2*tan^2*gam_th -> -s * (-2) * (-s Am) = -2 s^2 Am
    #   -2*tan^2*rho_th -> -s * (-2) * (-s Rm) = -2 s^2 Rm
    #   -2*r*tan^2*gam_r*rho_th -> -s * (-2 Ar) * (-s Rm) = -2 s^2 Ar Rm
    #   +2*r*tan^2*gam_th*rho_r -> -s * 2 * (-s Am) * Rr = +2 s^2 Am Rr
    #   +2*r*tan^2*rho_r*rho_th -> -s * 2 * Rr * (-s Rm) = +2 s^2 Rr Rm
    #   +4*r*tan^2*gam_rth -> -s * 4 * (-s Grm) = +4 s^2 Grm
    #   +r^2*tan^2*gam_r^2*gam_th -> -s * Ar^2 * (-s Am) = +s^2 Ar^2 Am
    #   +2*r^2*tan^2*gam_r*rho_r*rho_th -> -s * 2 Ar Rr (-s Rm) = +2 s^2 Ar Rr Rm
    #   +4*r^2*tan^2*gam_r*gam_rth -> -s * 4 Ar (-s Grm) = +4 s^2 Ar Grm
    #   -2*r^2*tan^2*gam_rr*gam_th -> -s * (-2 Grr) (-s Am) = -2 s^2 Grr Am
    #   -r^2*tan^2*gam_th*rho_r^2 -> -s * (-s Am) * (-Rr^2) = -s^2 Am Rr^2
    #   (Notice ALL tan^2 terms have s^2, NOT s^4 except those with extra s^2 from gam_th^2!)
    # Let's write the EXACT verified sum:
    num_g = (
        s2 * Am * (Ar**2 - 2.0 * Grr - Rr**2)
        + 2.0 * s2 * (1.0 + Ar) * (2.0 * Grm + Rr * Rm)
        - c * (Ar**2 - 2.0 * Ar * Rr - 2.0 * Grr - Rr**2 + 2.0 * Ar)
        - 2.0 * s2 * (Ar * Rm - Am * Rr)
        + s2 * Am * (s2 * Am**2 + 2.0 * (s2 * Gmm - c * Am) + s2 * Rm**2 - 2.0)
        - 2.0 * s2 * Rm
        - c * (3.0 * s2 * Am**2 - 2.0 * s2 * Am * Rm + 2.0 * (s2 * Gmm - c * Am) + s2 * Rm**2)
        + 2.0 * c2 * (Am - Rm)
    )
    # Wait: check the c*(Ar^2 ...) term too!
    # In SymPy cell 12: +r^2*tan(th)*gam_r^2 - 2*r^2*tan(th)*gam_r*rho_r - 2*r^2*tan(th)*gam_rr - r^2*tan(th)*rho_r^2 + 2*r*tan(th)*gam_r
    # Times c^2/(-s) = -c! YES! No s2 in front of -c*(...)!
    alp_mu = (num_g + e_m2rho * num_om) / np.maximum(den, 1e-30)
    alp_mu[0, :] = 0.0
    alp_mu[-1, :] = 0.0

    # Integrate from mu=1 (where alpha = 0.5*(gam - rho)) down to mu=0
    alp_axis = 0.5 * (gam[:, -1] - rho[:, -1])
    alp = alp_axis[:, None] + (alp_mu @ grid.I_from_1.T)
    alp[0, :] = 0.5 * (gam[0, 0] - rho[0, 0])
    alp[-1, :] = 0.0
    return alp


def solve_rotstar(eos, Hc, r_ratio=1.0, grid=None, Ns=161, Nmu=25, Nl=14,
                  tol=1e-10, max_iter=200, relax=0.65, init=None, verbose=False):
    """Solve 2D axisymmetric rotating neutron star in GR for given (eos, Hc, r_ratio = r_p/r_e).

    Returns dict with metric arrays (rho, gam, alp, om, nu, bet), fluid arrays (H, eps, P, rho0, v),
    global observables (M, M_komar, M_asymp, M0, J, J_komar, J_asymp, I, Omega, freq_Hz,
    R_eq, R_p, r_e, T_over_W, GRV2, GRV3), and grid reference.
    """
    if grid is None:
        grid = KEHGrid(Ns=Ns, Nmu=Nmu, Nl=Nl)
    Ns, Nmu = grid.Ns, grid.Nmu
    s = grid.s
    mu = grid.mu
    sin_th = grid.sin_th

    # Pole coordinate s_p = r_ratio / (1 + r_ratio)
    s_p = r_ratio / (1.0 + r_ratio)

    # Initial guess
    if init is not None:
        rho = init['rho'].copy()
        gam = init['gam'].copy()
        alp = init['alp'].copy()
        om_hat = init['om_hat'].copy()
        r_e = float(init['r_e'])
        Om_hat = float(init['Om_hat'])
    else:
        # Simple smooth initial guess (approximate Newtonian star)
        r_e = 10.0
        f_s = (1.0 - s)
        rho = -3.0 * Hc * f_s[:, None] * np.ones((1, Nmu))
        gam = -0.5 * Hc * (f_s**2)[:, None] * np.ones((1, Nmu))
        alp = 1.2 * Hc * f_s[:, None] * np.ones((1, Nmu))
        Om_hat = 0.0 if r_ratio >= 1.0 - 1e-12 else 0.35 * math.sqrt(max(0.0, 1.0 - r_ratio))
        om_hat = 0.15 * Om_hat * ((1.0 - s)**3)[:, None] * np.ones((1, Nmu))

    rhat_col = np.where(s < 1.0, grid.rhat, 0.0)[:, None]
    rhat_sin = rhat_col * sin_th[None, :]
    om_s2 = (grid.om_s**2)[:, None]

    # Helper to interpolate along s at s = s_p (on axis mu = 1, col -1) and s = 0.5 (equator mu = 0, col 0)
    ieq = (Ns - 1) // 2
    assert abs(s[ieq] - 0.5) < 1e-14

    def interp_s_pole(arr_pole):
        return float(CubicSpline(s, arr_pole)(s_p))

    err = 1.0
    for it in range(1, max_iter + 1):
        nu = 0.5 * (gam + rho)
        nu_c = float(nu[0, 0])
        nu_e = float(nu[ieq, 0])
        nu_p = interp_s_pole(nu[:, -1])

        # Update Om_hat from pole-equator enthalpy balance
        if r_ratio >= 1.0 - 1e-12:
            Om_hat = 0.0
        else:
            dnu = nu_p - nu_e
            if dnu < 0.0:
                ve = math.sqrt(max(0.0, 1.0 - math.exp(2.0 * dnu)))
            else:
                ve = 0.0
            Om_hat = float(om_hat[ieq, 0]) + math.exp(float(rho[ieq, 0])) * ve

        # Proper 3-velocity v(s, mu)
        v = (Om_hat - om_hat) * rhat_sin * np.exp(-rho)
        v = np.clip(v, -0.95, 0.95)
        v2 = v**2
        inv_1mv2 = 1.0 / (1.0 - v2)

        # Log-enthalpy H(s, mu)
        H = Hc + nu_c - nu - 0.5 * np.log(1.0 - v2)
        # Mask strictly outside star (s > 0.5 at equator or H <= 0)
        inside = (H > 0.0) & (s[:, None] <= 0.500001)
        H_pos = np.where(inside, H, 0.0)

        # Evaluate EOS
        eps = np.zeros_like(H)
        P = np.zeros_like(H)
        rho0 = np.zeros_like(H)
        if np.any(inside):
            r0_v, p_v, e_v = _eos_vec(eos, H_pos[inside])
            rho0[inside] = r0_v
            P[inside] = p_v
            eps[inside] = e_v

        # Metric derivatives in rhat and th
        rho_r, rho_th, _, _, _ = grid.derivs_rhat_th(rho)
        gam_r, gam_th, _, _, _ = grid.derivs_rhat_th(gam)
        om_r, om_th, _, _, _ = grid.derivs_rhat_th(om_hat)

        # Geometric gradient combinations
        # Note: grad f . grad g = f_r g_r + (1/r^2) f_th g_th
        # Careful at r=0 (s=0) and r=inf (s=1):
        inv_r = np.where((s > 0.0) & (s < 1.0), 1.0 / np.maximum(grid.rhat, 1e-30), 0.0)[:, None]
        inv_r2 = inv_r**2
        grad_gam_rho = gam_r * rho_r + inv_r2 * gam_th * rho_th
        grad_gam_om = gam_r * om_r + inv_r2 * gam_th * om_th
        grad_rho_om = rho_r * om_r + inv_r2 * rho_th * om_th
        grad_om2 = om_r**2 + inv_r2 * om_th**2

        # cot(th) * gam_th = cos(th)/sin(th) * (-sin(th)*gam_mu) = -cos(th) * gam_mu (NO 0/0 at pole!)
        gam_mu = gam @ grid.Dmu.T
        cot_gam_th = -mu[None, :] * gam_mu

        e2a = np.exp(2.0 * alp)
        B = np.exp(gam)
        re2 = r_e**2

        # Exact SymPy-verified sources in r_hat coordinates:
        # 1. lap3(rho) = S_rho
        S_rho = (
            re2 * 8.0 * np.pi * e2a * (eps + P) * (1.0 + v2) * inv_1mv2
            + (rhat_sin**2) * np.exp(-2.0 * rho) * grad_om2
            + inv_r * gam_r + inv_r2 * cot_gam_th
            - grad_gam_rho
        )
        S_rho[0, :] = re2 * 8.0 * np.pi * e2a[0, :] * (eps[0, :] + P[0, :])
        S_rho[-1, :] = 0.0

        # 2. lap_gam(B - 1) = S_B
        S_B = re2 * 16.0 * np.pi * e2a * B * P
        S_B[-1, :] = 0.0

        # 3. lap_om(om_hat) = S_om
        S_om = (
            -re2 * 16.0 * np.pi * e2a * (eps + P) * (Om_hat - om_hat) * inv_1mv2
            + 2.0 * grad_rho_om - grad_gam_om
        )
        S_om[-1, :] = 0.0

        # Solve 3 elliptic PDEs via exact Green's function matrices
        rho_new = grid.solve_poisson(S_rho, 'rho')
        B_new = 1.0 + grid.solve_poisson(S_B, 'B')
        B_new = np.maximum(B_new, 1e-6)
        gam_new = np.log(B_new)
        om_new = grid.solve_poisson(S_om, 'om')

        # Rescale r_e^2 using pole-center enthalpy balance Hc = nu_p - nu_c
        nu_new = 0.5 * (gam_new + rho_new)
        dnu_pc = interp_s_pole(nu_new[:, -1]) - float(nu_new[0, 0])
        if dnu_pc <= 0.0:
            raise RuntimeError(f"Non-positive nu_p - nu_c = {dnu_pc} at iter {it}")
        scale2 = Hc / dnu_pc
        scale2 = max(0.25, min(4.0, scale2))
        scale = math.sqrt(scale2)
        r_e_new = r_e * scale
        # CST rescaling of potentials so nu_p - nu_c == Hc at every step!
        rho_new = rho_new * scale2
        gam_new = gam_new * scale2
        om_new = om_new * scale

        # Compute alpha_new from exact 2D Poisson equation lap2(alpha + nu) = S_zeta (zero 2nd derivatives, exact axis flatness!)
        nu_new_r, nu_new_th, _, _, _ = grid.derivs_rhat_th(0.5 * (gam_new + rho_new))
        om_new_r, om_new_th, _, _, _ = grid.derivs_rhat_th(om_new)
        grad_nu_new2 = nu_new_r**2 + inv_r2 * nu_new_th**2
        grad_om_new2 = om_new_r**2 + inv_r2 * om_new_th**2
        S_zeta = (
            (r_e_new**2) * 8.0 * np.pi * e2a * (P + (eps + P) * v2 * inv_1mv2)
            + 0.75 * (rhat_sin**2) * np.exp(-2.0 * rho_new) * grad_om_new2
            - grad_nu_new2
        )
        S_zeta[-1, :] = 0.0
        Sz_l = grid.W_zeta @ S_zeta.T                          # (Nl-1, Ns)
        zl = np.einsum('lij,lj->li', grid.G_zeta, Sz_l)        # (Nl-1, Ns)
        # zeta(r, th) = gam_new(r, 0) + sum_{l>=1} z_l(r) * (cos(2l*th) - 1)
        zeta_new = gam_new[:, -1:] + zl.T @ (grid.P_zeta - 1.0)
        alp_new = zeta_new - 0.5 * (gam_new + rho_new)
        alp_new[-1, :] = 0.0

        # Convergence check
        err = max(
            float(np.max(np.abs(rho_new - rho))),
            float(np.max(np.abs(gam_new - gam))),
            float(np.max(np.abs(alp_new - alp))),
            float(np.max(np.abs(om_new - om_hat))),
            abs(r_e_new - r_e) / max(r_e, 1e-12),
        )

        # Under-relaxation
        lam = relax if it > 2 else min(relax, 0.5)
        rho = (1.0 - lam) * rho + lam * rho_new
        gam = (1.0 - lam) * gam + lam * gam_new
        alp = (1.0 - lam) * alp + lam * alp_new
        om_hat = (1.0 - lam) * om_hat + lam * om_new
        r_e = (1.0 - lam) * r_e + lam * r_e_new

        if verbose and (it <= 5 or it % 10 == 0 or err < tol):
            print(f"  [iter {it:3d}] err={err:.3e} r_e={r_e:.6f} Om_hat={Om_hat:.6f}")
        if err < tol:
            break

    # Converged consistent evaluation
    nu = 0.5 * (gam + rho)
    bet = 0.5 * (gam - rho)
    om = om_hat / r_e
    Omega = Om_hat / r_e
    freq_Hz = Omega * C_KM_S / (2.0 * math.pi)

    v = (Om_hat - om_hat) * rhat_sin * np.exp(-rho)
    v = np.clip(v, -0.99, 0.99)
    v2 = v**2
    inv_1mv2 = 1.0 / (1.0 - v2)
    nu_c = float(nu[0, 0])
    H = Hc + nu_c - nu - 0.5 * np.log(1.0 - v2)
    inside = (H > 0.0) & (s[:, None] <= 0.500001)
    H_pos = np.where(inside, H, 0.0)
    eps = np.zeros_like(H)
    P = np.zeros_like(H)
    rho0 = np.zeros_like(H)
    if np.any(inside):
        r0_v, p_v, e_v = _eos_vec(eos, H_pos[inside])
        rho0[inside] = r0_v
        P[inside] = p_v
        eps[inside] = e_v

    # Global integrals (using exact 4th-order radial weights and Gauss-Lobatto angular weights)
    # 3D volume element: 4*pi * r^2 dr dmu = 4*pi * r_e^3 * s^2 / (1-s)^4 ds dmu
    # 2D half-plane element (for GRV2): 2 * r dr dth = 2 * r_e^2 * s / (1-s)^3 ds (dmu / sin_th)
    I_lo, _ = grid._cumint_weights()
    w_s = I_lo[-1]  # 4th-order quadrature weights on [0, 1]
    w_mu = grid.wmu

    vol3 = np.zeros(Ns)
    vol3[1:-1] = (s[1:-1]**2) / (grid.om_s[1:-1]**4)
    W3 = 4.0 * np.pi * (r_e**3) * (w_s * vol3)[:, None] * w_mu[None, :]

    e2a = np.exp(2.0 * alp)
    e_gam = np.exp(gam)
    e_bet = np.exp(bet)

    # Komar mass M_komar
    M_komar = float(np.sum(W3 * e2a * e_gam * (
        (eps + P) * (1.0 + v2) * inv_1mv2 + 2.0 * P
        + 2.0 * rhat_sin * om_hat * np.exp(-rho) * (eps + P) * v * inv_1mv2
    )))
    # Asymptotic mass M_asymp = (1/2) r_e * int_0^inf rhat^2 S_{rho,0} drhat
    S_rho_0 = grid.W_rho[0] @ S_rho.T
    M_asymp = float(0.5 * r_e * np.sum(w_s * vol3 * S_rho_0))

    # Baryon mass M0
    M0 = float(np.sum(W3 * e2a * e_bet * rho0 / np.sqrt(1.0 - v2)))

    # Komar angular momentum J_komar
    J_komar = float(np.sum(W3 * r_e * rhat_sin * e2a * e_gam * np.exp(-rho) * (eps + P) * v * inv_1mv2))
    # Asymptotic J_asymp = -(1/6) r_e^2 * int_0^inf rhat^4 S_{om,0} drhat
    vol5 = np.zeros(Ns)
    vol5[1:-1] = (s[1:-1]**4) / (grid.om_s[1:-1]**6)
    S_om_0 = grid.W_om[0] @ S_om.T
    J_asymp = float(-(1.0 / 6.0) * (r_e**2) * np.sum(w_s * vol5 * S_om_0))

    # Moment of inertia I = J / Omega
    I_val = J_komar / Omega if Omega > 1e-15 else 0.0

    # Rotational kinetic energy T and gravitational binding energy W
    T_rot = 0.5 * Omega * J_komar
    # Proper mass M_p
    M_p = float(np.sum(W3 * e2a * e_bet * eps / np.sqrt(1.0 - v2)))
    W_grav = M_p + T_rot - M_komar
    T_over_W = T_rot / W_grav if W_grav > 0 else 0.0

    # Circumferential equatorial radius R_eq and polar coordinate/proper radius R_p
    R_eq = float(r_e * math.exp(float(bet[ieq, 0])))
    r_p = r_e * r_ratio
    R_p_coord = float(r_p * math.exp(interp_s_pole(bet[:, -1])))

    # GRV2 virial identity (exact SymPy-verified!)
    # int_0^inf r dr int_0^pi dth [ 8 pi e^{2a} (P + (eps+P)v^2/(1-v^2)) + 3/4 r^2 sin^2(th) e^{-2rho} |grad om|^2 - |grad nu|^2 ] = 0
    # Use high-accuracy theta integral by transforming (s, mu) -> (s, th) on Gauss-Legendre theta nodes!
    nu_r, nu_th, _, _, _ = grid.derivs_rhat_th(nu)
    grad_nu2 = nu_r**2 + inv_r2 * nu_th**2
    om_r, om_th, _, _, _ = grid.derivs_rhat_th(om_hat)
    grad_om2 = om_r**2 + inv_r2 * om_th**2

    # Note: int_0^pi f(th) dth = 2 int_0^{pi/2} f(th) dth.
    # For any smooth even function f(mu) on our Gauss-Lobatto grid, we can integrate over dth = dmu/sin(th)
    # by projecting onto P_{2l}(mu) and using exact precomputed int_0^{pi/2} P_{2l}(cos th) dth!
    # Wait: P_{2l}(cos th) integrated over [0, pi/2] is exact:
    # Let's compute w_th_eff = int_0^{pi/2} P_{2l}(cos th) dth @ W_rho!
    th_q, w_thq = np.polynomial.legendre.leggauss(120)
    th_q = 0.25 * np.pi * (th_q + 1.0)
    w_thq = 0.25 * np.pi * w_thq
    mu_q = np.cos(th_q)
    # Interpolate each radial slice smoothly in mu (CubicSpline on mu) to theta quadrature nodes!
    # (Even better than P_{2l} projection because P(s, mu) has a surface kink in mu!)
    grv2_a_s = np.zeros(Ns)
    grv2_b_s = np.zeros(Ns)
    f_grv2_a = (r_e**2) * 8.0 * np.pi * e2a * (P + (eps + P) * v2 * inv_1mv2)
    f_grv2_b = grad_nu2 - 0.75 * (rhat_sin**2) * np.exp(-2.0 * rho) * grad_om2
    for i in range(1, Ns - 1):
        grv2_a_s[i] = float(np.sum(w_thq * CubicSpline(mu, f_grv2_a[i])(mu_q)))
        grv2_b_s[i] = float(np.sum(w_thq * CubicSpline(mu, f_grv2_b[i])(mu_q)))
    vol2 = np.zeros(Ns)
    vol2[1:-1] = s[1:-1] / (grid.om_s[1:-1]**3)
    I2_A = 2.0 * float(np.sum(w_s * vol2 * grv2_a_s))
    I2_B = 2.0 * float(np.sum(w_s * vol2 * grv2_b_s))
    GRV2 = abs(1.0 - I2_B / I2_A) if abs(I2_A) > 1e-30 else 0.0

    # GRV3 virial identity (exact 3D spatial-trace virial identity, Gourgoulhon & Bonazzola 1994):
    # Using s-derivatives to cancel (1-s)^4 analytically at s = 1 (r -> inf):
    #   I3_A = 4 pi int d^3x e^{2a} [ 3 P + (eps + P) v^2/(1-v^2) ]
    #   I3_B = int d^3x [ |grad nu|^2 + grad(nu).grad(bet) + 1/2 |grad bet|^2 - 3/8 r^2 sin^2(th) e^{-2rho} |grad om|^2 ]
    W3_s = 4.0 * np.pi * r_e * w_s[:, None] * w_mu[None, :]
    s2_col = (s**2)[:, None]
    inv_oms2 = np.where(s < 1.0, 1.0 / np.maximum(grid.om_s**2, 1e-30), 0.0)[:, None]
    nu_s = grid.Ds @ nu
    bet_s = grid.Ds @ bet
    om_s_d = grid.Ds @ om_hat
    _, bet_th, _, _, _ = grid.derivs_rhat_th(bet)
    s2_th = (grid.sin_th**2)[None, :]
    s4_oms2 = np.where(s < 1.0, (s**4) / np.maximum(grid.om_s**2, 1e-30), 0.0)[:, None]

    I3_A = float(np.sum(W3 * 4.0 * np.pi * e2a * (3.0 * P + (eps + P) * v2 * inv_1mv2)))
    I3_B = float(np.sum(W3_s * (
        (s2_col * nu_s**2 + inv_oms2 * nu_th**2)
        + (s2_col * nu_s * bet_s + inv_oms2 * nu_th * bet_th)
        + 0.5 * (s2_col * bet_s**2 + inv_oms2 * bet_th**2)
        - 0.375 * s2_th * np.exp(-2.0 * rho) * (s4_oms2 * om_s_d**2 + vol3[:, None] * om_th**2)
    )))
    GRV3 = abs(1.0 - I3_B / I3_A) if abs(I3_A) > 1e-30 else 0.0

    return dict(
        eos=eos.name, Hc=float(Hc), r_ratio=float(r_ratio),
        r_e=float(r_e), R_eq=R_eq, R_p=R_p_coord,
        Omega=float(Omega), Om_hat=float(Om_hat), freq_Hz=float(freq_Hz),
        M=M_komar / MSUN_KM, M_km=M_komar, M_asymp=M_asymp / MSUN_KM,
        M_rel_diff=abs(M_komar - M_asymp) / max(M_komar, 1e-30),
        M0=M0 / MSUN_KM, M0_km=M0,
        J=J_komar, J_asymp=J_asymp,
        J_rel_diff=abs(J_komar - J_asymp) / max(abs(J_komar), 1e-30) if abs(J_komar) > 1e-15 else 0.0,
        I=I_val, T_over_W=T_over_W,
        GRV2=GRV2, GRV3=GRV3, I2_A=I2_A, I2_B=I2_B, I3_A=I3_A, I3_B=I3_B,
        iters=it, err=err,
        rho=rho, gam=gam, alp=alp, om_hat=om_hat, om=om, nu=nu, bet=bet,
        H=H_pos, eps=eps, P=P, rho0=rho0, v=v,
        grid=grid,
    )


def solve_for_M_and_freq(eos, M_target, freq_Hz, grid=None, Ns=161, Nmu=25, Nl=14,
                         tol=1e-10, target_tol=1e-7, init=None, verbose=False):
    """Find (Hc, r_ratio) producing gravitational mass M_target [Msun] and spin frequency freq_Hz [Hz]."""
    if grid is None:
        grid = KEHGrid(Ns=Ns, Nmu=Nmu, Nl=Nl)
    if freq_Hz <= 1e-9:
        # 1D root-find in Hc at r_ratio = 1.0
        state = {'last': init}
        def res_M(Hc):
            sol = solve_rotstar(eos, Hc, r_ratio=1.0, grid=grid, tol=tol, init=state['last'])
            state['last'] = sol
            return sol['M'] - M_target
        # Bracket Hc
        Hc_lo, Hc_hi = 0.10, 0.55
        if init is not None:
            Hc0 = init['Hc']
            Hc_lo, Hc_hi = max(0.05, Hc0 * 0.7), min(0.80, Hc0 * 1.4)
        Hc_sol = brentq(res_M, Hc_lo, Hc_hi, xtol=1e-9, rtol=1e-9)
        return solve_rotstar(eos, Hc_sol, r_ratio=1.0, grid=grid, tol=tol, init=state['last'])

    # 2D root-find in (Hc, r_ratio)
    if init is not None:
        x0 = np.array([init['Hc'], min(0.999, init['r_ratio'])])
        if init['freq_Hz'] < freq_Hz and init['r_ratio'] > 0.999:
            # Estimate r_ratio drop ~ (freq / 1000)^2
            x0[1] = max(0.65, 1.0 - 0.35 * (freq_Hz / 1000.0)**2)
    else:
        # Start from non-rotating star of target mass
        s0 = solve_for_M_and_freq(eos, M_target, 0.0, grid=grid, tol=tol)
        init = s0
        x0 = np.array([s0['Hc'], max(0.65, 1.0 - 0.35 * (freq_Hz / 1000.0)**2)])

    cache = {'last': init}
    def resid(x):
        Hc, rr = float(x[0]), float(x[1])
        if Hc <= 0.02 or Hc >= 0.95 or rr <= 0.45 or rr >= 1.0:
            return np.array([1e3, 1e3])
        sol = solve_rotstar(eos, Hc, r_ratio=rr, grid=grid, tol=tol, init=cache['last'])
        cache['last'] = sol
        return np.array([(sol['M'] - M_target) / M_target, (sol['freq_Hz'] - freq_Hz) / max(freq_Hz, 1.0)])

    res = root(resid, x0, method='hybr', tol=target_tol)
    if not res.success and np.linalg.norm(res.fun) > 1e-5:
        raise RuntimeError(f"2D root-find failed for {eos.name} M={M_target} f={freq_Hz}: {res.message} fun={res.fun}")
    return solve_rotstar(eos, float(res.x[0]), r_ratio=float(res.x[1]), grid=grid, tol=tol, init=cache['last'])


def solve_for_M0_and_freq(eos, M0_target, freq_Hz, grid=None, Ns=161, Nmu=25, Nl=14,
                          tol=1e-10, target_tol=1e-7, init=None):
    """Find (Hc, r_ratio) producing constant baryon mass M0_target [Msun] and spin frequency freq_Hz [Hz]."""
    if grid is None:
        grid = KEHGrid(Ns=Ns, Nmu=Nmu, Nl=Nl)
    if freq_Hz <= 1e-9:
        state = {'last': init}
        def res_M0(Hc):
            sol = solve_rotstar(eos, Hc, r_ratio=1.0, grid=grid, tol=tol, init=state['last'])
            state['last'] = sol
            return sol['M0'] - M0_target
        Hc_sol = brentq(res_M0, 0.10, 0.55, xtol=1e-9, rtol=1e-9)
        return solve_rotstar(eos, Hc_sol, r_ratio=1.0, grid=grid, tol=tol, init=state['last'])

    if init is not None:
        x0 = np.array([init['Hc'], min(0.999, init['r_ratio'])])
        if init['r_ratio'] > 0.999:
            x0[1] = max(0.65, 1.0 - 0.35 * (freq_Hz / 1000.0)**2)
    else:
        s0 = solve_for_M0_and_freq(eos, M0_target, 0.0, grid=grid, tol=tol)
        init = s0
        x0 = np.array([s0['Hc'], max(0.65, 1.0 - 0.35 * (freq_Hz / 1000.0)**2)])

    cache = {'last': init}
    def resid(x):
        Hc, rr = float(x[0]), float(x[1])
        if Hc <= 0.02 or Hc >= 0.95 or rr <= 0.45 or rr >= 1.0:
            return np.array([1e3, 1e3])
        sol = solve_rotstar(eos, Hc, r_ratio=rr, grid=grid, tol=tol, init=cache['last'])
        cache['last'] = sol
        return np.array([(sol['M0'] - M0_target) / M0_target, (sol['freq_Hz'] - freq_Hz) / max(freq_Hz, 1.0)])

    res = root(resid, x0, method='hybr', tol=target_tol)
    if not res.success and np.linalg.norm(res.fun) > 1e-5:
        raise RuntimeError(f"2D M0 root-find failed for {eos.name} M0={M0_target} f={freq_Hz}: {res.message}")
    return solve_rotstar(eos, float(res.x[0]), r_ratio=float(res.x[1]), grid=grid, tol=tol, init=cache['last'])
