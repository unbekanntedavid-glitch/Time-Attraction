"""B2 numerics: L(psi) at w^2 Omega^2 for psi = 0 and pi/2 from the symbolic densities (derive_b2_psi0/psi90.py),
lower fields F,G (solve_ae10, solve_bvp + rout), A (shoot_ae01), HT order 1-2 metric (ht4_solve), response fields by solve_bvp
(Dirichlet 0 at rresp, centre: regular). B2 = L(0) - L(pi/2) at w^2 Omega^2."""
import os, sys, pickle, json, time, numpy as np, sympy as sp
from scipy.integrate import solve_bvp, simpson
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import ht4_solve as HS
from solve_ae10 import Background, solve as solve10
from solve_ae01 import Drag
from shoot_ae01 import shoot
r = sp.Symbol('r', positive=True)
BGF = ['nu', 'm', 'wb', 'h0', 'h2', 'k2', 'm0', 'm2']
LOW = ['F', 'G', 'A']

def to_symbols(expr, fields):
    """Functions of r -> symbols f, f_r (first derivatives only expected)."""
    rep = {}; syms = {}
    for n in BGF + LOW + fields:
        f = sp.Function(n)(r)
        s0, s1, s2 = sp.symbols(n + ' ' + n + '_r ' + n + '_rr')
        rep[sp.Derivative(f, (r, 2))] = s2; rep[sp.Derivative(f, r)] = s1
        syms[n] = (s0, s1, s2)
    e = expr.xreplace(rep)
    e = e.xreplace({sp.Function(n)(r): syms[n][0] for n in syms})
    left = [a for a in e.atoms(sp.Derivative)]
    assert not left, left
    for n in syms:
        assert syms[n][2] not in e.free_symbols or n in ('nu',), ('second derivative of', n)
    return e, syms

class HT2Tab:
    def __init__(self, st, ht, n=1200):
        R = st.R
        ri = np.geomspace(2e-3*R, 0.999999*R, n); ro = np.geomspace(R, 297*R, 500)[1:]
        rows = []
        for x in ri:
            rows.append(self._row(ht.radial(2, {'H': st.H_of_r(x)})))
        for x in ro:
            rows.append(self._row(ht.radial(2, {'r': x})))
        self.rr = np.concatenate([ri, ro]); self.v = np.array(rows); self.R = R; self.M = st.M; self.rmax = ro[-1]
        self.sp = [CubicSpline(np.log(self.rr), self.v[:, j]) for j in range(self.v.shape[1])]
        self.k0max = float(np.max(np.abs([0.0])))
    @staticmethod
    def _row(info):
        d0 = info[0]; d2 = info[2]
        return [d0['h'][0], d0['h'][1], d0['m'][0], d0['m'][1], d2['h'][0], d2['h'][1], d2['k'][0], d2['k'][1], d2['m'][0], d2['m'][1],
                d0['k'][0]]
    def at(self, rv):
        rv = np.atleast_1d(rv); x = np.log(np.clip(rv, self.rr[0], self.rmax))
        out = np.array([s(x) for s in self.sp])
        far = rv > self.rmax
        if np.any(far):
            M = self.M; rf = rv[far]
            m0 = out[2, far]; h0 = out[0, far]*(self.rmax-2*M)/(rf-2*M)
            out[:, far] = 0.0
            out[0, far] = h0; out[1, far] = -h0/(rf-2*M); out[2, far] = m0
        return out


class HT2TabSeg(HT2Tab):
    """HT2Tab with the interior table split at the EOS kink radii (no spline crosses a kink; m0' jumps there because
    d eps/dp jumps). Added 2026-12-16 20:2x CET after the B4 integrand diagnostic (ringing at the crust-core kink)."""
    def __init__(self, st, ht, n=1200):
        R = st.R; self.R = R; self.M = st.M
        rk = sorted([st.r_of_H(Hk) for Hk in st.kinks])
        edges = [2e-3*R] + rk + [R*(1-1e-9)]
        self.segs = []
        for a, b in zip(edges[:-1], edges[1:]):
            npt = max(40, int(n*np.log(b/a)/np.log(edges[-1]/edges[0])))
            rr = np.geomspace(a*(1+1e-9), b*(1-1e-9), npt)
            self.segs.append((a, b, rr, np.array([self._row(ht.radial(2, {'H': st.H_of_r(x)})) for x in rr])))
        ro = np.geomspace(R, 297*R, 500)[1:]
        self.segs.append((R, ro[-1], ro, np.array([self._row(ht.radial(2, {'r': x})) for x in ro])))
        self.rmax = ro[-1]; self.rr = np.concatenate([s_[2] for s_ in self.segs])
        self.spl = [(a, b, [CubicSpline(np.log(rr), rows[:, j]) for j in range(rows.shape[1])]) for a, b, rr, rows in self.segs]
    def at(self, rv):
        rv = np.atleast_1d(np.asarray(rv, float)); out = np.zeros((11, rv.size))
        lows = [s_[0] for s_ in self.spl] + [self.rmax]          # contiguous selection: no gap at R (fix 20:43 CET)
        for (a, b, sp_), hi in zip(self.spl, lows[1:]):
            sel = (rv >= a) & (rv < hi) if hi < self.rmax else (rv >= a) & (rv <= hi)
            if sel.any():
                x = np.log(rv[sel]); out[:, sel] = np.array([s(x) for s in sp_])
        lo = rv < self.spl[0][0]
        if lo.any():
            x = np.log(self.spl[0][0]); out[:, lo] = np.array([s(x) for s in self.spl[0][2]])[:, None]
        far = rv > self.rmax
        if np.any(far):
            M = self.M; rf = rv[far]; x = np.log(self.rmax)
            last = np.array([s(x) for s in self.spl[-1][2]])
            h0 = last[0]*(self.rmax-2*M)/(rf-2*M)
            out[:, far] = 0.0; out[0, far] = h0; out[1, far] = -h0/(rf-2*M); out[2, far] = last[2]
        return out
