"""ht4tab.py: tables of the O(Omega^3) and O(Omega^4) Hartle-Thorne functions from ht4_solve (step 1), split at the EOS kink radii
(the l=0 m4 has delta shells there -> jumps; splines never cross a kink).
Columns: w31 w31' w33 w33' | h40 h40' k40 k40' m40 m40' | h42 h42' k42 k42' m42 m42' | h44 h44' k44 k44' m44 m44'.
w3 basis: om3 = w31 dP1/dmu + w33 dP3/dmu (ht4_solve odd convention, as derive_b4_v2)."""
import numpy as np
from scipy.interpolate import CubicSpline
NAMES = ['w31', 'w33', 'h40', 'k40', 'm40', 'h42', 'k42', 'm42', 'h44', 'k44', 'm44']
class HT4Tab:
    def __init__(self, st, ht, n_in=1500, n_out=500, rmax_fac=297.0):
        self.st = st; R = st.R; self.R = R; self.M = st.M
        rk = sorted([st.r_of_H(Hk) for Hk in st.kinks])
        edges = [2e-3*R] + rk + [R*(1-1e-9)]
        self.segs = []
        for a, b in zip(edges[:-1], edges[1:]):
            npt = max(40, int(n_in*np.log(b/a)/np.log(edges[-1]/edges[0])))
            rr = np.geomspace(a*(1+1e-9), b*(1-1e-9), npt)
            rows = np.array([self._row({'H': st.H_of_r(x)}, ht) for x in rr])
            self.segs.append((a, b, rr, rows))
        ro = np.geomspace(R*(1+1e-9), rmax_fac*R, n_out)
        rows = np.array([self._row({'r': x}, ht) for x in ro])
        self.segs.append((R, ro[-1], ro, rows)); self.rmax = ro[-1]
        self.spl = [(a, b, [CubicSpline(np.log(rr), rows[:, j]) for j in range(rows.shape[1])]) for a, b, rr, rows in self.segs]
        # m40 jumps at the kinks (outer - inner), from the matched solution
        self.jumps = []
        for x in rk:
            Hk = st.H_of_r(x)
            mi = self._row({'H': Hk*(1+1e-10)}, ht)[8]; mo = self._row({'H': Hk*(1-1e-10)}, ht)[8]
            self.jumps.append((x, mo - mi))
    @staticmethod
    def _row(pt, ht):
        i3 = ht.radial(3, pt); i4 = ht.radial(4, pt)
        out = [i3[1][0], i3[1][1], i3[3][0], i3[3][1]]
        for l in (0, 2, 4):
            d = i4[l]
            out += [d['h'][0], d['h'][1], d['k'][0], d['k'][1], d['m'][0], d['m'][1]]
        return out
    def at(self, rv):
        rv = np.atleast_1d(np.asarray(rv, float)); out = np.zeros((22, rv.size))
        lows = [s_[0] for s_ in self.spl] + [self.rmax]          # contiguous selection: no gap at R (fix 20:43 CET)
        for (a, b, sp_), hi in zip(self.spl, lows[1:]):
            sel = (rv >= a) & (rv < hi) if hi < self.rmax else (rv >= a) & (rv <= hi)
            if sel.any():
                x = np.log(rv[sel]); out[:, sel] = np.array([s(x) for s in sp_])
        lo = rv < self.spl[0][0]
        if lo.any():
            x = np.log(self.spl[0][0]); out[:, lo] = np.array([s(x) for s in self.spl[0][2]])[:, None]
        return out          # beyond rmax: zero (decaying functions; integrals are cut below rmax)
