"""ht4_cache.py: disk cache for the GR 4th-order Hartle-Thorne background tables (st, bg, dr, tab2, tab4, I, J3, C2, C4).
Independent of (c_i, x, mode, par, rresp, NR). Saves ~7 min per star across repeated coupling/grid/convergence runs."""
import os, pickle, time
import numpy as np
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CACHE_DIR = os.path.join(ROOT, 'results', 'bg_cache')

import ht4_solve as HS
from solve_ae10 import Background
from solve_ae01 import Drag
from b2_common import HT2TabSeg
from ht4tab import HT4Tab

class CachedHT2:
    def __init__(self, segs, rmax):
        self.segs = segs; self.rmax = rmax
        self.spl = [(a, b, [CubicSpline(np.log(rr), rows[:, j]) for j in range(rows.shape[1])]) for a, b, rr, rows in segs]
    def at(self, rv):
        rv = np.atleast_1d(np.asarray(rv, float)); out = np.zeros((len(self.spl[0][2]), rv.size))
        lows = [s_[0] for s_ in self.spl] + [self.rmax]
        for (a, b, sp_), hi in zip(self.spl, lows[1:]):
            sel = (rv >= a) & (rv < hi) if hi < self.rmax else (rv >= a) & (rv <= hi)
            if sel.any():
                x = np.log(rv[sel]); out[:, sel] = np.array([s(x) for s in sp_])
        lo = rv < self.spl[0][0]
        if lo.any():
            x = np.log(self.spl[0][0]); out[:, lo] = np.array([s(x) for s in self.spl[0][2]])[:, None]
        return out

class CachedHT4:
    def __init__(self, segs, rmax, jumps, jumps_all):
        self.segs = segs; self.rmax = rmax; self.jumps = jumps; self.jumps_all = jumps_all
        self.spl = [(a, b, [CubicSpline(np.log(rr), rows[:, j]) for j in range(rows.shape[1])]) for a, b, rr, rows in segs]
    def at(self, rv):
        rv = np.atleast_1d(np.asarray(rv, float)); out = np.zeros((22, rv.size))
        lows = [s_[0] for s_ in self.spl] + [self.rmax]
        for (a, b, sp_), hi in zip(self.spl, lows[1:]):
            sel = (rv >= a) & (rv < hi) if hi < self.rmax else (rv >= a) & (rv <= hi)
            if sel.any():
                x = np.log(rv[sel]); out[:, sel] = np.array([s(x) for s in sp_])
        lo = rv < self.spl[0][0]
        if lo.any():
            x = np.log(self.spl[0][0]); out[:, lo] = np.array([s(x) for s in self.spl[0][2]])[:, None]
        return out

class CachedDrag:
    def __init__(self, J, R, M, r_in, w_in, wp_in):
        self.J = J; self.R = R; self.M = M
        self._w = CubicSpline(r_in, w_in)
        self._wp = CubicSpline(r_in, wp_in)
        self.rmin = float(r_in[0])
    def at(self, rv):
        rv = np.atleast_1d(np.asarray(rv, float))
        w = np.empty_like(rv); wp = np.empty_like(rv)
        ins = rv < self.R
        if np.any(ins):
            ri = np.clip(rv[ins], self.rmin, self.R)
            w[ins] = self._w(ri); wp[ins] = self._wp(ri)
        out = ~ins
        if np.any(out):
            ro = rv[out]
            w[out] = 2.0 * self.J / ro**3
            wp[out] = -6.0 * self.J / ro**4
        return w, wp

def get_ht4_background(eos, M, rmax_fac=300.0, use_cache=True, verbose=True):
    os.makedirs(CACHE_DIR, exist_ok=True)
    key = f"{eos}_{float(M):.3f}_r{int(rmax_fac)}.pkl"
    path = os.path.join(CACHE_DIR, key)
    if use_cache and os.path.exists(path):
        with open(path, 'rb') as fp:
            d = pickle.load(fp)
        st = HS.Star(eos, float(M))
        bg = Background(st)
        dr = CachedDrag(d['I'], st.R, st.M, d['dr_r'], d['dr_w'], d['dr_wp'])
        tab2 = CachedHT2(d['tab2_segs'], d['tab2_rmax'])
        tab4 = CachedHT4(d['tab4_segs'], d['tab4_rmax'], d['jumps'], d['jumps_all'])
        if verbose:
            print(f"[bg] Loaded cached HT4 bg {key} (I={d['I']:.6f}, J3={d['J3']:.4f})", flush=True)
        return dict(st=st, bg=bg, dr=dr, tab2=tab2, tab4=tab4, I=d['I'], J3=d['J3'], C2=d['C2'], C4=d['C4'])

    t0 = time.time()
    st = HS.Star(eos, float(M))
    bg = Background(st)
    ht = HS.HT4(st, rmax_fac=rmax_fac, verbose=False)
    for n in (1, 2, 3, 4):
        ht.solve_order(n)
    dr_full = Drag(st, ht)
    I_val = float(dr_full.J)
    J3_val = float(ht.J_of(3)[0])
    C2_val = float(ht.C[2])
    C4_val = float(ht.C[4])
    tab2_full = HT2TabSeg(st, ht, n=600)
    tab4_full = HT4Tab(st, ht, n_in=1500, n_out=800, rmax_fac=min(297.0, rmax_fac - 3.0))

    # Extract HT2TabSeg segments for serialization
    # Note: HT2TabSeg stores self.segs = [(a, b, rr, rows)]? Let's sample or inspect
    # Build clean tab2 segs directly on same edges as HT4Tab
    R = st.R
    rk = sorted([st.r_of_H(Hk) for Hk in st.kinks])
    edges = [2e-3 * R] + rk + [R * (1 - 1e-9)]
    t2_segs = []
    for a_, b_ in zip(edges[:-1], edges[1:]):
        npt = max(40, int(1200 * np.log(b_ / a_) / np.log(edges[-1] / edges[0])))
        rr = np.geomspace(a_ * (1 + 1e-9), b_ * (1 - 1e-9), npt)
        rows = tab2_full.at(rr).T
        t2_segs.append((a_, b_, rr, rows))
    ro = np.geomspace(R * (1 + 1e-9), (min(297.0, rmax_fac - 3.0)) * R, 800)
    t2_segs.append((R, ro[-1], ro, tab2_full.at(ro).T))

    # Sample Drag on interior
    r_in = np.geomspace(1e-4 * R, R, 2000)
    w_in, wp_in = dr_full.at(r_in)

    payload = dict(
        eos=eos, M=float(M), rmax_fac=rmax_fac,
        I=I_val, J3=J3_val, C2=C2_val, C4=C4_val,
        dr_r=r_in, dr_w=w_in, dr_wp=wp_in,
        tab2_segs=t2_segs, tab2_rmax=float(ro[-1]),
        tab4_segs=tab4_full.segs, tab4_rmax=float(tab4_full.rmax),
        jumps=tab4_full.jumps, jumps_all=tab4_full.jumps_all,
    )
    if use_cache:
        with open(path, 'wb') as fp:
            pickle.dump(payload, fp)
    if verbose:
        print(f"[bg] Computed & cached HT4 bg {key} in {time.time()-t0:.1f}s (I={I_val:.6f}, J3={J3_val:.4f})", flush=True)
    return dict(st=st, bg=bg, dr=CachedDrag(I_val, st.R, st.M, r_in, w_in, wp_in),
                tab2=CachedHT2(t2_segs, float(ro[-1])),
                tab4=CachedHT4(tab4_full.segs, float(tab4_full.rmax), tab4_full.jumps, tab4_full.jumps_all),
                I=I_val, J3=J3_val, C2=C2_val, C4=C4_val)
