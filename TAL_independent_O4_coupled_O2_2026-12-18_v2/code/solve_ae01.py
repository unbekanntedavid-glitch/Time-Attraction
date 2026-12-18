"""Session 6: (0,1) aether rotation field A(r) (u^ph = Omega A) on the O(Omega) slow-rotation metric; frame dragging w1(r) from
my step-1 HT code (ht4_solve.HT4.solve_order(1)); collocation (solve_bvp) in log r, canonical (A, P_A). Centre A'(r0)=0, far A(rout)=0."""
import os, sys, pickle, numpy as np, sympy as sp
from scipy.integrate import solve_bvp, simpson
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
L = pickle.load(open(ROOT + '/derivation/ae01.pkl', 'rb'))['L']
a, ap, w, wp, nup, mm, mp, nu0, r = sp.symbols('a ap w wp nup mm mp nu0 r')
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
pa = sp.Symbol('pa')
P = sp.diff(L, ap); sol_ap = sp.solve(sp.Eq(pa, P), ap)[0]
E = sp.diff(L, a).subs(ap, sol_ap)
args = (r, a, pa, w, wp, nup, mm, mp, nu0, c1, c2, c3, c4)
_ap = sp.lambdify(args, sol_ap, 'numpy'); _E = sp.lambdify(args, E, 'numpy')
_P = sp.lambdify((r, a, ap, w, wp, nup, mm, mp, nu0, c1, c2, c3, c4), P, 'numpy')
_L = sp.lambdify((r, a, ap, w, wp, nup, mm, mp, nu0, c1, c2, c3, c4), L, 'numpy')

class Drag:
    """omega/Omega = w1(r) and w1'(r) on a log-r table from the step-1 solver."""
    def __init__(self, star, ht, n=1500):
        R = star.R
        ri = np.geomspace(1e-4*R, 0.999999*R, n); ro = np.geomspace(R, 300*R*0.99, 600)[1:]
        self.J = ht.J_of(1)[0]
        vals = []
        for x in ri:
            Y = ht._state(1, {'H': star.H_of_r(x)}); vals.append((Y[0], Y[1]))
        for x in ro:
            Y = ht._state(1, {'r': x}); vals.append((Y[0], Y[1]))
        rr = np.concatenate([ri, ro]); v = np.array(vals)
        self.rr = rr; self.w = v[:, 0]; self.wp = v[:, 1]; self.R = R; self.rmax = ro[-1]
        self._w = CubicSpline(np.log(rr), self.w); self._wp = CubicSpline(np.log(rr), self.wp)
    def at(self, rv):
        rv = np.asarray(rv, float)
        far = rv >= self.rmax
        wv = np.where(far, 2*self.J/rv**3, self._w(np.log(np.clip(rv, self.rr[0], self.rmax))))
        wpv = np.where(far, -6*self.J/rv**4, self._wp(np.log(np.clip(rv, self.rr[0], self.rmax))))
        return wv, wpv

def solve(bgd, drag, cs, r0fac=2e-3, routfac=200.0, tol=1e-9, nmesh=3000, outer='robin', verbose=0):
    sneg = 0.5 - np.sqrt(0.25 + 3*(cs[0]-cs[2])/cs[0])   # flat indicial c1 s(s-1) = 3(c1-c3), decaying root
    R = bgd.star.R; s0, s1 = np.log(r0fac*R), np.log(routfac*R)
    def coef(rv):
        nupv, m, mpv, nu = bgd.at(rv); wv, wpv = drag.at(rv); return wv, wpv, nupv, m, mpv, nu
    def rhs(s, y):
        rv = np.exp(s); wv, wpv, nupv, m, mpv, nu = coef(rv)
        Aa = (rv, y[0], y[1], wv, wpv, nupv, m, mpv, nu) + tuple(cs)
        return rv*np.vstack([_ap(*Aa), _E(*Aa)])
    def bc(ya, yb):
        rv = np.array([np.exp(s0)]); wv, wpv, nupv, m, mpv, nu = coef(rv)
        Aa = (rv[0], ya[0], ya[1], wv[0], wpv[0], nupv[0], m[0], mpv[0], nu[0]) + tuple(cs)
        if outer == 'dir':
            return np.array([_ap(*Aa), yb[0]])
        rb = np.array([np.exp(s1)]); wv2, wpv2, nupv2, m2, mpv2, nu2 = coef(rb)
        Ab = (rb[0], yb[0], yb[1], wv2[0], wpv2[0], nupv2[0], m2[0], mpv2[0], nu2[0]) + tuple(cs)
        return np.array([_ap(*Aa), _ap(*Ab) - sneg*yb[0]/rb[0]])
    sR = np.log(R)
    mesh = np.unique(np.concatenate([np.linspace(s0, sR, nmesh//2), np.linspace(sR, s1, nmesh//2)]))
    y0 = np.zeros((2, mesh.size))
    sol = solve_bvp(rhs, bc, mesh, y0, tol=tol, max_nodes=2000000, verbose=verbose)
    if not sol.success:
        raise RuntimeError(sol.message)
    xs = np.linspace(s0, s1, 200001); rv = np.exp(xs)
    def lval(Afac=1.0, bump=None):
        y = sol.sol(xs); wv, wpv, nupv, m, mpv, nu = coef(rv)
        Aa = (rv, y[0], y[1], wv, wpv, nupv, m, mpv, nu) + tuple(cs)
        A = y[0]; Ap = _ap(*Aa)
        if bump is not None:
            A = A + bump[0]; Ap = Ap + bump[1]
        return simpson(_L(rv, Afac*A, Afac*Ap, wv, wpv, nupv, m, mpv, nu, *cs)*rv, x=xs)
    LA = lval()
    # stationarity: d/dlam L(lam*A) at lam=1 (central difference) and a localized bump
    h = 1e-4
    dlam = (lval(1+h) - lval(1-h))/(2*h)
    sc = 0.3*R; b = np.exp(-((rv-0.5*R)/sc)**2); bp = -2*(rv-0.5*R)/sc**2*b
    amp = 1e-3*np.max(np.abs(sol.y[0])) if np.max(np.abs(sol.y[0])) > 0 else 1e-3
    dbump = (lval(bump=(amp*b, amp*bp)) - lval(bump=(-amp*b, -amp*bp)))/(2*amp)
    return dict(LA=LA, dlam=dlam, dbump=dbump, A0=float(sol.sol(s0)[0]), nodes=sol.x.size, sol=sol)
