"""Session 6: collocation solve (scipy solve_bvp, log-r variable, canonical first-order form) of the (1,0) aether sector
derived in derive_ae10.py; returns L_w2 = int l2 dr (quadrature) and the boundary identity value (Euler: l2 homogeneous quadratic
=> int l2 = 1/2 [F P_F + G P_G] at the ends, for a solution). Not B-splines (independence from the old code)."""
import os, sys, pickle, numpy as np, sympy as sp
from scipy.integrate import solve_bvp, quad, solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = pickle.load(open(ROOT + '/derivation/ae10.pkl', 'rb'))
L2 = D['L2']
f, fp, g, gp, nup, mm, mp, nu0, r = sp.symbols('f fp g gp nup mm mp nu0 r')
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
PF = sp.diff(L2, fp); PG = sp.diff(L2, gp)
pf, pg = sp.symbols('pf pg')
solv = sp.solve([sp.Eq(pf, PF), sp.Eq(pg, PG)], [fp, gp], dict=True)[0]
EF = sp.diff(L2, f).subs(solv); EG = sp.diff(L2, g).subs(solv)
args = (r, f, g, pf, pg, nup, mm, mp, nu0, c1, c2, c3, c4)
_fp = sp.lambdify(args, solv[fp], 'numpy'); _gp = sp.lambdify(args, solv[gp], 'numpy')
_EF = sp.lambdify(args, EF, 'numpy'); _EG = sp.lambdify(args, EG, 'numpy')
_L2 = sp.lambdify((r, f, g, fp, gp, nup, mm, mp, nu0, c1, c2, c3, c4), L2, 'numpy')
_PF = sp.lambdify((r, f, g, fp, gp, nup, mm, mp, nu0, c1, c2, c3, c4), PF, 'numpy')
_PG = sp.lambdify((r, f, g, fp, gp, nup, mm, mp, nu0, c1, c2, c3, c4), PG, 'numpy')

class Background:
    """Static TOV background on a fine log-r table from ht4_solve.Star (my own step-1 code)."""
    def __init__(self, star, n=4000):
        self.star = star; R = star.R
        Hs = np.concatenate([np.linspace(star.Hc*(1-1e-9), star.Hc*1e-3, n), np.geomspace(star.Hc*1e-3, star.Hc*1e-9, 400)])
        rr = []; mmv = []; P = []; e = []; nu = []
        for H in Hs:
            b = star.bg(H=H); rr.append(b['r']); mmv.append(b['M']); P.append(b['P0']); e.append(b['e0']); nu.append(b['nu'])
        ri = np.array(rr); _, idx = np.unique(ri, return_index=True)
        self.ri = ri[idx]; self.mi = np.array(mmv)[idx]; self.Pi = np.array(P)[idx]; self.ei = np.array(e)[idx]; self.nui = np.array(nu)[idx]
        from scipy.interpolate import PchipInterpolator as PI
        self._m = PI(self.ri, self.mi); self._P = PI(self.ri, self.Pi); self._e = PI(self.ri, self.ei); self._nu = PI(self.ri, self.nui)
        self.rmin = self.ri[0]; self.ec = self.ei[0]; self.Pc = self.Pi[0]; self.nuc = self.nui[0]
    def at(self, rv):
        rv = np.asarray(rv, float); R = self.star.R; M = self.star.M
        ins = rv < R
        m = np.where(ins, 0.0, M); P = np.zeros_like(rv); e = np.zeros_like(rv); nu = np.log(1-2*M/np.maximum(rv, R))
        ri = np.clip(rv[ins], self.rmin, R)
        # below the first table radius: centre Taylor (m ~ 4pi/3 ec r^3)
        m_in = self._m(ri); e_in = self._e(ri); P_in = self._P(ri); nu_in = self._nu(ri)
        small = rv[ins] < self.rmin
        if np.any(small):
            ec = self.ec; rs_ = rv[ins][small]
            m_in[small] = 4*np.pi/3*ec*rs_**3; e_in[small] = ec; P_in[small] = self.Pc; nu_in[small] = self.nuc
        m[ins] = m_in; P[ins] = P_in; e[ins] = e_in; nu[ins] = nu_in
        nupv = 2*(m + 4*np.pi*rv**3*P)/(rv*(rv-2*m))
        mpv = 4*np.pi*rv**2*e
        return nupv, m, mpv, nu

def solve(bgd, cs, r0fac=1e-3, routfac=200.0, tol=1e-8, nmesh=3000, verbose=False):
    R = bgd.star.R
    s0, s1 = np.log(r0fac*R), np.log(routfac*R)
    def rhs(s, y):
        rv = np.exp(s); nupv, m, mpv, nu = bgd.at(rv)
        A = (rv, y[0], y[1], y[2], y[3], nupv, m, mpv, nu) + tuple(cs)
        return rv*np.vstack([_fp(*A), _gp(*A), _EF(*A), _EG(*A)])
    def bc(ya, yb):
        rv = np.exp(s0); nupv, m, mpv, nu = bgd.at(np.array([rv]))
        A = (rv, ya[0], ya[1], ya[2], ya[3], nupv[0], m[0], mpv[0], nu[0]) + tuple(cs)
        return np.array([ya[0]-ya[1], _fp(*A), yb[0]-1.0, yb[1]-1.0])
    # mesh: dense inside the star and near the surface
    sR = np.log(R)
    mesh = np.unique(np.concatenate([np.linspace(s0, sR, nmesh//2), np.linspace(sR, s1, nmesh//2)]))
    y0 = np.zeros((4, mesh.size)); y0[0] = 1; y0[1] = 1
    sol = solve_bvp(rhs, bc, mesh, y0, tol=tol, max_nodes=2000000, verbose=2 if verbose else 0)
    if not sol.success:
        raise RuntimeError(sol.message)
    # quadrature of l2 on the solution, split at R
    def l2_of(rv):
        rv = np.atleast_1d(rv); y = sol.sol(np.log(rv)); nupv, m, mpv, nu = bgd.at(rv)
        A = (rv, y[0], y[1], y[2], y[3], nupv, m, mpv, nu) + tuple(cs)
        fpv = _fp(*A); gpv = _gp(*A)
        return _L2(rv, y[0], y[1], fpv, gpv, nupv, m, mpv, nu, *cs)
    xs = np.linspace(s0, s1, 200001)
    rv = np.exp(xs); vals = l2_of(rv)*rv
    from scipy.integrate import simpson
    Lq = simpson(vals, x=xs)
    ya = sol.sol(s0); yb = sol.sol(s1)
    Lb = 0.5*((yb[0]*yb[2] + yb[1]*yb[3]) - (ya[0]*ya[2] + ya[1]*ya[3]))
    return dict(Lq=Lq, Lb=Lb, sol=sol, nodes=sol.x.size, rms=float(np.max(sol.rms_residuals)), F0=float(ya[0]))
