"""Piecewise-polytrope EOS of Read, Lackey, Owen & Friedman, Phys. Rev. D 79, 124032 (2009),
arXiv:0812.2163: Eqs. (5)-(8), Table II (SLy crust, 4 pieces), Table III (core: log10 p1, Gamma1..3)
with rho1 = 10^14.7 g/cm^3, rho2 = 10^15 g/cm^3. Crust/core joined at the intersection of the first
core piece with the crust (Read et al., Sec. IV). Table II K_i give p/c^2 in g/cm^3 (checked: only with
this reading does the crust meet the core curve at ~1e14 g/cm^3); the core p1 is in dyn/cm^2.
Units used by the solver: G = c = 1, lengths in km.  Constants: CODATA 2018 G and c, IAU 2015 nominal
solar mass parameter (Resolution B3)."""
import numpy as np

G_CGS = 6.67430e-8          # CODATA 2018
C_CGS = 2.99792458e10       # exact
GM_SUN_CGS = 1.3271244e26   # IAU 2015 Resolution B3 nominal (cm^3 s^-2)
MSUN_KM = GM_SUN_CGS / C_CGS**2 / 1e5
RHO_TO_KM = G_CGS / C_CGS**2 * 1e10     # g/cm^3 -> km^-2
P_TO_KM = G_CGS / C_CGS**4 * 1e10       # dyn/cm^2 -> km^-2

CRUST = [(6.80110e-09, 1.58425, 2.44034e+07), (1.06186e-06, 1.28733, 3.78358e+11),
         (5.32697e+01, 0.62223, 2.62780e+12), (3.99874e-08, 1.35692, None)]
CORE = {'SLy': (34.384, 3.005, 2.988, 2.851), 'APR4': (34.269, 2.830, 3.445, 3.348),
        'H4': (34.669, 2.909, 2.246, 2.144), 'MPA1': (34.495, 3.446, 3.572, 2.887)}

class PiecewisePolytrope:
    def __init__(self, name):
        lp1, g1, g2, g3 = CORE[name]
        self.name = name
        rho1, rho2 = 10**14.7, 10**15.0
        p1 = 10**lp1 / C_CGS**2                # p/c^2 in g/cm^3
        K1 = p1 / rho1**g1
        K2 = p1 / rho1**g2
        K3 = K2 * rho2**g2 / rho2**g3
        # crust pieces in p/c^2 units; dividing densities recomputed as exact intersections
        Ks = [c[0] for c in CRUST]; Gs = [c[1] for c in CRUST]
        bounds = []
        for i in range(3):
            bounds.append((Ks[i]/Ks[i+1])**(1.0/(Gs[i+1]-Gs[i])))
        rho0 = (Ks[3]/K1)**(1.0/(g1-Gs[3]))
        self.K = Ks + [K1, K2, K3]
        self.G = Gs + [g1, g2, g3]
        self.rb = bounds + [rho0, rho1, rho2]          # upper bound of piece i (i=0..5)
        self.tab_bounds = [c[2] for c in CRUST[:3]]
        # a_i (Eq. 7), epsilon continuous, a_0 = 0
        a = [0.0]
        for i in range(1, 7):
            rl = self.rb[i-1]
            eps_l = (1+a[i-1])*rl + self.K[i-1]/(self.G[i-1]-1)*rl**self.G[i-1]
            a.append(eps_l/rl - 1 - self.K[i]/(self.G[i]-1)*rl**(self.G[i]-1))
        self.a = a
        # piece boundaries in enthalpy h = (eps+p)/rho (Eq. 8)
        self.hb = [1 + a[i] + self.G[i]/(self.G[i]-1)*self.K[i]*self.rb[i]**(self.G[i]-1) for i in range(6)]
        self.Hb = np.log(self.hb)   # log-enthalpy H at the 6 boundaries (ascending)
        # cgs -> km^-2: rho in km^-2; K in (km^-2)^(1-G)
        self.Kkm = [self.K[i] * RHO_TO_KM**(1-self.G[i]) for i in range(7)]

    def piece(self, H):
        return int(np.searchsorted(self.Hb, H))

    def state(self, H):
        """rho, p, eps, E1 = d eps/dH, E2s = d^2 eps/dH^2 (smooth part) in km^-2, for H > 0."""
        i = self.piece(H)
        K, Gm, a = self.Kkm[i], self.G[i], self.a[i]
        hh = np.exp(H)
        rho = ((hh-1-a)*(Gm-1)/(Gm*K))**(1.0/(Gm-1))
        p = K*rho**Gm
        eps = (1+a)*rho + K/(Gm-1)*rho**Gm
        # d eps/dH = h^2 rho^(2-G)/(G K); dh/drho = G K rho^(G-2)
        E1 = hh**2*rho**(2-Gm)/(Gm*K)
        drho_dH = hh/(Gm*K*rho**(Gm-2))
        # E2 = d E1/dH = (2 h^2 rho^(2-G) + h^2 (2-G) rho^(1-G) drho/dH)/(G K)
        if rho <= 0:
            return 0.0, 0.0, 0.0, 0.0, 0.0
        E2 = (2*hh**2*rho**(2-Gm) + hh**2*(2-Gm)*rho**(1-Gm)*drho_dH) / (Gm*K)
        return rho, p, eps, E1, E2

    def E1_jumps(self):
        """[d eps/dH] (upper minus lower) at each boundary H_k (delta shells in E2)."""
        out = []
        for k, Hk in enumerate(self.Hb):
            lo = self._E1_piece(Hk, k); hi = self._E1_piece(Hk, k+1)
            out.append((Hk, hi-lo))
        return out

    def _E1_piece(self, H, i):
        K, Gm, a = self.Kkm[i], self.G[i], self.a[i]
        hh = np.exp(H)
        rho = ((hh-1-a)*(Gm-1)/(Gm*K))**(1.0/(Gm-1))
        return hh**2*rho**(2-Gm)/(Gm*K)

class SinglePolytrope(PiecewisePolytrope):
    """Test EOS without boundaries: p = K rho^Gamma, K = 100 (G = c = M_sun = 1), Gamma = 2 (the
    standard test star of rotating-star codes); used only for the kink-free first-law test."""
    def __init__(self, name='POLY2', K=100.0, Gm=2.0):
        self.name = name
        self.G = [Gm]; self.a = [0.0]
        self.Kkm = [K*MSUN_KM**(2*(Gm-1))]
        self.Hb = np.array([0.02])     # artificial segment split (no jump), outer layer in v = H^(1/P_OUT)
        self.rb = []
        self.P_OUT = 2.0               # E2 is regular for Gamma = 2; r(H) ~ R - c H near the surface
    def piece(self, H):
        return 0
    def E1_jumps(self):
        return [(0.02, 0.0)]

class TwoPiecePolytrope(PiecewisePolytrope):
    """Kink test EOS: Gamma0 = 2, K0 = 100 (G = c = M_sun = 1) below rho_t = 6e-4 M_sun^-2 and Gamma1 = 2.5
    above (pressure and energy density continuous, E1 = d eps/dH jumps). Regular surface (n = 1), so the
    first-law test isolates the delta shell at the boundary."""
    def __init__(self, name='POLY2K'):
        self.name = name
        G0, G1 = 2.0, 2.5
        K0 = 100.0*MSUN_KM**(2*(G0-1))
        rt = 6e-4/MSUN_KM**2
        K1 = K0*rt**(G0-G1)
        self.G = [G0, G1]; self.Kkm = [K0, K1]
        eps_l = rt + K0/(G0-1)*rt**G0
        self.a = [0.0, eps_l/rt - 1 - K1/(G1-1)*rt**(G1-1)]
        self.Hb = np.array([np.log(1 + G0/(G0-1)*K0*rt**(G0-1))])
        self.rb = [rt]
        self.P_OUT = 2.0
    def piece(self, H):
        return int(np.searchsorted(self.Hb, H))
    def E1_jumps(self):
        Hk = self.Hb[0]
        return [(Hk, self._E1_piece(Hk, 1) - self._E1_piece(Hk, 0))]

def make_eos(name):
    if name == 'POLY2K':
        return TwoPiecePolytrope(name)
    return SinglePolytrope(name) if name.startswith('POLY') else PiecewisePolytrope(name)

if __name__ == '__main__':
    for nm in CORE:
        e = PiecewisePolytrope(nm)
        print(nm, 'rho bounds', ['%.6e' % x for x in e.rb], 'table crust', e.tab_bounds)
        print('   H bounds', e.Hb)
        # continuity checks of p and eps at boundaries
        for k, Hk in enumerate(e.Hb):
            vals = []
            for i in (k, k+1):
                K, Gm, a = e.Kkm[i], e.G[i], e.a[i]
                hh = np.exp(Hk); rho = ((hh-1-a)*(Gm-1)/(Gm*K))**(1/(Gm-1))
                vals.append((rho, K*rho**Gm, (1+a)*rho+K/(Gm-1)*rho**Gm))
            print('   bnd', k, 'rel jumps rho,p,eps', [abs(vals[1][j]/vals[0][j]-1) for j in range(3)])
        # E2 check by finite differences
        H = 0.12
        d = 1e-6
        print('   E1 fd', (e.state(H+d)[2]-e.state(H-d)[2])/(2*d), e.state(H)[3], ' E2 fd', (e.state(H+d)[3]-e.state(H-d)[3])/(2*d), e.state(H)[4])
