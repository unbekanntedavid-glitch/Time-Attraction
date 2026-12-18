"""First-law test of the O(Omega^4) GR background at fixed central enthalpy.
For rigid rotation dM = Omega dJ + mu_inf dN (zero temperature, barotropic). With M = M0 + M2 W^2 + M4 W^4,
J = I W + J3 W^3, N = N0 + N2 W^2 + N4 W^4 and mu_inf = mu0 exp(-C2 W^2 - ...):
   O(W):   2 M2 = I + 2 mu0 N2
   O(W^3): 4 M4 = 3 J3 + 4 mu0 N4 - 2 mu0 C2 N2
N = int rho(H) u^t sqrt(-g) d^3x is computed here from the solver's metric functions with the same
Taylor expansion of rho(H) about H0 (rho' = E1 e^-H, rho'' = (E2 - E1) e^-H) plus the delta shells at EOS
boundaries. M, J come from the exterior fits.  This is an independent consistency test of M4 and J3:
N uses only field VALUES, the masses come from the exterior solution."""
import sys, numpy as np, sympy as sp, pickle
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from series import TS, ts_log1p, ts_pow1p
import ht4_solve as HS
from numpy.polynomial.legendre import leggauss

# ---- symbolic integrand ---------------------------------------------------------------
r, th, nu, Mb, R0, R1, R2, C2, C4 = sp.symbols('r th nu Mb R0 R1 R2 C2 C4')
J = {n: sp.Symbol(n) for n in ['h2', 'k2', 'm2', 'w1', 'h4', 'k4', 'm4', 'w3']}
s = sp.sin(th)
W = TS([0, 1])
h = TS([0, 0, J['h2'], 0, J['h4']]); k = TS([0, 0, J['k2'], 0, J['k4']]); m = TS([0, 0, J['m2'], 0, J['m4']])
om = TS([0, J['w1'], 0, J['w3'], 0])
A = TS([1]) + h*2; K = TS([1]) + k*2
WmO = W - om
X = h*2 - (K*WmO*WmO)*(sp.exp(-nu)*r**2*s**2)
dH = ts_log1p(X)*sp.Rational(-1, 2) - TS([0, 0, C2, 0, C4])
rho = TS([R0]) + dH*R1 + dH*dH*(R2/2)
f = rho*ts_pow1p(X, sp.Rational(-1, 2))*ts_pow1p(h*2, sp.Rational(1, 2))* \
    ts_pow1p(m*(-2/(r-2*Mb)), sp.Rational(-1, 2))*(sp.sqrt(r/(r-2*Mb))*r**2)*K
args = [r, th, nu, Mb, R0, R1, R2, C2, C4] + [J[n] for n in ['h2', 'k2', 'm2', 'w1', 'h4', 'k4', 'm4', 'w3']]
F = [sp.lambdify(args, sp.expand(f.c[n]), 'numpy') for n in range(5)]
DH2 = sp.lambdify(args, dH.c[2], 'numpy')

def fields(ht, H):
    """theta-arrays of the field values at enthalpy H (interior)."""
    out = {}
    r2 = ht.radial(2, {'H': H}); r4 = ht.radial(4, {'H': H})
    r1 = ht.radial(1, {'H': H}); r3 = ht.radial(3, {'H': H})
    for name, rad, f0 in (('2', r2, None), ('4', r4, None)):
        for fn in ('h', 'k', 'm'):
            v = np.zeros(HS.NTH)
            for l, d in rad.items():
                v += d[fn][0]*HS.ANG[l]['P']
            out[fn+name] = v
    out['w1'] = r1[1][0]*np.ones(HS.NTH)
    v = np.zeros(HS.NTH)
    for l, (w0, _, _) in r3.items():
        v += w0*HS.ANG[l]['B']
    out['w3'] = v
    return out

def integrand(ht, H, rr):
    s_ = ht.s
    b = s_.bg(H=H)
    rho, p, e, E1, E2 = s_.eos.state(H)
    eH = np.exp(-H)
    R0v, R1v, R2v = rho, E1*eH, (E2-E1)*eH
    fl = fields(ht, H)
    a = [b['r'], HS.TH, b['nu'], b['M'], R0v, R1v, R2v, ht.C[2], ht.C[4]] + \
        [fl[n] for n in ['h2', 'k2', 'm2', 'w1', 'h4', 'k4', 'm4', 'w3']]
    out = []
    for n in range(5):
        v = np.broadcast_to(F[n](*a), (HS.NTH,))     # sqrt(-g) carries sin th: d^3x -> dr d(cos th) dphi
        out.append(2*np.pi*np.sum(HS.WG*v))
    return np.array(out)

def baryon(ht, NG=48):
    s_ = ht.s
    tot = np.zeros(5)
    xg, wg = leggauss(NG)
    for i, (Ha, Hb_, outer, _) in enumerate(s_.segs):
        if not outer:
            ra = 0.0 if i == 0 else s_.r_of_H(Ha); rb = s_.r_of_H(Hb_)
            for x, w in zip(xg, wg):
                rr = 0.5*(ra+rb) + 0.5*(rb-ra)*x
                H = s_.H_of_r(rr)
                tot += 0.5*(rb-ra)*w*integrand(ht, H, rr)
        else:
            va, vb = Ha**(1/s_.P_OUT), 0.0
            for x, w in zip(xg, wg):
                v = 0.5*(va+vb) + 0.5*(vb-va)*x
                H = v**s_.P_OUT
                rr, mm = s_.rm_of_H(H); _, p, e, _, _ = s_.eos.state(H)
                drdH = -rr*(rr-2*mm)/(mm+4*np.pi*rr**3*p)
                tot += 0.5*(vb-va)*w*integrand(ht, H, rr)*drdH*s_.dHdv(v, True)
    # delta shells (order 4): 1/2 [rho'] dH2^2 delta(H0 - Hk)
    shell = 0.0
    for Hk, dE1 in s_.eos.E1_jumps():
        if not (0 < Hk < s_.Hc):
            continue
        Hq = Hk*(1+1e-12)
        b = s_.bg(H=Hq); rr, mm = b['r'], b['M']
        fl = fields(ht, Hq)
        a = [rr, HS.TH, b['nu'], mm, 0, 0, 0, ht.C[2], ht.C[4]] + \
            [fl[n] for n in ['h2', 'k2', 'm2', 'w1', 'h4', 'k4', 'm4', 'w3']]
        d2 = np.broadcast_to(DH2(*a), (HS.NTH,))
        dHdr = -(mm+4*np.pi*rr**3*b['P0'])/(rr*(rr-2*mm))
        val = 2*np.pi*np.sum(HS.WG*0.5*dE1*np.exp(-Hk)*d2**2)*np.sqrt(rr/(rr-2*mm))*rr**2/abs(dHdr)
        shell += val*HS.SHELL_SCALE
    tot[4] += shell
    return tot, shell

if __name__ == '__main__':
    eos = sys.argv[1] if len(sys.argv) > 1 else 'SLy'; Mt = float(sys.argv[2]) if len(sys.argv) > 2 else 1.4
    st = HS.Star(eos, Mt); ht = HS.HT4(st, verbose=False)
    for n in (1, 2, 3, 4):
        ht.solve_order(n)
    I, _ = ht.J_of(1); M2, _ = ht.mass_of(2); J3, _ = ht.J_of(3); M4, dM4 = ht.mass_of(4)
    res = {}
    print('shell_log', getattr(ht, 'shell_log', None)[:len(st.kinks)] if getattr(ht, 'shell_log', None) else None, 'mu0', np.sqrt(1-2*st.M/st.R))
    for NG in (48,):
        N, sh = baryon(ht, NG)
        res[NG] = N
        mu0 = np.sqrt(1-2*st.M/st.R)
        lhs2, rhs2 = 2*M2, I + 2*mu0*N[2]
        lhs4, rhs4 = 4*M4, 3*J3 + 4*mu0*N[4] - 2*mu0*ht.C[2]*N[2]
        print('NG %d  N0 %.8f  N2 %.6f  N4 %.3f (shell %.3f) | O(W): 2M2 %.6f vs %.6f (rel %.2e) | O(W^3): 4M4 %.2f vs %.2f (rel %.2e)'
              % (NG, N[0], N[2], N[4], sh, lhs2, rhs2, (lhs2-rhs2)/lhs2, lhs4, rhs4, (lhs4-rhs4)/lhs4), flush=True)
    print('VALUES I %.10g M2 %.10g J3 %.10g M4 %.10g C2 %.10g C4 %.10g RSTART %g RFIT0 %g' % (I, M2, J3, M4, ht.C[2], ht.C[4], HS.HT4.R_START, HS.HT4.RFIT0), flush=True)
    tag = '_rs%g' % HS.HT4.R_START + ('' if HS.HT4.RFIT0 == 0.02 else '_rf%g' % HS.HT4.RFIT0)
    pickle.dump(dict(I=I, M2=M2, J3=J3, M4=M4, N=res, C2=ht.C[2], C4=ht.C[4], RSTART=HS.HT4.R_START, RFIT0=HS.HT4.RFIT0),
                open(HS.ROOT+'/results/firstlaw_%s_%s%s.pkl' % (eos, Mt, tag), 'wb'))
