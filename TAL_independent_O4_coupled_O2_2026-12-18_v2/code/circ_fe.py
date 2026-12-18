"""circ_fe.py npz... : finite-element spectrum of the quadratic operator of the meridional O(Omega^2) aether fields (p0, p2, q2).
Linear elements in s = ln r, midpoint rule; Dirichlet 0 at the outer node, natural condition at r0. Reports the smallest |eigenvalues|
of the diagonally scaled stiffness matrix per field block and coupled, to detect zero (homogeneous/gauge) modes."""
import sys, numpy as np
from scipy.linalg import eigh
for f in sys.argv[1:]:
    d = np.load(f); sg = d['sg']; H = d['H']; n = 3; N = sg.size
    r = np.exp(sg); hm = 0.5*(H[:, :, 1:] + H[:, :, :-1]); dr = np.diff(r)
    A = np.zeros((n*N, n*N))
    for k in range(N-1):
        # Z = (y_r (n), y (n)) = G @ (y_k (n), y_k1 (n))
        G = np.zeros((2*n, 2*n))
        for i in range(n):
            G[i, i] = -1/dr[k]; G[i, n+i] = 1/dr[k]; G[n+i, i] = 0.5; G[n+i, n+i] = 0.5
        Ke = G.T @ hm[:, :, k] @ G*dr[k]
        idx = [n*k+i for i in range(n)] + [n*(k+1)+i for i in range(n)]
        A[np.ix_(idx, idx)] += Ke
    keep = np.arange(n*(N-1))
    Mm = np.zeros((n*N, n*N))
    for k in range(N-1):
        for i in range(n):
            a_, b_ = n*k+i, n*(k+1)+i
            Mm[a_, a_] += dr[k]/3; Mm[b_, b_] += dr[k]/3; Mm[a_, b_] += dr[k]/6; Mm[b_, a_] += dr[k]/6
    A = A[np.ix_(keep, keep)]; Mm = Mm[np.ix_(keep, keep)]
    wg = eigh(-A, Mm, eigvals_only=True, subset_by_index=[0, 5])
    print(f, 'generalized (mass-matrix) smallest eigenvalues of -A [km^-? per unit y^2 dr]:', np.array2string(wg, precision=4))
    D = np.sqrt(np.abs(np.diag(A))); D[D == 0] = 1.0
    S = A/D[:, None]/D[None, :]
    w = eigh(S, eigvals_only=True)
    aw = np.sort(np.abs(w))
    print(f, 'N', N, 'coupled: smallest |lam|', np.array2string(aw[:5], precision=3), 'n_neg', int(np.sum(w < 0)), 'n_pos', int(np.sum(w > 0)))
    for i, nm in enumerate(['p0', 'p2', 'q2']):
        sel = keep[keep % n == i]
        Si = S[np.ix_(sel, sel)]; wi = eigh(Si, eigvals_only=True); awi = np.sort(np.abs(wi))
        print('   block', nm, 'smallest |lam|', np.array2string(awi[:4], precision=3), 'n_neg', int(np.sum(wi < 0)), 'n_pos', int(np.sum(wi > 0)))
