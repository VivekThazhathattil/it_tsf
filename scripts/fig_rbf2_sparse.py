"""Sparse LU, FMM low rank, SPH vs RBF, RBF-FD stencils for rbf2."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, figstyle as fs, matplotlib.pyplot as plt
from scipy.spatial import cKDTree
def lap2d(n):
    T = sp.diags([-1, 2, -1], [-1, 0, 1], shape=(n, n)); I = sp.identity(n); return (sp.kron(I, T)+sp.kron(T, I)).tocsc()
for n in (30, 60, 120):
    A = lap2d(n); row = [n, n*n, A.nnz]
    for ps in ('NATURAL', 'COLAMD', 'MMD_AT_PLUS_A'):
        t0 = time.time(); lu = sla.splu(A, permc_spec=ps, diag_pivot_thresh=0.0 if False else 1.0); row.append((ps, lu.L.nnz+lu.U.nnz, round(time.time()-t0, 3)))
    print("Poisson", row, " dense n^2*8B (GB):", (n*n)**2*8/1e9)
n = 20; A = lap2d(n); fig, ax = plt.subplots(1, 3, figsize=(11, 3.6)); ax[0].spy(A, markersize=1.5, color='k'); ax[0].set_title('')
for a, ps, lab in ((ax[1], 'NATURAL', 'natural'), (ax[2], 'COLAMD', 'COLAMD')):
    lu = sla.splu(A, permc_spec=ps, diag_pivot_thresh=1.0, options=dict(SymmetricMode=False)); M = (lu.L+lu.U).tocsc(); a.spy(M, markersize=1.2, color='r' if ps == 'NATURAL' else 'b')
    print(ps, "n=20 nnz(L+U)", M.nnz); a.set_xlabel(f'{lab}: {M.nnz} nonzeros')
ax[0].set_xlabel(f'$A$: {A.nnz} nonzeros')
for a in ax: a.set_xticks([]); a.set_yticks([])
fs.save(fig, 'ch32_rbf2_lu', params=dict(n=20))
# FMM low rank
rng = np.random.default_rng(0)
def rank(K, tol=1e-8): s = np.linalg.svd(K, compute_uv=False); return int((s > tol*s[0]).sum())
kern = {'1/r': lambda r: 1/r, 'Gaussian eps=1': lambda r: np.exp(-r**2), 'MQ eps=1': lambda r: np.sqrt(1+r**2), 'PHS r^3': lambda r: r**3}
for sep in (4.0, 1.5):
    Xa = rng.random((300, 3)); Xb = rng.random((300, 3))+np.array([sep, 0, 0]); R = np.linalg.norm(Xa[:, None]-Xb[None], axis=-1)
    print("separation", sep, {k: rank(f(R)) for k, f in kern.items()}, " block 300x300")
for tol in (1e-4, 1e-8, 1e-12):
    Xa = rng.random((300, 3)); Xb = rng.random((300, 3))+np.array([4., 0, 0]); R = np.linalg.norm(Xa[:, None]-Xb[None], axis=-1); print("tol", tol, {k: rank(f(R), tol) for k, f in kern.items()})
# SPH vs RBF-PS, periodic 1D jittered nodes
N = 40; L = 2*np.pi; dx = L/N
for jit in (0.0, 0.3):
    rg = np.random.default_rng(3); x = (np.arange(N)+jit*(rg.random(N)-0.5)*2)*dx; fN = np.sin(x); dN = np.cos(x)
    def per(d): return (d+L/2) % L-L/2
    d = per(x[:, None]-x[None])
    for hh in (1.0, 1.5, 2.0):
        hs = hh*dx; W = lambda r: np.exp(-(r/hs)**2)/(hs*np.sqrt(np.pi)); dW = lambda r: -2*r/hs**2*W(r)
        rho = W(d).sum(1); V = 1/rho; fd_sph = ((fN[None]-fN[:, None])*dW(d)*V[None]).sum(1)   # gradient (f_j - f_i) dW V_j
        print(f"jitter {jit}: SPH h={hh}dx: max err of f' {np.abs(fd_sph-dN).max():.3e}   (density ratio min/max {rho.min()*dx:.2f}/{rho.max()*dx:.2f})")
    best = None
    for e in (0.3, 0.5, 0.8, 1.2, 2):
        eps = e/dx; Phi = np.exp(-(eps*d)**2); Dphi = -2*eps**2*d*Phi; c = np.linalg.lstsq(Phi, fN, rcond=1e-13)[0]; err = np.abs(Dphi@c-dN).max()
        if np.linalg.cond(Phi) < 1e15: best = min(best, (err, e, np.linalg.cond(Phi))) if best else (err, e, np.linalg.cond(Phi))
        print(f"   RBF-PS (periodic images ignored? no: nearest image) eps*dx={e}: err {err:.2e} cond {np.linalg.cond(Phi):.1e}")
# RBF-FD weights: 1D example, PHS + poly reproduces FD
def fd_weights(xc, xs, L_op, m, deg):
    n = len(xs); d = np.linalg.norm(xs[:, None]-xs[None], axis=-1); A = d**m; dim = xs.shape[1]
    from itertools import product
    mons = [a for a in product(range(deg+1), repeat=dim) if sum(a) <= deg]; Pm = np.array([[np.prod((p-xc)**np.array(a)) for a in mons] for p in xs]); nm = len(mons)
    M = np.block([[A, Pm], [Pm.T, np.zeros((nm, nm))]]); r = np.linalg.norm(xs-xc, axis=1)
    if L_op == 'lap': rhs = np.r_[(m*(m+dim-2)*r**(m-2)) if m > 2 or dim > 2 else np.zeros(n), [ (2.0 if sum(a) == 2 and max(a) == 2 else 0.0) for a in mons]]
    return np.linalg.solve(M, rhs)[:n]
h = 0.1; xs = np.array([[-h], [0.], [h]]); print("1D PHS r^3 deg2 weights for u'': ", fd_weights(np.array([0.]), xs, 'lap', 3, 2)*h*h)
xs5 = np.array([[-2*h], [-h], [0.], [h], [2*h]]); print("5 pts r^3 deg 4 weights*h^2:", fd_weights(np.array([0.]), xs5, 'lap', 3, 4)*h*h, " (classical 4th-order: -1/12,4/3,-5/2,4/3,-1/12 =", [-1/12, 4/3, -5/2, 4/3, -1/12], ")")
# 2D Laplacian order tests on perturbed grid
fx = lambda p: np.sin(2*p[:, 0])*np.cos(3*p[:, 1])+np.exp(p[:, 0]*p[:, 1]); lapf = lambda p: -13*np.sin(2*p[:, 0])*np.cos(3*p[:, 1])+(p[:, 0]**2+p[:, 1]**2)*np.exp(p[:, 0]*p[:, 1])
def test(Nn, m, deg, nst):
    hh = 1/Nn; g = np.arange(-2, Nn+3)*hh; P = np.array([(a, b) for a in g for b in g]); P = P+0.2*hh*(np.random.default_rng(1).random(P.shape)-0.5)
    tr = cKDTree(P); cen = np.array([(a, b) for a in np.linspace(0.3, 0.7, 7) for b in np.linspace(0.3, 0.7, 7)]); err = 0
    for c in cen:
        _, idx = tr.query(c, nst); xs = P[idx]; w = fd_weights(c, xs, 'lap', m, deg); err = max(err, abs(w@fx(xs)-lapf(c[None])[0]))
    return err
for m, deg, nst in ((3, 2, 12), (3, 2, 20), (5, 3, 20), (5, 4, 30), (7, 5, 40)):
    e = [test(Nn, m, deg, nst) for Nn in (10, 20, 40)]; print(f"2D RBF-FD Laplacian phi=r^{m}, poly deg {deg}, stencil {nst} (poly terms {(deg+1)*(deg+2)//2}): errors", ["%.2e" % x for x in e], "rates", np.round(-np.diff(np.log2(e)), 2))
# global PHS collocation for u''=-pi^2 sin(pi x), u(0)=u(1)=0 (Dirichlet rows replace PDE rows at the walls)
print("--- 1D wall-bounded collocation, phi=r^5 + cubic poly")
for Nn in (11, 21, 41, 81):
    x = np.linspace(0, 1, Nn); r = np.abs(x[:, None]-x[None]); deg = 3; Pm = np.vander(x, deg+1, increasing=True)
    A = r**5; Axx = 20*r**3; Pxx = np.zeros_like(Pm); Pxx[:, 2] = 2; Pxx[:, 3] = 6*x
    M = np.block([[A, Pm], [Pm.T, np.zeros((deg+1, deg+1))]]); Mxx = np.block([[Axx, Pxx], [np.zeros((deg+1, Nn+deg+1))]])
    rhs = np.r_[-np.pi**2*np.sin(np.pi*x), np.zeros(deg+1)]
    # collocation in coefficient space: rows of PDE at interior nodes, boundary rows u=0, plus moment conditions
    S = Mxx.copy(); S[0, :] = M[0, :]; S[Nn-1, :] = M[Nn-1, :]; S[Nn:, :] = M[Nn:, :]; rr = rhs.copy(); rr[0] = rr[Nn-1] = 0
    c = np.linalg.solve(S, rr); u = M[:Nn]@c; print(Nn, "max err", np.abs(u-np.sin(np.pi*x)).max())
# time to build one RBF-FD stencil (n=30, deg 3) and N stencils
t0 = time.time(); rg = np.random.default_rng(0)
for _ in range(500):
    xs = rg.random((30, 2)); fd_weights(xs.mean(0), xs, 'lap', 5, 3)
print("ms per stencil (n=30, deg 3, numpy, incl. python overhead):", (time.time()-t0)/500*1e3, " flops estimate (2/3)(40)^3 =", 2/3*40**3)
