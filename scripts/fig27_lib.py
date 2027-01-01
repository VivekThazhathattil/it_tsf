"""Chebyshev collocation tools for chapter 27: Orr-Sommerfeld/Squire, transient growth, Rayleigh, 6th-order marginal problems."""
import numpy as np, scipy.linalg as sl
def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.hstack([2, np.ones(N-1), 2])*(-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T; dX = X-X.T; D = np.outer(c, 1/c)/(dX+np.eye(N+1)); D -= np.diag(D.sum(1)); return D, x
def ccw(N):
    """Clenshaw-Curtis weights on cos(pi j/N)."""
    th = np.pi*np.arange(N+1)/N; w = np.zeros(N+1); v = np.ones(N-1)
    if N % 2 == 0:
        w[0] = w[N] = 1/(N**2-1)
        for k in range(1, N//2): v -= 2*np.cos(2*k*th[1:-1])/(4*k**2-1)
        v -= np.cos(N*th[1:-1])/(N**2-1)
    else:
        w[0] = w[N] = 1/N**2
        for k in range(1, (N-1)//2+1): v -= 2*np.cos(2*k*th[1:-1])/(4*k**2-1)
    w[1:-1] = 2*v/N; return w
def os_eig(Re, al, U, Upp, D, D2, D4):
    """Temporal OS: returns c eigenvalues (finite) and eigenvectors. U,Upp arrays on nodes."""
    n = len(U); I = np.eye(n); L = D2-al**2*I
    A = np.diag(U)@L-np.diag(Upp)-(D4-2*al**2*D2+al**4*I)/(1j*al*Re); B = L.astype(complex).copy()
    for r, row in [(0, I[0]), (1, D[0]), (n-2, D[-1]), (n-1, I[-1])]: A[r] = row; B[r] = 0
    w, V = sl.eig(A, B); ok = np.isfinite(w)&(abs(w) < 20); return w[ok], V[:, ok]
def flows(N, kind):
    D, y = cheb(N); D2 = D@D
    if kind == 'poiseuille': U = 1-y**2; Upp = -2*np.ones_like(y)
    elif kind == 'couette': U = y.copy(); Upp = 0*y
    return D, D2, y, U, Upp
def modal(N, Re, al, be, kind):
    """Eigen-decomposition of the (v,eta) system; returns lam, V, Q (energy), and helpers."""
    D, D2, y, U, Upp = flows(N, kind); n = N+1; k2 = al**2+be**2; I = np.eye(n); Dl = D2-k2*I; Up = D@U
    Av = -1j*al*np.diag(U)@Dl+1j*al*np.diag(Upp)+Dl@Dl/Re; Ae = -1j*al*np.diag(U)+Dl/Re; Aev = -1j*be*np.diag(Up)
    A = np.block([[Av, 0*I], [Aev, Ae]]).astype(complex); M = np.block([[Dl, 0*I], [0*I, I]]).astype(complex)
    for r, row in [(0, I[0]), (1, D[0]), (n-2, D[-1]), (n-1, I[-1])]: A[r, :] = 0; A[r, :n] = row; M[r] = 0
    for r in (n, 2*n-1): A[r] = 0; A[r, r] = 1; M[r] = 0
    w, V = sl.eig(A, M); ok = np.isfinite(w)&(np.abs(w) < 1e6); w, V = w[ok], V[:, ok]
    W = np.diag(ccw(N)); Qv = D.T@W@D/k2+W; Q = sl.block_diag(Qv, W/k2)
    F = V.conj().T@Q@V; F = (F+F.conj().T)/2; C = _fac(F)
    return w, V, C
def _fac(F):
    s, U = np.linalg.eigh(F); m = s > 1e-13*s.max(); return np.sqrt(s[m])[:, None]*U[:, m].conj().T
def growth(lam, C, ts):
    Ci = np.linalg.pinv(C); return np.array([np.linalg.norm((C*np.exp(lam*t))@Ci, 2)**2 for t in ts])
def cheb_bc_eig(nder_op, N, nbc):
    pass
