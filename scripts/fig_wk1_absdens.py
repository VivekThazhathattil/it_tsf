"""Absolute growth rate of the sinuous mode of an inviscid variable-density wake U=1-(1-Uc)sech^2 y, rho=1+(S-1)sech^2 y."""
import numpy as np, scipy.linalg as sl, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.r_[2, np.ones(N-1), 2]*(-1)**np.arange(N+1)
    dX = x[:, None]-x[None, :]; D = np.outer(c, 1/c)/(dX+np.eye(N+1)); D -= np.diag(D.sum(1)); return D, x
class Wake:
    # [rho((U-c)v'-U'v)]' = k^2 rho (U-c) v, v=0 at y=+-L; eigenvalue c, omega=k c
    def __init__(s, Uc, S, N=160, L=10.0):
        D, x = cheb(N); s.y = L*x; s.D = D/L; s.D2 = s.D@s.D; sech2 = 1/np.cosh(s.y)**2
        s.U = 1-(1-Uc)*sech2; s.Up = s.D@s.U; s.Upp = s.D@s.Up; s.rho = 1+(S-1)*sech2; s.rp = s.D@s.rho
    def eig(s, k):
        D, D2, U, Up, rho, rp = s.D, s.D2, s.U, s.Up, s.rho, s.rp
        A = np.diag(rho*U)@D2+np.diag(rp*U)@D-np.diag(rp*Up+rho*s.Upp)-k**2*np.diag(rho*U)
        B = np.diag(rho)@D2+np.diag(rp)@D-k**2*np.diag(rho)
        c, V = sl.eig(A[1:-1, 1:-1], B[1:-1, 1:-1]); ok = np.isfinite(c); c, V = c[ok], V[:, ok]
        par = np.array([np.vdot(V[:, j], V[::-1, j]).real/np.vdot(V[:, j], V[:, j]).real for j in range(V.shape[1])])
        return c, par
def branch(w, k, want, guess=None):
    c, p = w.eig(k); om = k*c
    m = (np.abs(p-want) < .3) & (c.real > -.6) & (c.real < 1.2) & (np.abs(om.imag) < 3)
    if guess is None: return om[np.argmax(np.where(m, om.imag, -9))]
    return om[np.argmin(np.where(m, np.abs(om-guess), 9))]
def saddle(w, want, k, iters=30, h=1e-4):
    om = branch(w, k, want)
    for _ in range(iters):
        op, omm = branch(w, k+h, want, om), branch(w, k-h, want, om)
        dk = -((op-omm)/(2*h))/((op-2*om+omm)/h**2); k = k+dk if abs(dk) < .2 else k+.7*dk
        om = branch(w, k, want, om)
        if abs(dk) < 1e-7: break
    return k, om, abs(dk)
if __name__ == '__main__':
    fig, ax = plt.subplots(); out = {}
    for i, Uc in enumerate([0.0, -0.1, -0.2]):
        k = 0.6+0.1j; S0, W0 = [], []
        for S in np.arange(1.0, 0.29, -0.025):
            k, om, res = saddle(Wake(Uc, S), 1, k)
            if res > 1e-6 or abs(k) > 3 or abs(om.imag) > 0.3: break
            S0.append(S); W0.append(om.imag)
        out[Uc] = (S0, W0); ax.plot(S0, W0, color=fs.C['krb'[i]], ls=fs.LS[i], label=r'$U_c=%.1f$' % Uc)
        print(Uc, 'S range', S0[-1], 'omega0i at S=1:', round(W0[0], 4), 'at end:', round(W0[-1], 4))
        for a, b in zip(S0[:-1], range(len(S0)-1)):
            if W0[b] > 0 >= W0[b+1]: print('  zero crossing S ~', S0[b]+(S0[b+1]-S0[b])*W0[b]/(W0[b]-W0[b+1]))
    # resolution check
    for N, L in [(160, 10.), (240, 10.), (200, 14.)]:
        k, om, r = saddle(Wake(0.0, 0.6, N=N, L=L), 1, 1.25-0.83j); print('check N,L', N, L, np.round(om, 5))
    ax.axhline(0, color='0.5', lw=.8); ax.set_xlabel(r'centreline density ratio $S=\rho_c/\rho_\infty$'); ax.set_ylabel(r'absolute growth rate $\omega_{0,i}$')
    ax.invert_xaxis(); ax.legend(title='centreline velocity'); fig.tight_layout()
    fs.save(fig, 'ch27_wk_absdens', params=dict(Uc=[0, -.1, -.2], N=160, L=10))
