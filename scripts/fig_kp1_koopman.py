"""Koopman examples: (a) x1'=mu x1, x2'=lam(x2-x1^2) with invariant span{x1,x2,x1^2}; (b) Stuart-Landau Koopman eigenfunction expansion."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, sympy as sp, figstyle as fs
from scipy.integrate import solve_ivp
from scipy.linalg import expm
import matplotlib.pyplot as plt
mu, lam = -0.05, -1.0
# symbolic check: generator L g = f.grad g on span{x1,x2,x1^2}
x1, x2, m, l = sp.symbols('x1 x2 mu lam')
f = [m*x1, l*(x2-x1**2)]
Lg = lambda g: sp.expand(f[0]*sp.diff(g, x1)+f[1]*sp.diff(g, x2))
print('L x1 =', Lg(x1), '| L x2 =', Lg(x2), '| L x1^2 =', Lg(x1**2))
c = l/(l-2*m); phi2 = x2-c*x1**2
print('L phi2 - lam phi2 =', sp.simplify(Lg(phi2)-l*phi2))
Kmat = np.array([[mu, 0, 0], [0, lam, -lam], [0, 0, 2*mu]])
print('eigs of lifted matrix', np.linalg.eigvals(Kmat))
x0 = np.array([1.5, -1.0]); T = np.linspace(0, 60, 601)
sol = solve_ivp(lambda t, x: [mu*x[0], lam*(x[1]-x[0]**2)], [0, 60], x0, t_eval=T, rtol=1e-11, atol=1e-13)
y0 = np.array([x0[0], x0[1], x0[0]**2]); Y = np.array([expm(Kmat*t)@y0 for t in T])
print('max |lifted - direct| =', np.abs(Y[:, :2]-sol.y.T).max())
# DMD from snapshots, dt=0.5: observables [x1,x2] versus [x1,x2,x1^2]
dt = 0.5; idx = np.arange(0, 601, 5); X = sol.y[:, idx]; X3 = np.vstack([X, X[0]**2])
def dmd(Z): A = Z[:, 1:]@np.linalg.pinv(Z[:, :-1]); return np.log(np.linalg.eigvals(A).astype(complex))/dt, np.abs(Z[:, 1:]-A@Z[:, :-1]).max()
for Z, nm in [(X, '[x1,x2]'), (X3, '[x1,x2,x1^2]')]:
    s, e = dmd(Z); print('DMD', nm, 'rates', np.sort(s.real), 'max one-step residual', e)
# second trajectory starting where x1 small: DMD of [x1,x2] fitted on trajectory predicts?
# Stuart-Landau: z' = (sig+i w0) z-(1+i beta)|z|^2 z
sig, w0, beta = 0.5, 1.0, 1.0; Om = w0-beta*sig
fsl = lambda t, u: [u[0]*(sig-(u[0]**2+u[1]**2))-u[1]*(w0-beta*(u[0]**2+u[1]**2)), u[1]*(sig-(u[0]**2+u[1]**2))+u[0]*(w0-beta*(u[0]**2+u[1]**2))]
z0 = np.sqrt(1.3*sig)*np.exp(0.7j); Ts = np.linspace(0, 12, 1201)
s2 = solve_ivp(fsl, [0, 12], [z0.real, z0.imag], t_eval=Ts, rtol=1e-11, atol=1e-13); zex = s2.y[0]+1j*s2.y[1]
rho = abs(z0)**2; nu = (sig-rho)/rho; vartheta = np.angle(z0)-beta/2*np.log(rho); phi0 = np.exp(1j*vartheta)
# check eigenfunction exactness
rho_t = np.abs(zex)**2; phi_t = np.exp(1j*(np.unwrap(np.angle(zex))-beta/2*np.log(rho_t)))
print('eigenfunction check max|phi(z(t)) - phi0 e^{i Om t}| =', np.abs(phi_t-phi0*np.exp(1j*Om*Ts)).max())
a = -(1+1j*beta)/2
def binom(a, k):
    r = 1+0j
    for j in range(k): r *= (a-j)/(j+1)
    return r
def zK(M): return sum(sig**((1+1j*beta)/2)*binom(a, k)*(nu*np.exp(-2*sig*Ts))**k for k in range(M+1))*phi0*np.exp(1j*Om*Ts)
errs = {M: np.abs(zK(M)-zex).max() for M in (0, 1, 3, 8)}; print('nu0 =', nu, 'Koopman-series max errors', errs)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
ax[0].plot(T, sol.y[0], 'k-', label='$x_1$ direct'); ax[0].plot(T[::25], Y[::25, 0], 'ko', mfc='none', ms=5, label='$x_1$ lifted linear')
ax[0].plot(T, sol.y[1], 'r--', label='$x_2$ direct'); ax[0].plot(T[::25], Y[::25, 1], 'rs', mfc='none', ms=5, label='$x_2$ lifted linear')
ax[0].set_xlabel('$t$'); ax[0].set_ylabel('state')
for M, col, ls in [(0, 'r', '--'), (1, 'b', '-.'), (3, 'c', ':'), (8, 'm', '-')]: ax[1].semilogy(Ts, np.abs(zK(M)-zex)+1e-16, color=col, ls=ls, label=f'$m\\leq{M}$')
ax[1].set_xlabel('$t$'); ax[1].set_ylabel('error $|\\Delta z|$'); ax[1].legend(loc='upper right', ncol=2, fontsize=8); ax[1].set_ylim(1e-9, 1)
ax[0].legend(loc='upper right', fontsize=8)
for a_, t in zip(ax, 'ab'): a_.text(0.5, 1.02, f'({t})', transform=a_.transAxes, ha='center')
fig.subplots_adjust(wspace=0.35)
fs.save(fig, 'ch32_kp_koopman', params=dict(mu=mu, lam=lam, sig=sig, w0=w0, beta=beta))
