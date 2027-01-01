"""wk4: (a) Blasius boundary-layer Tollmien-Schlichting neutral curve from Orr-Sommerfeld; (b) variable-density Rayleigh tanh shear layer, density interface colocated or offset."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.linalg as sl, figstyle as fs
from figstyle import plt, C, LS
from scipy.integrate import solve_ivp
def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.r_[2, np.ones(N-1), 2]*(-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T; dX = X-X.T; D = np.outer(c, 1/c)/(dX+np.eye(N+1)); D -= np.diag(D.sum(1)); return D, x
# --- Blasius
s = solve_ivp(lambda t, y: [y[1], y[2], -0.5*y[0]*y[2]], [0, 20], [0, 0, 0.33206], rtol=1e-11, atol=1e-13, dense_output=True)
fpp0 = 0.33206
from scipy.optimize import brentq
fpp0 = brentq(lambda a: solve_ivp(lambda t, y: [y[1], y[2], -0.5*y[0]*y[2]], [0, 20], [0, 0, a], rtol=1e-11, atol=1e-13).y[1, -1]-1, 0.3, 0.36, xtol=1e-12)
s = solve_ivp(lambda t, y: [y[1], y[2], -0.5*y[0]*y[2]], [0, 20], [0, 0, fpp0], rtol=1e-11, atol=1e-13, dense_output=True)
dstar = s.y[0, -1]*0 + (20 - s.sol(20)[0]); print('fpp0=%.5f delta*=%.4f (1.7208)' % (fpp0, dstar))
N = 90; D, x = cheb(N); Ymax = 10.0  # in delta* units
y = (x+1)/2*Ymax; Dy = D*2/Ymax; D2 = Dy@Dy; D4 = D2@D2
eta = y*dstar; sol = s.sol(np.clip(eta, 0, 20)); U = sol[1]; Upp = -0.5*sol[0]*sol[2]*dstar**2
I = np.eye(N+1)
def os_c(alpha, Re):
    L = D2-alpha**2*I; A = np.diag(U)@L-np.diag(Upp)-(L@L)/(1j*alpha*Re); B = L.astype(complex)
    for r, row in zip([0, 1, N-1, N], [I[0], Dy[0], Dy[N], I[N]]): A[r] = row; B[r] = 0
    ev = sl.eig(A, B, right=False); ev = ev[np.isfinite(ev)]; ev = ev[(ev.real > 0.05) & (ev.real < 1.0) & (abs(ev.imag) < 0.5)]; return ev[np.argmax(ev.imag)]
print('check Re=1000 alpha=0.2: c=', os_c(0.2, 1000))
als = np.linspace(0.05, 0.5, 46); Res = np.geomspace(250, 3000, 40)
W = np.array([[al*os_c(al, Re).imag for Re in Res] for al in als])
# critical point by scan
from scipy.optimize import minimize_scalar
def recrit(al):
    f = lambda lr: al*os_c(al, np.exp(lr)).imag
    lo, hi = np.log(300), np.log(2500)
    if f(lo) > 0 or f(hi) < 0: return np.nan
    return np.exp(brentq(f, lo, hi, xtol=1e-6))
r0 = minimize_scalar(lambda a: np.nan_to_num(recrit(a), nan=1e9), bounds=(0.2, 0.4), method='bounded', options={'xatol': 1e-4})
print('Re_crit=%.1f at alpha=%.4f (lit. 519.4, 0.303)' % (r0.fun, r0.x))
# growth at Re=1000 : max over alpha
Re1 = 1000.0; a_scan = np.linspace(0.1, 0.4, 61); w1 = np.array([a*os_c(a, Re1).imag for a in a_scan]); k = np.argmax(w1)
c1 = os_c(a_scan[k], Re1); c1 = complex(c1); print('Re=1000: max omega_i=%.5f at alpha=%.3f c=%.4f' % (w1[k], a_scan[k], c1.real))
# lower/upper neutral alpha at Re=1000
neu = a_scan[np.where(np.diff(np.sign(w1)))[0]]; print('neutral alphas at Re=1000:', neu)
# --- variable-density Rayleigh
def vdr(alpha, A, y0, N=140, Lh=14.0):
    D, x = cheb(N); y = x*Lh; Dy = D/Lh; D2 = Dy@Dy
    U = np.tanh(y); Up = 1/np.cosh(y)**2; Upp = -2*np.tanh(y)/np.cosh(y)**2
    rho = 1-A*np.tanh(y-y0); rhop = -A/np.cosh(y-y0)**2
    L = np.diag(rho)@D2+np.diag(rhop)@Dy-alpha**2*np.diag(rho); Am = np.diag(U)@L-np.diag(rhop*Up+rho*Upp); Bm = L.copy()
    for r in [0, N]: Am[r] = np.eye(N+1)[r]; Bm[r] = 0
    ev = sl.eig(Am, Bm, right=False); ev = ev[np.isfinite(ev)]; return alpha*ev.imag.max()
print('check tanh uniform density: max omega_i =', max(vdr(a, 0, 0) for a in np.linspace(0.3, 0.6, 31)))
als2 = np.linspace(0.05, 0.95, 46); out = {}
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4))
pc = ax[0].contourf(Res, als, W.clip(max=0.0012), levels=[-1, 0], colors=['0.85']); ax[0].contour(Res, als, W, levels=[0], colors='k')
ax[0].contour(Res, als, W, levels=[2e-4, 4e-4, 6e-4], colors=['r', 'b', 'c'], linestyles=['--', '-.', ':'])
ax[0].plot([r0.fun], [r0.x], 'ko', ms=4); ax[0].set_xscale('log'); ax[0].set_xlabel(r"$Re_{\delta^*}=U_\infty\delta^*/\nu$"); ax[0].set_ylabel(r"$\alpha\delta^*$")
ax[0].text(0.08, 0.2, 'stable', transform=ax[0].transAxes); ax[0].text(0.45, 0.55, 'unstable', transform=ax[0].transAxes)
for i, (A, y0, lab) in enumerate([(0, 0, 'uniform density'), (0.3, 0, r'$A=0.3$, colocated'), (0.6, 0, r'$A=0.6$, colocated'), (0.6, 1.5, r'$A=0.6$, offset $1.5$'), (0.6, -1.5, r'$A=0.6$, offset $-1.5$')]):
    w = np.array([vdr(a, A, y0) for a in als2]); out[lab] = (w.max(), als2[w.argmax()]); ax[1].plot(als2, w, color='krbcm'[i], ls=LS[i], label=lab)
ax[1].set_xlabel(r"$\alpha h$"); ax[1].set_ylabel(r"$\omega_i h/U_0$"); ax[1].legend(fontsize=7.5); ax[1].set_ylim(0, 0.21)
for a_, t in zip(ax, 'ab'): a_.text(0.03, 0.93, '(%s)' % t, transform=a_.transAxes)
print(out)
fig.subplots_adjust(wspace=0.35)
fs.save(fig, 'ch27_wk4_stab', params=dict(Re_crit=r0.fun, alpha_crit=r0.x, N=N))
