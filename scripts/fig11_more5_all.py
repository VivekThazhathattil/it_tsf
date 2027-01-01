import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.linalg import solve_banded
LS = fs.LS; K = 0.41; A = 26.0
# ---- Q1: peak of Reynolds shear stress, damped mixing-length channel
def uvprof(Re, n=20000):
    yp = np.logspace(-2, np.log10(Re), n); l = K*yp*(1-np.exp(-yp/A)); T = 1-yp/Re
    S = (-1+np.sqrt(1+4*l**2*T))/(2*l**2); return yp, T-S, S
print('Q1'); res = {}
for Re in [180, 550, 1000, 5200]:
    yp, uv, S = uvprof(Re); i = uv.argmax(); res[Re] = (yp[i], uv[i])
    print(Re, 'model peak y+=%.1f uv+=%.3f' % (yp[i], uv[i]), '| log-law y+=%.1f uv+=%.3f' % (np.sqrt(Re/K), 1-2/np.sqrt(K*Re)), 'y/delta=%.3f' % (yp[i]/Re))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
for (Re, c, l) in zip([180, 1000, 5200], 'krb', LS):
    yp, uv, S = uvprof(Re); ax[0].semilogx(yp, uv, c, ls=l, label=r'$Re_\tau=%d$' % Re); ax[0].plot(*res[Re], c+'o')
    ax[1].plot(yp/Re, uv, c, ls=l)
ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$-\overline{u^\prime v^\prime}^+$'); ax[0].legend(loc='lower right'); ax[0].set_xlim(1, 6000)
ax[1].set_xlabel(r'$y/\delta$'); ax[1].set_ylabel(r'$-\overline{u^\prime v^\prime}^+$'); ax[1].set_xlim(0, 0.5)
fig.tight_layout(); fs.save(fig, 'ch11_more5_uvpeak', params=dict(kappa=K, A=A))
# ---- Q2: CPG vs CFR, unsteady mixing-length channel (delta=1, nu=1/Ret0, u_tau0=1)
Ret0 = 395.; nu = 1/Ret0; yn = np.linspace(0, 1, 161)**1.6; M = len(yn); h = np.diff(yn); hc = 0.5*(h[1:]+h[:-1])
def mean(U): return np.trapezoid(U, yn)
def evolve(U0, mode, G0=1.0, Ub_t=None, T=6.0, dt=2e-3):
    U = U0.copy(); out = []; t = 0.
    while t < T:
        dUdy = np.gradient(U, yn); ut = np.sqrt(nu*abs(dUdy[0])); ypl = yn*ut/nu
        nue = nu+(K*yn*(1-np.exp(-ypl/A)))**2*np.abs(dUdy); nf = 0.5*(nue[1:]+nue[:-1])
        lo = dt*nf[:-1]/h[:-1]/hc; up = dt*nf[1:]/h[1:]/hc
        ab = np.zeros((3, M)); ab[1, 1:-1] = 1+lo+up; ab[2, :-2] = -lo; ab[0, 2:] = -up
        ab[1, 0] = 1; ab[1, -1] = 1; ab[2, -2] = -1
        r0 = U.copy(); r0[0] = 0; r0[-1] = 0; one = np.ones(M); one[0] = 0; one[-1] = 0
        a = solve_banded((1, 1), ab, r0); b = solve_banded((1, 1), ab, one)
        if mode == 'CFR': G = (Ub_t-mean(a))/(dt*mean(b))
        else: G = G0
        U = a+dt*G*b; t += dt; out.append((t, mean(U), nue[0]*(U[1]-U[0])/h[0], G))
    return U, np.array(out)
Ui = 20*np.tanh(yn*Ret0/30)
Us, o = evolve(Ui, 'CPG', T=40.0, dt=4e-3); Ub_inf = mean(Us)
print('Q2 steady Ub+=%.3f Re_b=2 delta Ub/nu=%.0f  tauw=%.4f' % (Ub_inf, 2*Ub_inf*Ret0, o[-1, 2]))
U1 = Us*(1+0.4*np.exp(-((yn-0.3)/0.15)**2)); U1 = U1*Ub_inf/mean(U1)
Uc, oc = evolve(U1, 'CPG', T=8.0); Uf, of = evolve(U1, 'CFR', Ub_t=Ub_inf, T=8.0)
for t in [0.5, 2, 8]:
    i = int(t/2e-3)-1; print('t=%.1f CPG Ub/Ubinf=%.4f tauw=%.3f | CFR G=%.3f tauw=%.3f' % (t, oc[i,1]/Ub_inf, oc[i,2], of[i,3], of[i,2]))
print('CFR mean G over t>5: %.4f  mean tauw %.4f' % (of[2500:,3].mean(), of[2500:,2].mean()))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].plot(oc[:, 0], oc[:, 1]/Ub_inf, 'k', label=r'CPG: $U_b$'); ax[0].plot(of[:, 0], of[:, 1]/Ub_inf, 'r', ls='--', label=r'CFR: $U_b$')
ax[0].set_xlabel(r'$t\,u_{\tau0}/\delta$'); ax[0].set_ylabel(r'$U_b/U_{b,\infty}$'); ax[0].set_ylim(0.9955, 1.0055); ax[0].legend(loc='lower right')
ax[1].set_ylim(0, 2); ax[1].plot(oc[:, 0], oc[:, 2], 'k', label=r'CPG: wall stress'); ax[1].plot(of[:, 0], of[:, 2], 'r', ls='--', label=r'CFR: wall stress')
ax[1].plot(of[:, 0], of[:, 3], 'b', ls='-.', label=r'CFR: forcing $G\delta$'); ax[1].axhline(1, color='g', ls=':', label=r'CPG forcing $G\delta$')
ax[1].set_xlabel(r'$t\,u_{\tau0}/\delta$'); ax[1].set_ylabel(r'stress / $\rho u_{\tau0}^2$'); ax[1].legend(loc='upper right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch11_more5_cpgcfr', params=dict(Ret0=Ret0))
# ---- Q3: u_tau from one point
B = 5.0; kB = K*B
def spal_y(Up):
    x = K*Up; return Up+np.exp(-kB)*(np.exp(x)-1-x-x**2/2-x**3/6)
def spal_U(yp): return brentq(lambda U: spal_y(U)-yp, 1e-9, 60)
nu_a = 1.5e-5; utrue = 0.5; print('Q3 nu/u_tau = %.1f um' % (nu_a/utrue*1e6))
rows = []
for yp in [3, 8, 15, 40, 200, 1000]:
    y = yp*nu_a/utrue; U = utrue*spal_U(yp)
    u_lin = np.sqrt(U*nu_a/y)
    u_log = brentq(lambda u: U/u-(np.log(y*u/nu_a)/K+B), 1e-3, 5) if U/1e9 or True else 0
    rows.append((yp, y*1e3, U, u_lin, u_log)); print('y+=%5.0f y=%.3f mm U=%.3f m/s  u_lin=%.3f (%.0f%%)  u_log=%.3f (%.1f%%)' % (yp, y*1e3, U, u_lin, 100*(u_lin/utrue-1), u_log, 100*(u_log/utrue-1)))
yp = np.logspace(-1, 3.2, 400); Up = np.array([spal_U(v) for v in yp])
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].semilogx(yp, Up, 'k', label="Spalding's law"); ax[0].semilogx(yp, yp, 'r', ls='--', label=r'$U^+=y^+$'); ax[0].semilogx(yp, np.log(yp)/K+B, 'b', ls='-.', label=r'$\kappa^{-1}\ln y^++B$')
ax[0].set_ylim(0, 30); ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$U^+$'); ax[0].legend(loc='upper left')
ypt = np.logspace(0.3, 3, 200); er_lin = []; er_log = []
for v in ypt:
    y = v*nu_a/utrue; U = utrue*spal_U(v); er_lin.append(100*(np.sqrt(U*nu_a/y)/utrue-1))
    try: er_log.append(100*(brentq(lambda u: U/u-(np.log(y*u/nu_a)/K+B), 1e-3, 5)/utrue-1))
    except ValueError: er_log.append(np.nan)
ax[1].semilogx(ypt, er_lin, 'r', ls='--', label='linear law'); ax[1].semilogx(ypt, er_log, 'b', ls='-.', label='log law'); ax[1].axhline(0, color='k')
ax[1].set_ylim(-40, 40); ax[1].set_xlabel(r'$y^+$ of the single measurement point'); ax[1].set_ylabel(r'error of $u_\tau$ (%)'); ax[1].legend(loc='upper right')
fig.tight_layout(); fs.save(fig, 'ch11_more5_onepoint', params=dict(kappa=K, B=B))
# ---- Q4: mutual information of (u,v) from rho
rng = np.random.default_rng(1); n = 2_000_000
def mi_hist(x, y, b=60):
    H, _, _ = np.histogram2d(x, y, bins=b); p = H/H.sum(); px = p.sum(1, keepdims=True); py = p.sum(0, keepdims=True); m = p > 0
    return np.sum(p[m]*np.log2(p[m]/(px@py)[m]))
rhos = [0.1, 0.2, 0.3, 0.4, 0.5, 0.7]; Mg, Ms, Mf = [], [], []; k = 2.0
print('Q4')
for r in rhos:
    a = rng.standard_normal(n); b = rng.standard_normal(n); Mg.append(mi_hist(a, -(r*a+np.sqrt(1-r*r)*b)))
    ga = (rng.gamma(k, size=n)-k)/np.sqrt(k); gb = (rng.gamma(k, size=n)-k)/np.sqrt(k)  # skewed, unit variance
    Ms.append(mi_hist(ga, -(r*ga+np.sqrt(1-r*r)*gb))); Mf.append(-0.5*np.log2(1-r*r))
    print('rho=%.1f  gauss formula %.4f  gauss hist %.4f  skewed(gamma k=2) hist %.4f' % (r, Mf[-1], Mg[-1], Ms[-1]))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
rr = np.linspace(0, 0.95, 200); ax[0].plot(rr, -0.5*np.log2(1-rr**2), 'k', label=r'$-\frac{1}{2}\log_2(1-\rho^2)$')
ax[0].plot(rhos, Mg, 'ro', mfc='none', label='Gaussian samples (histogram)'); ax[0].plot(rhos, Ms, 'bs', mfc='none', label='skewed samples (histogram)')
ax[0].set_xlabel(r'correlation coefficient $\rho$'); ax[0].set_ylabel('mutual information (bits)'); ax[0].legend(loc='upper left', fontsize=8)
ga = (rng.gamma(k, size=20000)-k)/np.sqrt(k); gb = (rng.gamma(k, size=20000)-k)/np.sqrt(k); ax[1].plot(ga, -(0.4*ga+np.sqrt(1-0.16)*gb), 'k.', ms=1)
ax[1].set_xlim(-3, 6); ax[1].set_ylim(-6, 3); ax[1].set_xlabel(r'$u^\prime/u_{rms}$'); ax[1].set_ylabel(r'$v^\prime/v_{rms}$')
fig.tight_layout(); fs.save(fig, 'ch11_more5_mi', params=dict(n=n, gamma_k=k))
