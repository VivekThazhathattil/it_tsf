import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.special import erf, erfc
from scipy.integrate import trapezoid as trz
def sv(fig, *a, **k):
    fig.tight_layout(); return fs.save(fig, *a, **k)
# ---------- A: Reynolds vs Favre, two-state (cold dense / hot light) ----------
r1, r2, u1, u2 = 1.2, 0.24, 1.0, 3.0
p = np.linspace(0, 1, 201); rb = (1-p)*r1+p*r2; Ub = (1-p)*u1+p*u2; flux = (1-p)*r1*u1+p*r2*u2; Ut = flux/rb
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(p, Ub, 'k-', label=r'Reynolds mean $\overline{u}$'); ax[0].plot(p, Ut, 'r--', label=r'Favre mean $\tilde u$')
ax[0].set_xlabel('probability $p$ of hot gas'); ax[0].set_ylabel('mean velocity (m/s)'); ax[0].legend(loc='upper left')
ax[1].plot(p, flux, 'k-', label=r'true mass flux $\overline{\rho u}$'); ax[1].plot(p, rb*Ub, 'r--', label=r'$\overline{\rho}\,\overline{u}$'); ax[1].plot(p, rb*Ut, 'b-.', label=r'$\overline{\rho}\,\tilde{u}$ (equal to true)', lw=0.9)
ax[1].set_xlabel('probability $p$ of hot gas'); ax[1].set_ylabel('mass flux (kg m$^{-2}$ s$^{-1}$)'); ax[1].set_ylim(0.65,1.85); ax[1].legend(loc='upper left')
sv(fig, 'ch10_more2_favre', params=dict(rho=(r1, r2), u=(u1, u2)))
i = 100; print('A p=.5', rb[i], Ub[i], Ut[i], flux[i], rb[i]*Ub[i])
# ---------- B: plane jet, sech^2 from eddy viscosity ----------
import sympy as sp
x, y, A, beta, eps = sp.symbols('x y A beta eps', positive=True)
U = A*x**sp.Rational(-1, 2)*sp.sech(beta*y/x)**2  # check with nu_t = eps*x^(1/2)
psi = sp.integrate(0, y)  # placeholder
num = {A: 4*0.3*0.5**2, beta: 0.5, eps: 0.3}
# build V from continuity numerically: psi = x^(1/2) f(eta), f = finf tanh(beta eta), finf=4 eps beta
finf = 4*eps*beta; f = finf*sp.tanh(beta*y/x); psi = x**sp.Rational(1, 2)*f
Uu = sp.diff(psi, y); Vv = -sp.diff(psi, x); res = Uu*sp.diff(Uu, x)+Vv*sp.diff(Uu, y)-eps*sp.sqrt(x)*sp.diff(Uu, y, 2)
print('B residual', [float(res.subs({eps: 0.3, beta: 0.7, x: xv, y: yv})) for xv, yv in [(1, .2), (2.5, 1.1), (4, .05)]])
z = np.linspace(-3, 3, 400); b06 = np.arccosh(np.sqrt(2))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(z, 1/np.cosh(b06*z)**2, 'k-', label=r'plane jet, sech$^2$')
ax[0].plot(z, np.exp(-np.log(2)*z**2), 'r--', label=r'Gaussian')
s = z**2*(np.sqrt(2)-1); ax[0].plot(z, (1+s)**-2, 'b-.', label=r'round-jet shape')
ax[0].axhline(.5, color='gray', lw=.5); ax[0].axvline(1, color='gray', lw=.5)
ax[0].set_xlabel('$y/b$'); ax[0].set_ylabel('$U/U_c$'); ax[0].set_ylim(0,1.55); ax[0].legend(loc='upper right', fontsize=7)
xx = np.linspace(2, 40, 200); h = 1.0; bx = 0.1*xx; Uc = np.sqrt(h/(1.513*bx)); Q = 2.269*Uc*bx
ax[1].plot(xx, Uc, 'k-', label=r'$U_c/U_j$'); ax[1].plot(xx, Q/ (h), 'r--', label=r'volume flux $Q/(U_jh)$')
ax[1].set_xlabel('$x/h$'); ax[1].set_ylabel('dimensionless'); ax[1].legend(); ax[1].set_ylim(0,3.6)
sv(fig, 'ch10_more2_planejet', params=dict(spread='b=0.1x assumed', M='1.513'))
print('B', 1/b06, 4/3/b06, 2/b06, 1/(4*b06**2))
# ---------- C: mixing layer, Gortler erf vs tanh ----------
y_ = np.linspace(-1.5, 1.5, 400); dw = 1.0
tanhp = 0.5*(1+np.tanh(2*y_/dw)); erfp = 0.5*(1+erf(np.sqrt(np.pi)*y_/dw))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(tanhp, y_, 'k-', label=r'$\tanh$'); ax[0].plot(erfp, y_, 'r--', label=r'error function')
ax[0].set_xlabel(r'$(U-U_1)/\Delta U$'); ax[0].set_ylabel(r'$y/\delta_\omega$'); ax[0].legend(loc='upper left')
lam = np.linspace(0, 1, 100); c = 0.18/(4*np.pi)
ax[1].plot(lam, 0.18*lam, 'k-', label=r'$\delta_\omega/x=4\pi c\,\lambda_s$, linear')
ax[1].plot(lam, 2*np.sqrt(np.pi*0.18**2/(4*np.pi)*lam)*np.sqrt(1), 'r--', label=r'if $\nu_t=K\Delta U x$ (wrong): $\propto\sqrt{\lambda_s}$')
ax[1].set_xlabel(r'velocity ratio $\lambda_s$'); ax[1].set_ylabel(r'$\delta_\omega/x$'); ax[1].legend(fontsize=8)
sv(fig, 'ch10_more2_mixlayer', params=dict(c=c))
print('C c', c, 'slope diff', np.max(np.abs(tanhp-erfp)))
# ---------- D: RDT with Kelvin modes ----------
def rdt(Amat, tmax, n=3000, dt=0.002, out=40):
    rng = np.random.default_rng(0)
    i = np.arange(n)+0.5; ph = np.arccos(1-2*i/n); th = np.pi*(1+5**.5)*i
    k = np.stack([np.sin(ph)*np.cos(th), np.sin(ph)*np.sin(th), np.cos(ph)], 1)
    a = np.cross(k, [0.3, 0.5, 0.8]); a /= np.linalg.norm(a, axis=1)[:, None]; bvec = np.cross(k, a)
    K = np.concatenate([k, k]); Uh = np.concatenate([a, bvec])
    def rhs(K, Uh):
        k2 = (K*K).sum(1)
        AU = Uh@Amat.T; kAU = (K*AU).sum(1)
        dU = -AU+2*K*(kAU/k2)[:, None]
        dK = -K@Amat
        return dK, dU
    ts, Rs = [], []; nst = int(round(tmax/dt))
    for s in range(nst+1):
        if s % out == 0:
            ts.append(s*dt); Rs.append(0.5*(Uh[:, :, None]*Uh[:, None, :]).mean(0)*2/1.0*0.5*2)
        k1 = rhs(K, Uh); k2_ = rhs(K+dt/2*k1[0], Uh+dt/2*k1[1]); k3 = rhs(K+dt/2*k2_[0], Uh+dt/2*k2_[1]); k4 = rhs(K+dt*k3[0], Uh+dt*k3[1])
        K = K+dt/6*(k1[0]+2*k2_[0]+2*k3[0]+k4[0]); Uh = Uh+dt/6*(k1[1]+2*k2_[1]+2*k3[1]+k4[1])
    return np.array(ts), np.array(Rs)
# normalisation: each polarisation variance 1/2 -> R_ij = mean over (2n states) of 0.5*... : at t=0 tr R = 1 -> use mean over states of u_i u_j (variance 1/2 each, 2 pols -> sum = 1 per direction)
def norm(Rs): return Rs/ (Rs[0].trace())
a_ = 1.0
Aax = np.diag([2*a_, -a_, -a_]); ts, R = rdt(Aax, 1.25)
R = R/np.trace(R[0]); lnCR = 2*a_*ts
print('D axisym t=0 diag', np.diag(R[0]), 'at lnCR=2.197', [np.diag(R[np.argmin(abs(lnCR-2.197))])])
Apl = np.diag([a_, -a_, 0.]); ts2, R2 = rdt(Apl, 1.25); R2 = R2/np.trace(R2[0])
Ash = np.zeros((3, 3)); Ash[0, 1] = 1.; ts3, R3 = rdt(Ash, 6.0, out=100); R3 = R3/np.trace(R3[0])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for j, (c_, ls, lab) in enumerate(zip('krb', ['-', '--', '-.'], [r'$R_{11}$ (stretched axis)', r'$R_{22}$', r'$R_{33}$'])):
    ax[0].plot(lnCR, 3*R[:, j, j], c_+ls, label=lab)
ax[0].set_xlabel(r'$\ln\mathrm{CR}=2\,at$ (streamwise stretching)'); ax[0].set_ylabel(r'$3R_{ii}/q_0^2$ (no sum over $i$)'); ax[0].legend(loc='center left', fontsize=8)
for j, (c_, ls, lab) in enumerate(zip('krbc', ['-', '--', '-.', ':'], [r'$R_{11}$', r'$R_{22}$', r'$R_{33}$', r'$R_{12}$'])):
    idx = [(0, 0), (1, 1), (2, 2), (0, 1)][j]; ax[1].plot(ts3, R3[:, idx[0], idx[1]]/np.trace(R3[0]), c_+ls, label=lab)
ax[1].set_xlabel('total shear $St$'); ax[1].set_ylabel(r'$R_{ij}/q^2_0$'); ax[1].legend(fontsize=8)
sv(fig, 'ch10_more2_rdt', params=dict(n_modes=6000, scheme='RK4 Kelvin modes'))
ii = np.argmin(abs(lnCR-2.197)); print('D CR9', 3*np.diag(R[ii]), 'plane strain', 3*np.diag(R2[-1]), 'shear St=6', R3[-1].round(3), 'St=3', R3[np.argmin(abs(ts3-3))].round(3))
for st in (1, 2, 4, 6):
    r_ = R3[np.argmin(abs(ts3-st))]; q = np.trace(r_); print(' shear', st, 'b11', r_[0, 0]/q-1/3, 'b22', r_[1, 1]/q-1/3, 'b33', r_[2, 2]/q-1/3, 'b12', r_[0, 1]/q, 'q/q0', q)
# ---------- E: intermittency, conditional vs unconditional ----------
eta = np.linspace(0, 2.5, 400); eta0, sI = 1.3, 0.25
gam = 0.5*erfc((eta-eta0)/(np.sqrt(2)*sI)); Ut_ = np.exp(-np.log(2)*eta**2); st_ = 0.25*np.exp(-0.5*(eta/1.0)**2)*1.0
Uu_ = gam*Ut_; var_u = gam*st_**2+gam*(1-gam)*Ut_**2
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(eta, gam, 'k-', label=r'intermittency $\gamma$'); ax[0].plot(eta, Ut_, 'r--', label=r'conditional mean $U_t$'); ax[0].plot(eta, Uu_, 'b-.', label=r'unconditional mean $\gamma U_t$')
ax[0].set_xlabel(r'$\eta=r/r_{1/2}$'); ax[0].set_ylabel(r"$\gamma$, $U/U_c$"); ax[0].set_ylim(0, 1.45); ax[0].legend(fontsize=8, loc='upper right')
ax[1].plot(eta, st_, 'r--', label=r'conditional rms $\sigma_t$'); ax[1].plot(eta, np.sqrt(var_u), 'k-', label='unconditional rms'); ax[1].plot(eta, np.sqrt(gam*(1-gam))*Ut_, 'b-.', label=r'interface term $\sqrt{\gamma(1-\gamma)}\,U_t$')
ax[1].set_xlabel(r'$\eta=r/r_{1/2}$'); ax[1].set_ylabel(r'rms of $u/U_c$'); ax[1].set_ylim(0,0.36); ax[1].legend(fontsize=8, loc='upper right')
sv(fig, 'ch10_more2_interm', params=dict(eta0=eta0, sigma_I=sI, model='Gaussian interface position'))
i5 = np.argmin(abs(eta-eta0)); print('E at eta0', gam[i5], Ut_[i5], np.sqrt(gam[i5]*(1-gam[i5]))*Ut_[i5], st_[i5])
# ---------- F: scales from a model spectrum ----------
cL, p0, bt, ce, C = 6.78, 2.0, 5.2, 0.40, 1.5
nu, L, epsilon = 1.5e-5, 0.1, 1.25
eta_k = (nu**3/epsilon)**.25
k = np.geomspace(1e0, 3e4, 20000)
E = C*epsilon**(2/3)*k**(-5/3)*(k*L/np.sqrt((k*L)**2+cL))**(5/3+p0)*np.exp(-bt*(((k*eta_k)**4+ce**4)**.25-ce))
ke = trz(E, k); epsd = trz(2*nu*k**2*E, k); up = np.sqrt(2*ke/3); lam = np.sqrt(15*nu*up**2/epsd)
Lint = (3*np.pi/(4*ke))*trz(E/k, k)
print('F eta', eta_k, 'tke', ke, 'u', up, 'eps_diss', epsd, 'lambda', lam, 'Relam', up*lam/nu, 'L11', Lint*0.5*0+Lint, 'u3/L', up**3/Lint, 'L/eta', Lint/eta_k)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].loglog(k*eta_k, E*k**(5/3)/(epsd**(2/3)), 'k-'); ax[0].axhline(C, color='r', ls='--', label=r'$C_K=1.5$'); ax[0].legend(); ax[0].set_ylim(1e-2, 3)
ax[0].set_xlabel(r'$k\eta$'); ax[0].set_ylabel(r'$k^{5/3}E(k)/\varepsilon^{2/3}$')
ax[1].semilogx(k*eta_k, k*2*nu*k**2*E/epsd, 'k-', label='dissipation spectrum'); ax[1].semilogx(k*eta_k, k*E/ke, 'r--', label='energy spectrum')
ax[1].set_xlabel(r'$k\eta$'); ax[1].set_ylabel(r'$kD(k)/\varepsilon$, $kE(k)/\mathcal{K}$'); ax[1].legend(fontsize=8, loc='upper left'); ax[1].set_xlim(1e-3, 3)
sv(fig, 'ch10_more2_scales', params=dict(nu=nu, L=L, eps=epsilon, model='Pope model spectrum'))
kk = k*eta_k; D = k*2*nu*k**2*E/epsd; print('peak diss at k eta', kk[np.argmax(D)], 'peak E at', kk[np.argmax(k*E)]*1/eta_k*L)
