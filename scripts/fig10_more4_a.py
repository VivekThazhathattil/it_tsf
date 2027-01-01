"""ch10 round 4: triple decomposition, structure function vs spectrum, epsilon estimators, convective velocity, jet momentum check."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.special import gamma
from scipy.integrate import quad
k, r, b, c, m, g = 'k', 'r', 'b', 'c', 'm', 'g'; LS = fs.LS
rng = np.random.default_rng(4)
# ---- 1 triple decomposition
A, B, phi = 1.0, 0.6, 2*np.pi/3; su, sv, rho = 0.3, 0.2, -0.4
N = 400000; f0 = 50.; dt = 1/(f0*40); t = np.arange(N)*dt
z1, z2 = rng.standard_normal(N), rng.standard_normal(N)
up = su*z1; vp = sv*(rho*z1+np.sqrt(1-rho**2)*z2)
ut = A*np.cos(2*np.pi*f0*t); vt = B*np.cos(2*np.pi*f0*t+phi)
u = 10+ut+up; v = vt+vp
tot = np.mean((u-u.mean())*(v-v.mean())); coh = np.mean(ut*vt); ran = np.mean(up*vp)
print('1 <uv> total', tot, 'coh theory', A*B/2*np.cos(phi), 'coh sim', coh, 'ran theory', rho*su*sv, 'ran', ran, 'frac coh', coh/tot)
ph = (t*f0 % 1.); nb = 40; idx = (ph*nb).astype(int)
Up = np.array([u[idx == i].mean() for i in range(nb)]); Vp = np.array([v[idx == i].mean() for i in range(nb)])
uvp = np.array([np.mean((u[idx == i]-Up[i])*(v[idx == i]-Vp[i])) for i in range(nb)])
print('phase-avg random stress mean', uvp.mean(), 'spread', uvp.std())
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
n0 = 3000; ax[0].plot(u[:n0:3]-10, v[:n0:3], '.', color='0.7', ms=2)
tt = np.linspace(0, 2*np.pi, 200); ax[0].plot(A*np.cos(tt), B*np.cos(tt+phi), r, ls=LS[1], lw=2)
ax[0].plot(Up-10, Vp, k, lw=0, marker='o', ms=3)
ax[0].set_xlabel("$u-U$ (m/s)"); ax[0].set_ylabel('$v$ (m/s)')
ax[0].text(0.05, 0.93, 'grey: raw samples\nred: coherent ellipse\nblack: phase averages', transform=ax[0].transAxes, fontsize=8, va='top')
ncum = np.arange(1, N+1); cum = np.cumsum((u-u.mean())*(v-v.mean()))/ncum
ax[1].semilogx(ncum[100:]*dt, cum[100:], k, label='running average of $u'+"'"+'v'+"'"+'$')
ax[1].axhline(A*B/2*np.cos(phi)+rho*su*sv, color=r, ls=LS[1], label='total (theory)')
ax[1].axhline(rho*su*sv, color=b, ls=LS[2], label='random part only')
ax[1].set_xlabel('averaging time (s)'); ax[1].set_ylabel('$\\overline{u\'v\'}$ (m$^2$/s$^2$)'); ax[1].set_ylim(-0.2, 0.0); ax[1].legend(fontsize=8, loc='center right')
fig.tight_layout(); fs.save(fig, 'ch10_more4_triple', params=dict(A=A, B=B, phi=phi, su=su, sv=sv, rho=rho, f0=f0))
# ---- 2 structure function from spectrum
I = -gamma(-2/3)*np.cos(np.pi/3); Inum = quad(lambda s: (1-np.cos(s))*s**(-5/3), 0, 200, limit=2000)[0] + quad(lambda s: s**(-5/3), 200, np.inf)[0]
print('2 I exact', I, 'numeric (cos tail ~1e-3 dropped)', Inum, '4.018 C1: 2I=', 2*I, 'Gamma(1/3)', gamma(1/3))
nu = 1.5e-5; eps0 = 1.0; L = 1.0; eta = (nu**3/eps0)**0.25; C1 = 0.5
print('eta mm', eta*1e3, 'L/eta', L/eta)
kk = np.logspace(-2, np.log10(2/eta*3), 40000)*1.0
def E11(kk): return C1*eps0**(2/3)*kk**(-5/3)*(kk*L/np.sqrt(1+(kk*L)**2))**(11/3)*np.exp(-(kk*eta/0.3)**2)
E = E11(kk); var = np.trapezoid(E, kk); epsT = 15*nu*np.trapezoid(kk**2*E, kk)
Lint = np.pi*E11(1e-6)*0  # placeholder
print('var', var, 'u rms', np.sqrt(var), 'eps true (15 nu int k2 E)', epsT)
rr = np.logspace(np.log10(0.3*eta), np.log10(0.3*L), 120)
Dr = np.array([2*np.trapezoid((1-np.cos(kk*x))*E, kk) for x in rr])
comp = Dr/(epsT**(2/3)*rr**(2/3))
for x in (10*eta, 30*eta, 100*eta, 300*eta, 1000*eta): print('r/eta', x/eta, 'D/(eps^{2/3} r^{2/3})', np.interp(x, rr, comp))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
ax[0].loglog(kk*eta, E/(epsT**(2/3)*kk**(-5/3)), k); ax[0].axhline(C1, color=r, ls=LS[1])
ax[0].set_xlabel('$k_1\\eta$'); ax[0].set_ylabel('$E_{11}\\,k_1^{5/3}/\\varepsilon^{2/3}$'); ax[0].set_ylim(1e-3, 1); ax[0].set_xlim(1e-3, 3)
ax[1].semilogx(rr/eta, comp, k); ax[1].axhline(2*I*C1, color=r, ls=LS[1]); ax[1].set_xlabel('$r/\\eta$'); ax[1].set_ylabel('$D_{LL}/(\\varepsilon r)^{2/3}$')
ax[1].set_ylim(0, 2.6)
fig.tight_layout(); fs.save(fig, 'ch10_more4_struct', params=dict(C1=C1, L=L, nu=nu, eps=eps0))
# ---- 3 epsilon estimators and wire length
up2 = np.sqrt(var); Lint11 = np.pi/(2*var)*E11(1e-7)  # L11 = (pi/2u'^2) E11(0): E11(0)=0 for model -> not usable
# integral scale from autocorrelation integral via numeric: L = int R(r)/R(0) dr = pi E11(0)/(2 var) ; model E11(k->0)~k^2, so use u'^3/eps definition instead
print('3 u3/eps', up2**3/epsT, 'A=eps L/u3 with L=0.1', epsT*L/up2**3)
est_u3 = up2**3/L
for dm in (30, 100, 300, 1000):
    x = dm*eta; Dm = np.interp(x, rr, Dr); print(' D(r) estimate r/eta', dm, (Dm/(2.0*x**(2/3)))**1.5/epsT)
den = np.trapezoid(kk**2*E, kk)
ratios = []; ls_ = np.array([0.5, 1, 2, 4, 8, 16])
for l in ls_:
    H = (np.sin(kk*l*eta/2)/(kk*l*eta/2))**2; ratios.append(np.trapezoid(kk**2*E*H, kk)/den)
print('wire attenuation', dict(zip(ls_, np.round(ratios, 3))))
fig, ax = plt.subplots(figsize=(4.6, 3.2)); lg = np.logspace(-0.5, 1.4, 60)
rat = [np.trapezoid(kk**2*E*(np.sin(kk*l*eta/2)/(kk*l*eta/2))**2, kk)/den for l in lg]
ax.semilogx(lg, rat, k); ax.axhline(0.9, color=r, ls=LS[1]); ax.set_xlabel('wire length $l/\\eta$'); ax.set_ylabel('measured $\\varepsilon/\\varepsilon_{\\rm true}$'); ax.set_ylim(0, 1.05)
fig.tight_layout(); fs.save(fig, 'ch10_more4_wire', params=dict(model='E11 as in ch10_more4_struct'))
print(' l/eta for 0.9', np.interp(0.9, rat[::-1], lg[::-1]))
# ---- 4 convective velocity
sr = np.logspace(-2, 2, 200)  # rho2/rho1
U1, U2 = 2., 10.; dU = U2-U1
Uc_sq = (U1+np.sqrt(sr)*U2)/(1+np.sqrt(sr)); Uc_kh = (U1+sr*U2)/(1+sr)
for s in (1, 0.14, 7): print('4 s', s, (U1+np.sqrt(s)*U2)/(1+np.sqrt(s)), (U1+s*U2)/(1+s))
fig, ax = plt.subplots(figsize=(4.8, 3.2))
ax.semilogx(sr, (Uc_sq-U1)/dU, k, label='pressure balance (large structures)')
ax.semilogx(sr, (Uc_kh-U1)/dU, r, ls=LS[1], label='linear vortex sheet')
ax.axhline(0.5, color='0.6', lw=0.8); ax.set_xlabel('$\\rho_2/\\rho_1$ (fast over slow stream)'); ax.set_ylabel('$(U_c-U_1)/\\Delta U$'); ax.legend(fontsize=8, loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch10_more4_conv', params=dict(U1=U1, U2=U2))
# ---- 5 jet momentum check
Bu, S = 5.8, 0.094; a = 2*np.log(2); G = np.pi/a
for xd in (20, 30, 50): print('5 J/J0 mean only', G*(Bu*S)**2/(np.pi/4), 'BuS for J=J0', np.sqrt(np.pi/4/G))
print(' sens: 5% in S ->', 1.05**2-1)
eta_ = np.linspace(0, 3, 400); U = np.exp(-np.log(2)*eta_**2); al = 0.25
w1 = U**2*eta_; w2 = 0.4*al**2*U**2*eta_
print(' correction', np.trapezoid(w2, eta_)/np.trapezoid(w1, eta_), ' with alpha 0.35', 0.4*0.35**2)
# hot wire rectification
Iv = np.linspace(0.02, 1.0, 50); z = rng.standard_normal(400000); z2_ = rng.standard_normal(400000)
bias = []; 
for I_ in Iv:
    uu = 1+I_*z; vv = 0.8*I_*z2_; bias.append(np.mean(np.sqrt(uu**2+vv**2)))
for I_ in (0.1, 0.3, 0.5, 1.0): print(' I', I_, np.interp(I_, Iv, bias))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(eta_, w1, k, label='$\\overline{U}^{2}\\eta$ (mean only)'); ax[0].plot(eta_, w2*10, r, ls=LS[1], label='turbulence term $\\times10$')
ax[0].set_xlabel('$\\eta=r/r_{1/2}$'); ax[0].set_ylabel('integrand (arbitrary units)'); ax[0].legend(fontsize=8)
ax[1].plot(Iv, bias, k); ax[1].axhline(1, color='0.6', lw=0.8); ax[1].set_xlabel('local intensity $\\sigma_u/U$'); ax[1].set_ylabel('hot-wire mean / true mean')
fig.tight_layout(); fs.save(fig, 'ch10_more4_jetJ', params=dict(alpha=al, Bu=Bu, S=S))
