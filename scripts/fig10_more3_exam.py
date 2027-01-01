"""ch10 round 3: exam-style problems and information-theory bridges (all curves from formulas or simulation)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.optimize import brentq
k, r, b, c, m, g = 'k', 'r', 'b', 'c', 'm', 'g'; LS = fs.LS
# 1 round jet sizing
d, Uj, nu = 0.02, 40., 1.5e-5; Bu, S, ce = 5.8, 0.094, 0.32
x = np.linspace(8, 60, 200)
print('Re_d', Uj*d/nu, 'Q0', np.pi*d**2/4*Uj)
for xd in (10, 20, 30, 40, 50): print(xd, 'Uc', Bu*Uj/xd, 'rh mm', S*xd*d*1e3, 'Q/Q0', ce*xd, 'Q', ce*xd*np.pi*d**2/4*Uj, 'Re_loc', Bu*Uj/xd*S*xd*d/nu)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(x, Bu/x, k); ax[0].set_xlabel('$x/d$'); ax[0].set_ylabel('$U_c/U_j$ (black)')
a2 = ax[0].twinx(); a2.plot(x, S*x, r, ls=LS[1]); a2.set_ylabel('$r_{1/2}/d$ (red dashed)'); a2.tick_params(axis='y', colors='r')
ax[1].plot(x, ce*x, b); ax[1].set_xlabel('$x/d$'); ax[1].set_ylabel('$Q/Q_0$')
ax[1].axvspan(8, 30, color='0.9'); ax[1].text(10, 17, 'not yet\nself-similar', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch10_more3_jetsize', params=dict(d=d, Uj=Uj, Bu=Bu, S=S, ce=ce))
# 2 wake drag
D, U0 = 0.01, 10.; Us_U0, bh = 0.12, 0.020; ln2 = np.log(2)
eta = np.linspace(-3, 3, 400); gg = np.exp(-ln2*eta**2); a = Us_U0
I1, I2 = np.sqrt(np.pi/ln2), np.sqrt(np.pi/(2*ln2)); th_lin = a*bh*I1; th = a*bh*(I1-a*I2)
print('wake', I1, I2, th_lin, th, 2*th_lin/D, 2*th/D, 'x/theta', (1.63/a)**2, 'b/theta', bh/th, 'x/D', (1.63/a)**2*th/D)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(1-a*gg, eta, k); ax[0].set_xlabel('$U/U_0$'); ax[0].set_ylabel('$y/b$')
ax[1].plot(eta, a*gg*(1-a*gg), k, label='$(U/U_0)(1-U/U_0)$'); ax[1].plot(eta, a*gg, r, ls=LS[1], label='linearised $(U_s/U_0)g$')
ax[1].set_xlabel('$y/b$'); ax[1].set_ylabel('integrand of $\\theta/b$'); ax[1].set_ylim(0, 0.17); ax[1].legend(loc='upper right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch10_more3_wake', params=dict(a=a, b=bh, D=D))
# 3 rate distortion of a hot-wire record
sig2, T = 1.0, 0.01
S2 = lambda f: 2*sig2*T/(1+(2*np.pi*f*T)**2)
def RD(th):
    fc = np.sqrt(2*sig2*T/th-1)/(2*np.pi*T) if th < 2*sig2*T else 0.
    f = np.linspace(0, fc, 20001); R = 2*np.trapz(0.5*np.log2(S2(f)/th), f) if fc > 0 else 0.
    fh = np.linspace(fc, 1e6, 400001)
    Dv = 2*(np.trapz(S2(fh), fh) + th*fc) + 0  # tail beyond 1e6 negligible; sum min(S,th)
    Dv = 2*(th*fc + np.trapz(S2(fh), fh)); return R, Dv, fc
ths = np.logspace(-9, np.log10(2*T*0.999), 80); out = np.array([RD(t) for t in ths])
for Dt in (1e-1, 1e-2, 1e-3, 1e-4):
    t = brentq(lambda t: RD(t)[1]/sig2-Dt, 1e-12, 2*T*0.999); R, Dv, fc = RD(t); print('D/s2', Dt, 'R b/s', R, 'fc Hz', fc, 'SNR dB', 10*np.log10(1/Dt), 'bits/sample at 2fc', R/(2*fc))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
f = np.logspace(-1, 4, 400); ax[0].loglog(f, S2(f)/sig2, k)
th = brentq(lambda t: RD(t)[1]-1e-2, 1e-12, 2*T*0.999); ax[0].axhline(th, color='r', ls=LS[1]); ax[0].text(0.15, th*1.5, 'water level, $D=0.01\\sigma^2$', color='r', fontsize=8)
ax[0].set_xlabel('$f$ (Hz)'); ax[0].set_ylabel('two-sided PSD $S(f)/\\sigma^2$ (s)')
ax[1].semilogx(out[:, 1]/sig2, out[:, 0]/1e3, b); ax[1].set_ylim(0, 300); ax[1].set_xlabel('distortion $D/\\sigma^2$'); ax[1].set_ylabel('rate $R(D)$ (kbit/s)'); ax[1].invert_xaxis()
ax[1].axhline(20*12/1e0*1e0/1e0, color='k', ls=LS[2], lw=0.8) if False else None
ax[1].axhline(240, color='k', ls=LS[2], lw=0.8); ax[1].text(0.03, 252, '20 kHz $\\times$ 12 bit', fontsize=8, ha='center')
fig.tight_layout(); fs.save(fig, 'ch10_more3_ratedist', params=dict(sig2=sig2, T=T))
# 4 mutual information
rho = np.linspace(0, 0.99, 200); MI = -0.5*np.log2(1-rho**2)
rng = np.random.default_rng(1); R_ = -0.45; z = rng.multivariate_normal([0, 0], [[1, R_], [R_, 1]], 400000)
H2, xe, ye = np.histogram2d(z[:, 0], z[:, 1], bins=60, range=[[-4, 4]]*2); P = H2/H2.sum(); px, py = P.sum(1), P.sum(0)
nz = P > 0; mi_h = (P[nz]*np.log2(P[nz]/np.outer(px, py)[nz])).sum(); print('MI formula', -0.5*np.log2(1-R_**2), 'hist', mi_h)
gam = np.linspace(0.001, 0.999, 300); hb = -gam*np.log2(gam)-(1-gam)*np.log2(1-gam)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(rho, MI, k); ax[0].plot([0.45], [-0.5*np.log2(1-0.45**2)], 'ro'); ax[0].set_xlabel('correlation coefficient $|\\rho_{uv}|$'); ax[0].set_ylabel('$I(u;v)$ (bit)'); ax[0].text(0.05, 1.2, '$|\\rho|=0.45$: 0.16 bit', color='r', fontsize=8); ax[0].annotate('', (0.45, 0.2), (0.3, 1.1), arrowprops=dict(arrowstyle='->', color='r', lw=0.8))
ax[1].plot(gam, hb, b); ax[1].set_xlabel('intermittency factor $\\gamma$'); ax[1].set_ylabel('$h_b(\\gamma)$ (bit per sample)')
fig.tight_layout(); fs.save(fig, 'ch10_more3_mutual', params=dict(rho=R_, N=400000))
# 5 fit B and x0
xd = np.array([12, 16, 20, 25, 30, 40, 50.]); rng = np.random.default_rng(7)
Ucn = Bu_true = None
Btrue, x0true = 6.0, 3.0; UjUc = (xd-x0true)/Btrue*(1+0.02*rng.standard_normal(xd.size)); UjUc = np.round(UjUc, 2); Uc = Uj/UjUc
print('table', list(zip(xd, np.round(Uc, 2), UjUc)))
A = np.vstack([xd, np.ones_like(xd)]).T; (s1, i1), res, *_ = np.linalg.lstsq(A, UjUc, rcond=None)
cov = np.linalg.inv(A.T@A)*np.sum((UjUc-A@[s1, i1])**2)/(xd.size-2); B = 1/s1; x0 = -i1/s1
print('slope', s1, 'icpt', i1, 'B', B, 'x0', x0, 'se slope', np.sqrt(cov[0, 0]), 'se B', np.sqrt(cov[0, 0])/s1**2)
s0 = (xd@UjUc)/(xd@xd); print('through origin B', 1/s0, 'rms resid', np.sqrt(np.mean((UjUc-s0*xd)**2)), np.sqrt(np.mean((UjUc-A@[s1, i1])**2)))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); xx = np.linspace(0, 55, 50); xl = np.linspace(8, 55, 50)
ax[0].plot(xd, UjUc, 'ko'); ax[0].plot(xx, s1*xx+i1, r, ls=LS[1], label='free fit'); ax[0].plot(xx, s0*xx, b, ls=LS[2], label='forced $x_0=0$'); ax[0].set_xlabel('$x/d$'); ax[0].set_ylabel('$U_j/U_c$'); ax[0].legend()
ax[1].loglog(xd, Uc/Uj, 'ko'); ax[1].loglog(xl, 1/(s1*xl+i1), r, ls=LS[1]); ax[1].loglog(xl, 1/(s0*xl), b, ls=LS[2]); ax[1].set_xlabel('$x/d$'); ax[1].set_ylabel('$U_c/U_j$'); ax[1].set_xticks([10, 20, 40]); ax[1].set_xticklabels(['10', '20', '40']); ax[1].xaxis.set_minor_formatter(plt.NullFormatter())
fig.tight_layout(); fs.save(fig, 'ch10_more3_fitB', params=dict(Btrue=Btrue, x0true=x0true, seed=7))
# 6 laminar vs turbulent jet
xi = np.linspace(0, 5, 300); lam_r = xi/ (np.sqrt(np.sqrt(2)-1)*2) ; 
eta = np.linspace(0, 3, 300); lam = (1+(np.sqrt(2)-1)*eta**2)**-2; tur = np.exp(-ln2*eta**2)
Re = np.logspace(1, 5, 100)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(eta, lam, k, label='laminar'); ax[0].plot(eta, tur, r, ls=LS[1], label='turbulent (Gaussian)'); ax[0].set_xlabel('$r/r_{1/2}$'); ax[0].set_ylabel('$U/U_c$'); ax[0].legend()
ax[1].loglog(Re, Re/100, b); ax[1].axhline(1, color='k', ls=LS[2], lw=0.8); ax[1].set_xlabel('$\\mathrm{Re}_d=U_jd/\\nu$'); ax[1].set_ylabel('$Q_{turb}/Q_{lam}$ at the same $x$')
fig.tight_layout(); fs.save(fig, 'ch10_more3_laminar', params={})
nuT = 3/(32*Bu)*Uj*d; print('nuT/(Uj d)', 3/(32*Bu), 'S from nuT', 1.2872*3/(32*Bu)/0.2165, 'Re cross', 32*Bu/3)
