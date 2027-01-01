import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.linalg import solve_circulant
from scipy.integrate import quad
LS = fs.LS; rng = np.random.default_rng(7)
# ---- Q1 differential (Helmholtz) filter
Dl = 1.0; al = Dl/np.sqrt(24); sig2 = Dl**2/12
print('Q1 alpha=%.4f Delta  sigma^2=2alpha^2=%.5f (box: %.5f)' % (al, 2*al**2, sig2))
kD = np.linspace(0, 12, 400)/Dl
Gbox = np.sinc(kD*Dl/(2*np.pi)); Ggau = np.exp(-Dl**2*kD**2/24); Gsh = (kD < np.pi/Dl).astype(float); Ghm = 1/(1+al**2*kD**2)
for kd in [1, 2, 3.14159, 6, 10]:
    kk = kd/Dl; print('k Delta=%.2f  box %.3f gauss %.3f helmholtz %.3f' % (kd, np.sinc(kd/(2*np.pi)), np.exp(-kd**2/24), 1/(1+kd**2/24)))
# resolved-energy fraction for E=k^-5/3 on [1,1e3], Delta -> k_c=pi/Delta
kq = np.logspace(0, 3, 40001); E = kq**(-5/3); tot = np.trapezoid(E, kq)
for D in [0.5, 0.1, 0.02]:
    kd = kq*D; fr = {n: np.trapezoid(E*g**2, kq)/tot for n, g in [('sharp', (kd < np.pi).astype(float)), ('gauss', np.exp(-kd**2/24)), ('helm', 1/(1+kd**2/24)), ('box', np.sinc(kd/(2*np.pi)))]}
    print('Delta=%.2f resolved variance fraction' % D, {k: round(v, 3) for k, v in fr.items()}, ' energy at 1e3 retained: gauss %.2e helm %.2e' % (np.exp(-(1e3*D)**2/24)**2, (1/(1+(1e3*D)**2/24))**2))
# signal filtering: FFT vs tridiagonal
Nn = 512; x = np.arange(Nn)*2*np.pi/Nn; h = x[1]-x[0]; u = np.zeros(Nn)
for kx in range(1, 100): u += kx**(-5/6)*np.cos(kx*x+rng.uniform(0, 2*np.pi))
alp = 0.1; kf = np.fft.fftfreq(Nn, 1/Nn); ub_f = np.fft.ifft(np.fft.fft(u)/(1+alp**2*kf**2)).real
c = np.zeros(Nn); c[0] = 1+2*alp**2/h**2; c[1] = -alp**2/h**2; c[-1] = -alp**2/h**2
ub_fd = solve_circulant(c, u); print('FD tridiagonal vs spectral Helmholtz: max diff %.2e (rms signal %.3f)' % (np.abs(ub_fd-ub_f).max(), u.std()))
Gx = np.exp(-(x-np.pi)**2/(2*(alp*np.sqrt(2))**2)); Gx /= Gx.sum()
ub_g = np.fft.ifft(np.fft.fft(u)*np.exp(-(2*alp**2)*kf**2/2)).real
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
for (g, c_, l, n) in zip([Gbox, Ggau, Gsh, Ghm], 'krbg', LS, ['box', 'Gaussian', 'sharp spectral', 'Helmholtz']): ax[0].plot(kD*Dl, g, c_, ls=l, label=n)
ax[0].set_xlabel(r'$k\Delta$'); ax[0].set_ylabel(r'transfer function $\hat G(k)$'); ax[0].legend(loc='upper right'); ax[0].set_ylim(-0.3, 1.1)
ax[1].plot(x, u, 'k', lw=0.6, label='$u$'); ax[1].plot(x, ub_f, 'r', ls='--', label='Helmholtz'); ax[1].plot(x, ub_g, 'b', ls='-.', label='Gaussian, same $\\sigma^2$')
ax[1].set_xlabel('$x$ (m)'); ax[1].set_ylabel('velocity (m/s)'); ax[1].legend(loc='upper right', ncol=3, fontsize=7); ax[1].set_xlim(0, 2*np.pi); ax[1].set_ylim(-4, 5.5)
fig.tight_layout(); fs.save(fig, 'ch14_more5_helm', params=dict(Delta=Dl, alpha=al))
# ---- Q2 fluctuation-dissipation
kap = 10.; nue = 0.01; r = nue*kap**2; Et = 0.5; D = 2*nue*kap**2*Et  # <a^2>=D/r ; E=a^2/2 -> D = 2 r E
print('Q2 rate nu kappa^2=%.2f  noise D=%.3f  target E=%.2f' % (r, D, Et))
M = 20000; dt = 0.002; T = 6.0; nst = int(T/dt)
a0 = np.sqrt(2*Et)*rng.standard_normal(M); a1 = a0.copy(); a2 = a0.copy(); E1 = [0.5*np.mean(a1**2)]; E2 = [0.5*np.mean(a2**2)]; tt = [0]
for i in range(nst):
    a1 = a1-r*a1*dt; a2 = a2-r*a2*dt+np.sqrt(2*D*dt)*rng.standard_normal(M)
    if i % 25 == 24: E1.append(0.5*np.mean(a1**2)); E2.append(0.5*np.mean(a2**2)); tt.append((i+1)*dt)
print('E at t=%.1f: damping only %.4f (exact %.4f); with noise %.4f (target %.2f)' % (T, E1[-1], Et*np.exp(-2*r*T), E2[-1], Et))
# start from zero energy
b = np.zeros(M); Eb = [0.]; 
for i in range(nst):
    b = b-r*b*dt+np.sqrt(2*D*dt)*rng.standard_normal(M)
    if i % 25 == 24: Eb.append(0.5*np.mean(b**2))
print('zero start with noise: E(t=%.1f)=%.4f vs theory %.4f' % (T, Eb[-1], Et*(1-np.exp(-2*r*T))))
tt = np.array(tt); fig, ax = plt.subplots(figsize=(5.0, 3.3))
ax.plot(tt, E1, 'k', label='damping only'); ax.plot(tt, Et*np.exp(-2*r*tt), 'g', ls=':', label=r'$E_0\mathrm{e}^{-2\nu_e\kappa^2t}$'); ax.plot(tt, E2, 'r', ls='--', label='damping + FDT noise'); ax.plot(tt, Eb, 'b', ls='-.', label='noise, zero start'); ax.axhline(Et, color='0.5', lw=0.6)
ax.set_xlabel('$t$ (s)'); ax.set_ylabel('mode energy $\\langle a^2\\rangle/2$ (m$^2$/s$^2$)'); ax.legend(loc='center right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch14_more5_fdt', params=dict(kappa=kap, nu_e=nue, E_target=Et, M=M))
# ---- Q3 Leonard
Nn = 1024; x = np.arange(Nn)*2*np.pi/Nn; kf = np.fft.fftfreq(Nn, 1/Nn); u = np.sin(x)+0.5*np.sin(8*x+0.3)+0.3*np.sin(20*x+1.0)
def filt(f, Dl): return np.fft.ifft(np.fft.fft(f)*np.exp(-Dl**2*kf**2/24)).real
Dl = 0.3; ub = filt(u, Dl); tau = filt(u*u, Dl)-ub*ub; Lc = filt(ub*ub, Dl)-ub*ub; up = u-ub; Cc = 2*(filt(ub*up, Dl)-0*ub); Cc = filt(ub*up, Dl)+filt(up*ub, Dl); Rr = filt(up*up, Dl)
print('Q3 tau=L+C+R check max %.2e' % np.abs(tau-Lc-Cc-Rr).max(), ' rms tau %.4f L %.4f C %.4f R %.4f' % (tau.std(), Lc.std(), Cc.std(), Rr.std()))
print('mean tau %.4f L %.4f C %.4f R %.4f' % (tau.mean(), Lc.mean(), Cc.mean(), Rr.mean()))
print('Ghat at k=1,8,20: %s' % np.round(np.exp(-Dl**2*np.array([1, 8, 20])**2/24), 3))
Dt = 2*Dl  # test filter, Gaussian composition: variance adds -> Delta_t^2 = Delta^2 + Delta_hat^2
Dh = np.sqrt(Dt**2-Dl**2)  # extra filter so that total filter = test width Dt... define test filter hat with width Dh so combined = Dt
hat = lambda f: filt(f, Dh); T_ = hat(filt(u*u, Dl))-hat(ub)*hat(ub)*0  # placeholder
Tij = filt(hat(u*u), 0)  # unused
Tt = np.fft.ifft(np.fft.fft(u*u)*np.exp(-Dt**2*kf**2/24)).real-np.fft.ifft(np.fft.fft(ub)*np.exp(-Dh**2*kf**2/24)).real**2   # T = \hat{\bar{uu}} - \hat{\bar u}\hat{\bar u}
Lg = hat(ub*ub)-hat(ub)*hat(ub)  # Germano resolved stress
print('Germano identity: max|L_G - (T - hat tau)| = %.2e ; rms L_G %.4f rms T %.4f rms hat tau %.4f' % (np.abs(Lg-(Tt-hat(tau))).max(), Lg.std(), Tt.std(), hat(tau).std()))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].plot(x, tau, 'k', label=r'$\tau$'); ax[0].plot(x, Lc, 'r', ls='--', label='Leonard $L$'); ax[0].plot(x, Cc, 'b', ls='-.', label='cross $C$'); ax[0].plot(x, Rr, 'g', ls=':', label='Reynolds-type $R$')
ax[0].set_xlabel('$x$ (m)'); ax[0].set_ylabel('stress (m$^2$/s$^2$)'); ax[0].set_xlim(0, 2*np.pi); ax[0].legend(loc='upper right', ncol=2, fontsize=7); ax[0].set_ylim(-0.45, 0.75)
ax[1].plot(x, tau, 'k', label=r'$\tau$ (grid filter)'); ax[1].plot(x, Tt, 'r', ls='--', label=r'$T$ (grid+test filter)'); ax[1].plot(x, Lg, 'b', ls='-.', label=r'Germano $\mathcal{L}=T-\hat\tau$'); ax[1].plot(x, hat(tau), 'g', ls=':', label=r'$\hat\tau$')
ax[1].set_xlabel('$x$ (m)'); ax[1].set_ylabel('stress (m$^2$/s$^2$)'); ax[1].set_xlim(0, 2*np.pi); ax[1].legend(loc='upper right', ncol=2, fontsize=7); ax[1].set_ylim(-0.05, 0.55)
fig.tight_layout(); fs.save(fig, 'ch14_more5_leonard', params=dict(Delta=Dl, Delta_test=Dt))
# ---- Q4 PIV
nu = 1.5e-5; eta = 1e-4; eps = nu**3/eta**4; C = 1.5; be = 5.2; L = 1000*eta
kk = np.logspace(np.log10(1/L), np.log10(60/eta), 60000); E3 = C*eps**(2/3)*kk**(-5/3)*np.exp(-be*kk*eta)
# E11(k1) = int_{k1}^inf E(k)/k (1-k1^2/k^2) dk
k1 = np.logspace(np.log10(1/L), np.log10(30/eta), 1500)
def e11(k): m = kk >= k; return np.trapezoid(E3[m]/kk[m]*(1-k**2/kk[m]**2), kk[m]) if m.sum() > 2 else 0.
E11 = np.array([e11(k) for k in k1])
tv = np.trapezoid(E11, k1); eps_m = 15*nu*np.trapezoid(k1**2*E11, k1); print('Q4 eps=%.2f  model eps from 15nu int k1^2 E11 = %.2f  u2 = %.3f' % (eps, eps_m, tv))
ws = np.array([2, 4, 8, 16, 32, 64, 128])*eta; fv = []; fe = []; fe2 = []
for w in ws:
    g = np.sinc(k1*w/(2*np.pi))**2; fv.append(np.trapezoid(E11*g, k1)/tv); fe.append(np.trapezoid(k1**2*E11*g, k1)/np.trapezoid(k1**2*E11, k1))
    hh = w/2; km2 = (np.sin(k1*hh)/hh)**2; fe2.append(np.trapezoid(km2*E11*g, k1)/np.trapezoid(k1**2*E11, k1))
for w, a_, b_, c_ in zip(ws/eta, fv, fe, fe2): print('w/eta=%4d  variance %.3f  eps(filter only) %.3f  eps(filter+central diff h=w/2) %.3f' % (w, a_, b_, c_))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].loglog(k1*eta, k1*E11/(eps**(2/3)*k1**(-2/3)), 'k', label='unfiltered'); ax[0].set_xlabel(r'$\kappa_1\eta$'); ax[0].set_ylabel(r'$\kappa_1^{5/3}E_{11}/\varepsilon^{2/3}$')
for w, c_, l in zip([8, 32, 128], 'rbg', LS[1:]): ax[0].loglog(k1*eta, k1**(5/3)*E11*np.sinc(k1*w*eta/(2*np.pi))**2/eps**(2/3)/ (k1**0), c_, ls=l, label=r'$w=%d\eta$' % w)
ax[0].set_ylim(1e-3, 2); ax[0].set_xlim(1e-3, 3); ax[0].legend(loc='lower left', fontsize=8)
ax[1].semilogx(ws/eta, fv, 'k', label='velocity variance'); ax[1].semilogx(ws/eta, fe, 'r', ls='--', label=r'$\varepsilon$, filter only'); ax[1].semilogx(ws/eta, fe2, 'b', ls='-.', label=r'$\varepsilon$, filter + finite difference')
ax[1].set_xlabel(r'window width $w/\eta$'); ax[1].set_ylabel('fraction recovered'); ax[1].legend(loc='lower left', fontsize=8); ax[1].set_ylim(0, 1.05)
fig.tight_layout(); fs.save(fig, 'ch14_more5_piv', params=dict(nu=nu, eta=eta, C=C, beta=be, L_over_eta=1000))
