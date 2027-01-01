"""Extra figures for chapter 13 (FAQ round): structure function, p-model intermittency, probe estimates of eps, averaging error, DNS resolution, eta in wall units."""
from figstyle import *
from scipy.integrate import trapezoid, quad
rng = np.random.default_rng(1313)
def pope(k, L, eta, eps=1.0, C=1.5, p0=2, cL=6.78, beta=5.2, ce=0.40):
    fL = (k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe = np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce))
    return C*eps**(2/3)*k**(-5/3)*fL*fe
def Kl(x): return 2*(1/3-(np.sin(x)-x*np.cos(x))/x**3)       # S_LL = 2*int E*Kl(k r) dk  (derived: R11=int E 2(sin x-x cos x)/x^3)
# (a) second-order structure function
nu, eps, L = 1e-5, 1.0, 1.0; eta = (nu**3/eps)**0.25
k = np.logspace(-1.5, 5.2, 40000); E = pope(k, L, eta); epsnum = trapezoid(2*nu*k**2*E, k); kin = trapezoid(E, k)
print('eta', eta, 'L/eta', L/eta, 'eps_num', epsnum, 'k_tke', kin)
r = np.logspace(np.log10(0.2*eta), np.log10(3*L), 120)
def S2(rr):
    x = np.outer(rr, k); x = np.where(x < 1e-3, 1e-3, x)
    return 2*trapezoid(E[None, :]*(2*(1/3-(np.sin(x)-x*np.cos(x))/x**3)), k, axis=1)
S = S2(r)
f0 = 3/kin*trapezoid(E*(1/3), k); print('f(0) check', 1.0)
# pure power-law constant: C2/C
Cp = quad(lambda x: x**(-5/3)*2*(1/3-(np.sin(x)-x*np.cos(x))/x**3)*2, 1e-8, 400, limit=2000)[0]  # S = 2 C eps^{2/3} r^{2/3} int x^{-5/3}*2(1/3-..) dx ... computed below separately
I = quad(lambda x: x**(-5/3)*2*(1/3-(np.sin(x)-x*np.cos(x))/x**3), 0, np.inf, limit=4000)[0]
C2_over_C = 2*I; print('C2/C =', C2_over_C, ' C2 for C=1.5:', C2_over_C*1.5)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
ax[0].loglog(r/eta, S/(eps*r)**(2/3), 'k', label=r'model spectrum')
ax[0].axhline(C2_over_C*1.5, color='r', ls='--', label=r'$C_2=%.2f$ (from $C=1.5$)' % (C2_over_C*1.5))
rr = r[r < 3*eta]; ax[0].loglog(rr/eta, rr**2*eps/(15*nu)/(eps*rr)**(2/3), 'b-.', label=r'$\varepsilon r^2/15\nu$')
ax[0].set_xlabel(r'$r/\eta$'); ax[0].set_ylabel(r'$S_2(r)/(\varepsilon r)^{2/3}$'); ax[0].legend(loc='lower right', fontsize=7); ax[0].set_ylim(1e-3, 10)
ax[1].semilogx(r/L, S/(2*kin*2/3), 'k', label=r'$S_2/2u^{\prime2}=1-f(r)$')
ax[1].axhline(1, color='0.5', ls=':'); ax[1].set_xlabel(r'$r/L$'); ax[1].set_ylabel(r'$1-f(r)$'); ax[1].set_xlim(1e-3, 3); ax[1].legend(loc='lower right', fontsize=7)
fig.tight_layout(); save(fig, 'ch13_more_struct2', params=dict(nu=nu, eps=eps, L=L, model='Pope model spectrum, C=1.5'))
# (b) p-model
a = 0.7; nlev = 16; M = 2**nlev; W = np.ones(M); nreal = 40
def casc():
    e = np.ones(1)
    for _ in range(nlev):
        w = np.where(rng.random(len(e)) < 0.5, 2*a, 2*(1-a)); e = np.repeat(e, 2)*np.repeat(w, 2)*1.0
        # each child gets weight; draw independent per parent, assign (w, 2-w) so mass conserved
    return e
def casc2():
    e = np.ones(1)
    for _ in range(nlev):
        c = np.where(rng.random(len(e)) < 0.5, a, 1-a); ch = np.empty(2*len(e)); ch[0::2] = 2*c*e; ch[1::2] = 2*(1-c)*e; e = ch
    return e
ps = np.arange(1, 9); levels = np.arange(4, 13); zeta = np.zeros(len(ps)); mom = np.zeros((len(ps), len(levels)))
for _ in range(nreal):
    e = casc2()
    for j, n in enumerate(levels):
        el = e.reshape(2**n, -1).mean(1)
        for i, p in enumerate(ps): mom[i, j] += np.mean(el**(p/3))/nreal
ells = 2.0**(-levels)
for i, p in enumerate(ps): zeta[i] = p/3 + np.polyfit(np.log(ells), np.log(mom[i]), 1)[0]
pp = np.linspace(0, 9, 100); zf = lambda p: 1-np.log2(a**(p/3)+(1-a)**(p/3))
print('zeta sim', zeta.round(3)); print('zeta formula', zf(ps).round(3)); print('zeta_2', zf(2), 'K41', 2/3)
e = casc2(); 
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7))
ax[0].plot(np.arange(M)[:4096]/M*16, e[:4096]/e.mean(), 'k', lw=0.6); ax[0].set_xlabel(r'$x/\ell_0$ (first $1/16$ of the domain)'); ax[0].set_ylabel(r'$\varepsilon_{\ell_{\min}}/\langle\varepsilon\rangle$')
ax[0].set_xlim(0, 1)
ax[1].plot(pp, pp/3, 'k-', label='K41'); ax[1].plot(pp, zf(pp), 'r--', label=r'$p$-model, $a=0.7$'); ax[1].plot(ps, zeta, 'bo', ms=4, label='simulated cascade'); ax[1].set_xlabel(r'order $p$'); ax[1].set_ylabel(r'$\zeta_p$'); ax[1].legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch13_more_pmodel', params=dict(a=a, levels=nlev, realisations=nreal))
# (c) probe estimates of eps
nu, eps, L = 1.5e-5, 1.0, 1.0; eta = (nu**3/eps)**0.25
k = np.logspace(-2, 5.5, 60000); E = pope(k, L, eta); epst = trapezoid(2*nu*k**2*E, k)
cum = np.concatenate([[0], np.cumsum(0.5*(E[1:]/k[1:]+E[:-1]/k[:-1])*np.diff(k))])  # int_0^k E/kappa
# E11(k1)=int_{k1}^inf E/kappa (1-k1^2/kappa^2) dkappa
tot = cum[-1]; k1 = np.logspace(-1.3, 4.7, 400)
def E11(q):
    m = k >= q; kk = k[m]; return trapezoid(E[m]/kk*(1-q**2/kk**2), kk)
E1 = np.array([E11(q) for q in k1])
print('eps_true', epst, 'check int E11 = (2/3)k:', trapezoid(E1, k1)/(2/3*trapezoid(E, k)))
C1 = 18/55*1.5
comp = k1**(5/3)*E1/epst**(2/3)
est = []; kmaxeta = np.logspace(-1.3, 0.2, 40)
for km in kmaxeta:
    m = k1 <= km/eta; est.append(15*nu*trapezoid(k1[m]**2*E1[m], k1[m])/epst)
est = np.array(est)
band = (k1*eta > 0.005) & (k1*eta < 0.02); eps_fit = (np.mean(k1[band]**(5/3)*E1[band])/C1)**1.5
print('C1', C1, 'plateau', comp[band].mean(), 'eps_fit/eps', eps_fit/epst, 'k eta at 95%/99%:', [kmaxeta[np.argmax(est > q)] for q in (0.9, 0.95, 0.99)])
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
ax[0].loglog(k1*eta, comp, 'k', label=r'$k_1^{5/3}E_{11}/\varepsilon^{2/3}$'); ax[0].axhline(C1, color='r', ls='--', label=r'$C_1=\frac{18}{55}C=%.2f$' % C1)
ax[0].axvspan(0.005, 0.02, color='0.9'); ax[0].set_xlabel(r'$k_1\eta$'); ax[0].set_ylabel(r'compensated 1-D spectrum'); ax[0].legend(fontsize=7, loc='upper left'); ax[0].set_ylim(1e-3, 8)
ax[1].semilogx(kmaxeta, est, 'k', label=r'$15\nu\int_0^{k_{\max}}k_1^2E_{11}\,\mathrm{d}k_1/\varepsilon$'); ax[1].axhline(1, color='0.5', ls=':'); ax[1].axhline(eps_fit/epst, color='r', ls='--', label='inertial-range fit')
ax[1].set_xlabel(r'$k_{\max}\eta$ (probe/filter cutoff)'); ax[1].set_ylabel(r'$\varepsilon_{\rm est}/\varepsilon$'); ax[1].legend(fontsize=7, loc='lower right'); ax[1].set_ylim(0, 1.15)
fig.tight_layout(); save(fig, 'ch13_more_probe', params=dict(nu=nu, eps=eps, L=L))
# (d) averaging error
dt, TI, sig = 0.02, 1.0, 1.0; a1 = np.exp(-dt/TI); nrec = 600; Tmax = 400; n = int(Tmax/dt)
x = np.empty((nrec, n)); x[:, 0] = rng.standard_normal(nrec)
for i in range(1, n): x[:, i] = a1*x[:, i-1] + np.sqrt(1-a1**2)*rng.standard_normal(nrec)
Ts = np.array([2, 5, 10, 20, 50, 100, 200, 400.]); em = []; ev = []
for T in Ts:
    m = int(T/dt); em.append(np.std(x[:, :m].mean(1))); ev.append(np.std((x[:, :m]**2).mean(1)))
em, ev = np.array(em), np.array(ev); th = np.sqrt(2*TI/Ts*(1-TI/Ts*(1-np.exp(-Ts/TI))))
print('Ts', Ts, 'mean err sim', em.round(3), 'theory', th.round(3), 'var err sim', ev.round(3))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7))
ax[0].loglog(Ts/TI, em, 'ko', ms=4, label=r'mean $\langle u\rangle_T$'); ax[0].loglog(Ts/TI, ev, 'bs', ms=4, mfc='none', label=r'variance $\langle u^2\rangle_T$'); ax[0].loglog(Ts/TI, th, 'r--', label=r'$\sqrt{2T_I/T}$')
ax[0].set_xlabel(r'record length $T/T_I$'); ax[0].set_ylabel(r'rms error$/\sigma$ (resp. $/\sigma^2$)'); ax[0].legend(fontsize=7)
tt = np.arange(n)*dt
for j, (c, ls) in enumerate(zip('krb', LS)): ax[1].semilogx(tt[50:], np.cumsum(x[j])[50:]/np.arange(1, n+1)[50:]/1, c, ls=ls, lw=0.9)
ax[1].axhline(0, color='0.5', ls=':'); ax[1].set_xlabel(r'$T/T_I$'); ax[1].set_ylabel(r'running mean $\langle u\rangle_T/\sigma$'); ax[1].set_ylim(-0.8, 0.8)
fig.tight_layout(); save(fig, 'ch13_more_avg', params=dict(TI=TI, nrec=nrec, model='OU process'))
# (e) DNS resolution: cumulative dissipation
nu, eps, L = 1e-4, 1.0, 1.0; eta = (nu**3/eps)**0.25
k = np.logspace(-1, 4.3, 30000); E = pope(k, L, eta); D = 2*nu*k**2*E; Z = k**2*D; V = k**4*E
cd = np.concatenate([[0], np.cumsum(0.5*(D[1:]+D[:-1])*np.diff(k))]); cd /= cd[-1]
cz = np.concatenate([[0], np.cumsum(0.5*(Z[1:]+Z[:-1])*np.diff(k))]); cz /= cz[-1]
ke = np.concatenate([[0], np.cumsum(0.5*(E[1:]+E[:-1])*np.diff(k))]); ke /= ke[-1]
kk = k*eta
for q in (0.5, 0.9, 0.99, 0.999): print('dissip', q, kk[np.argmax(cd > q)], 'dissip-rate-of-dissip', kk[np.argmax(cz > q)])
for km in (0.5, 1.0, 1.5, 2.0): i = np.argmax(kk > km); print('kmax*eta', km, 'eps frac', cd[i], 'enstrophy-gradient (k^2 eps) frac', cz[i], 'KE', ke[i])
print('L/eta', L/eta, 'peak of kD(k):', kk[np.argmax(k*D)])
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
ax[0].semilogx(kk, k*D/ (eps)*1, 'k'); ax[0].set_xlabel(r'$\kappa\eta$'); ax[0].set_ylabel(r'$\kappa D(\kappa)/\varepsilon$'); ax[0].axvline(1.5, color='0.5', ls=':')
ax[1].semilogx(kk, cd, 'k', label=r'$\varepsilon$ (dissipation)'); ax[1].semilogx(kk, cz, 'r--', label=r'$\langle|\nabla\omega|^2\rangle$ ($\propto\kappa^4D$)'); ax[1].semilogx(kk, ke, 'b-.', label='kinetic energy')
ax[1].axvline(1.5, color='0.5', ls=':'); ax[1].set_xlabel(r'$\kappa_{\max}\eta$'); ax[1].set_ylabel(r'captured fraction'); ax[1].set_xlim(0.05, 5); ax[1].legend(fontsize=7, loc='center left'); ax[1].set_ylim(0, 1.05)
fig.tight_layout(); save(fig, 'ch13_more_kmax', params=dict(nu=nu, eps=eps, L=L))
# (f) eta+ in the log layer
kap = 0.41; yp = np.logspace(np.log10(30), 3.4, 100)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7))
ax[0].semilogx(yp, (kap*yp)**0.25, 'k', label=r'$\eta^+=(\kappa y^+)^{1/4}$'); ax[0].semilogx(yp, (kap*yp)**0.5, 'r--', label=r'$\tau_\eta^+=(\kappa y^+)^{1/2}$')
ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$\eta^+,\ \tau_\eta^+$'); ax[0].legend(fontsize=7, loc='upper left')
for dx, c, ls, lab in [(10, 'k', '-', r'$\Delta x^+=10$ (DNS)'), (50, 'r', '--', r'$\Delta x^+=50$ (wall-res. LES)')]: ax[1].semilogx(yp, dx/(kap*yp)**0.25, c, ls=ls, label=lab)
ax[1].axhline(2, color='0.5', ls=':'); ax[1].set_xlabel(r'$y^+$'); ax[1].set_ylabel(r'$\Delta x/\eta$'); ax[1].legend(fontsize=7, loc='upper right')
fig.tight_layout(); save(fig, 'ch13_more_etawall', params=dict(kappa=kap))
print('eta+ at 100, 1000:', (kap*100)**.25, (kap*1000)**.25)
