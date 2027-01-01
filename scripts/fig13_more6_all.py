import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.integrate import quad, solve_ivp
t0 = time.time()
# ---------- A: forced Burgers, third-order law S3 = -12 eps r + 6 nu S2'
N = 2048; nu = 6e-3; L = 2*np.pi; x = np.arange(N)*L/N; k = np.fft.fftfreq(N, 1/N)
dealias = (np.abs(k) < N/3); dt = 1e-3; rng = np.random.default_rng(3)
amp = 0.25; fm = (np.abs(k) >= 1) & (np.abs(k) <= 2)
u = np.sin(x); uh = np.fft.fft(u)
E_lin = np.exp(-nu*k**2*dt)
def nl(uh):
    u = np.fft.ifft(uh).real
    return -0.5j*k*np.fft.fft(u*u)*dealias
snaps = []; eps_acc = []
nsteps = 90000
for n in range(nsteps):
    a1 = nl(uh); u1 = E_lin**0.5*(uh+0.5*dt*a1)
    a2 = nl(u1); u2 = E_lin**0.5*uh+0.5*dt*a2
    a3 = nl(u2); u3 = E_lin*uh+dt*E_lin**0.5*a3
    a4 = nl(u3)
    uh = E_lin*uh+dt/6*(E_lin*a1+2*E_lin**0.5*(a2+a3)+a4)
    uh = uh+fm*N*amp*np.sqrt(dt)*(rng.standard_normal(N)+1j*rng.standard_normal(N))/np.sqrt(2)
    uh[0] = 0; uh = uh*dealias; uh[N//2] = 0
    if n > 20000 and n % 100 == 0:
        u = np.fft.ifft(uh).real; snaps.append(u.copy()); eps_acc.append(nu*np.mean(np.real(np.fft.ifft(1j*k*uh))**2))
    if n % 30000 == 0: print('A step', n, time.time()-t0, np.std(np.fft.ifft(uh).real), flush=True)
snaps = np.array(snaps); eps = np.mean(eps_acc); urms = snaps.std()
print('A eps=%.4g urms=%.4g nsnap=%d' % (eps, urms, len(snaps)))
shifts = np.unique(np.round(np.logspace(0, np.log10(N//4), 40)).astype(int)); r = shifts*L/N
S2 = np.array([np.mean((np.roll(snaps, -s, axis=1)-snaps)**2) for s in shifts]); S3 = np.array([np.mean((np.roll(snaps, -s, axis=1)-snaps)**3) for s in shifts])
dS2 = np.gradient(S2, r); pred = -12*eps*r+6*nu*dS2
for i in range(0, len(r), 4): print('A r=%.4f S3=%.4g -12eps r=%.4g pred=%.4g ratio S3/(-12 eps r)=%.3f' % (r[i], S3[i], -12*eps*r[i], pred[i], S3[i]/(-12*eps*r[i])))
shock = nu/ (urms)
print('A shock width ~ nu/urms=%.4f  L_f=%.2f' % (shock, 1/1.5))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(x, snaps[-1], 'k'); ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel(r'$u$')
ax[1].semilogx(r, -S3/(12*eps*r), 'k-', label=r'$-\langle\delta u^3\rangle/(12\varepsilon r)$'); ax[1].semilogx(r, -pred/(12*eps*r), 'r--', label=r'$-(6\nu S_2^{\prime}-12\varepsilon r)/(12\varepsilon r)$')
ax[1].axhline(1, color='b', ls=':'); ax[1].set_xlabel(r'separation $r$'); ax[1].set_ylabel('ratio'); ax[1].legend(fontsize=8, loc='lower left'); ax[1].set_ylim(0, 1.6)
fig.tight_layout(); fs.save(fig, 'ch13_more6_burgers3', params=dict(N=N, nu=nu, eps=eps, nsnap=len(snaps)))
# ---------- B: Taylor hypothesis with sweeping
rng = np.random.default_rng(11)
Lb = 400.0; Np = 2**17; dxp = Lb/Np; kp = 2*np.pi*np.fft.rfftfreq(Np, dxp)
eta = 0.004; kk = np.where(kp > 0, kp, 1)
amp_k = np.where((kp > 2*np.pi/50), kk**(-5/6)*np.exp(-(kk*eta)**(4/3)*1.0*1.5), 0)
amp_k = amp_k/np.sqrt(np.sum(amp_k**2/2)*1.0)
def pattern(I):
    ph = np.exp(2j*np.pi*rng.random(len(kp))); f = np.fft.irfft(amp_k*ph*len(kp)*2/np.sqrt(2)/np.sqrt(len(kp)*2), Np)
    return f/f.std()
U = 10.0; fs_s = 4000.0; T = 60.0; tt = np.arange(0, T, 1/fs_s)
def run(I, nreal=10):
    DR.clear(); sp_t = 0; sp_x = 0; Tl = 0.5; sig = I*U; Es = []
    for _ in range(nreal):
        p = pattern(I)*sig
        v = np.zeros(len(tt)); a = np.exp(-1/fs_s/Tl); w = rng.standard_normal(len(tt))*sig*np.sqrt(1-a*a)
        for i in range(1, len(tt)): v[i] = a*v[i-1]+w[i]
        Y = np.cumsum(v)/fs_s; X = (x0 := 0)+U*tt+Y
        s = np.interp(np.mod(X, Lb), np.arange(Np)*dxp, p, period=Lb)
        dp = np.fft.irfft(1j*kp*np.fft.rfft(p), Np); ds = np.interp(np.mod(X, Lb), np.arange(Np)*dxp, dp, period=Lb)*(U+v)
        DR.append(np.mean(ds**2)/U**2/np.mean(dp**2))
        n = 2**15; F = np.mean([np.abs(np.fft.rfft(s[j:j+n]*np.hanning(n)))**2 for j in range(0, len(s)-n, n//2)], axis=0)
        F = F/(fs_s*np.sum(np.hanning(n)**2))*2; f = np.fft.rfftfreq(n, 1/fs_s)
        Et = F*U/(2*np.pi); kt = 2*np.pi*f/U
        Px = np.abs(np.fft.rfft(p))**2/(Np/dxp*0+1); Ex = 2*dxp/Np*np.abs(np.fft.rfft(p))**2/(2*np.pi)
        Es.append((kt, Et, Ex))
    kt = Es[0][0]; Et = np.mean([e[1] for e in Es], axis=0); Ex = np.mean([e[2] for e in Es], axis=0)
    return kt, Et, np.interp(kt, kp, Ex)
DR = []
res = {}
for I in (0.05, 0.2, 0.4):
    kt, Et, Ex = run(I); res[I] = (kt, Et, Ex); print('B I=%.2f  <(dsdt/U)^2>/<(dp/dx)^2> = %.4f  (1+I^2 = %.4f); -I^2/9 spectral level pred %.4f' % (I, np.mean(DR), 1+I*I, 1-I*I/9))
    sel = (kt > 1) & (kt < 25)
    print('B I=%.2f variance ratio(1<k<25) measured/true = %.3f ; ratio at k=3,10,25: %s' % (I, np.sum(Et[sel])/np.sum(Ex[sel]), [round(float(np.interp(q, kt, Et)/np.interp(q, kt, Ex)), 3) for q in (3, 10, 25)]), flush=True)
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for (I, (kt, Et, Ex)), c, ls in zip(res.items(), 'krb', ['-', '--', '-.']):
    m = (kt > 0.5) & (kt < 60); w = np.ones(21)/21
    ax.semilogx(kt[m][10:-10], np.convolve(Et[m]/Ex[m], w, 'same')[10:-10], color=c, ls=ls, label=r'$u^\prime/U=%.2f$' % I)
ax.axhline(1, color='g', ls=':'); ax.set_xticks([3, 5, 10, 20, 50]); ax.set_xticklabels(['3', '5', '10', '20', '50']); ax.minorticks_off(); ax.set_xlabel(r'wavenumber $k=2\pi f/U$ (m$^{-1}$)'); ax.set_ylabel(r'$E_{\rm probe}(k)/E_{\rm true}(k)$'); ax.legend(fontsize=8); ax.set_ylim(0.5, 2)
fig.tight_layout(); fs.save(fig, 'ch13_more6_taylor', params=dict(U=U, Tl=0.5))
print('B time', time.time()-t0)
# ---------- C: decay of grid turbulence
def decay(inv_pow, A=0.5, u20=1.0, L0=1.0, tend=2000):
    I = u20*L0**inv_pow
    f = lambda t, y: [-A*y[0]**1.5/ (I/y[0])**(1/inv_pow)]
    s = solve_ivp(f, [0, tend], [u20], rtol=1e-10, atol=1e-14, dense_output=True)
    t = np.logspace(0, np.log10(tend), 200); q = s.sol(t)[0]; Lq = (I/q)**(1/inv_pow); return t, q, Lq
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for ip, c, ls, nm in ((3, 'k', '-', 'Saffman $u^2L^3$'), (5, 'r', '--', 'Batchelor $u^2L^5$')):
    t, q, Lq = decay(ip); tt0 = t[100:]; ex = -np.gradient(np.log(q), np.log(t)); eL = np.gradient(np.log(Lq), np.log(t))
    print('C inv', ip, 'late exponents n=%.4f (theory %.4f) m=%.4f (theory %.4f)' % (ex[-1], 6/5 if ip == 3 else 10/7, eL[-1], 2/5 if ip == 3 else 2/7))
    ax[0].loglog(t, q, color=c, ls=ls, label=nm); ax[1].loglog(t, Lq, color=c, ls=ls, label=nm)
ax[0].set_xlabel(r'time $t$ (non-dimensional)'); ax[0].set_ylabel(r'$u^2/u_0^2$'); ax[1].set_xlabel(r'time $t$ (non-dimensional)'); ax[1].set_ylabel(r'$L/L_0$'); ax[0].legend(fontsize=8); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch13_more6_decay', params=dict(A=0.5))
for n in (6/5, 10/7):
    print('C ratio u2 over factor 4 in t: n=%.3f -> %.4f ; L ratio %.3f' % (n, 4**-n, 4**(2/(n*5/2+0)) if False else 4**((2/5) if n == 6/5 else (2/7))))
print('C measured example ratio 4.33e-4/6.0e-4 =', 2.6e-4/6.0e-4, ' n=', -np.log(2.6e-4/6.0e-4)/np.log(2))
# ---------- D: epsilon estimators from E11 with probe length
nu_ = 1.5e-5; eps_nom = 0.5; Lint = 0.3; C = 1.5; beta = 5.2; ceta = 0.40; cL = 6.78
eta = (nu_**3/eps_nom)**0.25
def Emod(kap): return C*eps_nom**(2/3)*kap**(-5/3)*(kap*Lint/np.sqrt((kap*Lint)**2+cL))**(11/3)*np.exp(-beta*(((kap*eta)**4+ceta**4)**0.25-ceta))
lk = np.logspace(-3, 2.2, 3000)*1/eta*1e-0; lk = np.logspace(np.log10(0.05/Lint), np.log10(30/eta), 6000)
Ek = Emod(lk); eps_true = 2*nu_*np.trapezoid(lk**2*Ek, lk); print('D eta=%.3g m eps_nominal=%.3f eps_model=%.4f L/eta=%.0f' % (eta, eps_nom, eps_true, Lint/eta))
k1 = np.logspace(np.log10(0.2/Lint), np.log10(3/eta), 400)
def E11f(k1v): 
    m = lk >= k1v; kap = lk[m]
    return np.trapezoid(Emod(kap)/kap*(1-k1v**2/kap**2), kap) if m.sum() > 2 else 0.
E11 = np.array([E11f(a) for a in k1])
print('D check 15 nu int k1^2 E11 dk1 / eps_model =', 15*nu_*np.trapezoid(k1**2*E11, k1)/eps_true)
C1 = 18/55*C
def est(l):
    att = np.sinc(k1*l/(2*np.pi))**2; Em = E11*att
    okA = k1*eta < 1.0
    A = 15*nu_*np.trapezoid((k1**2*Em)[okA], k1[okA])
    win = (k1*Lint > 40) & (k1*eta < 0.05)
    B = np.mean((Em[win]*k1[win]**(5/3)/C1)**1.5)
    return A/eps_true, B/eps_true
print('D window k1 L in [40,..], k1 eta<0.05: k1 range %.1f-%.1f m^-1' % (k1[(k1*Lint > 40) & (k1*eta < 0.05)][[0, -1]][0], k1[(k1*Lint > 40) & (k1*eta < 0.05)][[0, -1]][1]))
ls_ = np.array([0.1, 0.25, 0.5, 1, 2, 4, 8, 16]); out = np.array([est(a*eta) for a in ls_])
for a, o in zip(ls_, out): print('D l/eta=%.2f  eps_grad/eps=%.3f  eps_fit/eps=%.3f' % (a, o[0], o[1]))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].loglog(k1*eta, k1**(5/3)*E11/(eps_true**(2/3)), 'k-', label=r'true')
for a, c, ls in ((2, 'r', '--'), (8, 'b', '-.')): ax[0].loglog(k1*eta, k1**(5/3)*E11*np.sinc(k1*a*eta/(2*np.pi))**2/(eps_true**(2/3)), color=c, ls=ls, label=r'$\ell/\eta=%d$' % a)
ax[0].axhline(C1, color='g', ls=':'); ax[0].set_xlabel(r'$k_1\eta$'); ax[0].set_ylabel(r'$k_1^{5/3}E_{11}/\varepsilon^{2/3}$'); ax[0].legend(fontsize=8, loc='lower left'); ax[0].set_ylim(1e-2, 1)
ax[1].semilogx(ls_, out[:, 0], 'k-o', ms=3, label=r'gradient estimator'); ax[1].semilogx(ls_, out[:, 1], 'r--s', ms=3, label=r'inertial-range fit'); ax[1].axhline(1, color='g', ls=':')
ax[1].set_xlabel(r'wire length $\ell/\eta$'); ax[1].set_ylabel(r'$\varepsilon_{\rm est}/\varepsilon$'); ax[1].legend(fontsize=8); ax[1].set_ylim(0, 1.3)
fig.tight_layout(); fs.save(fig, 'ch13_more6_epsest', params=dict(nu=nu_, L=Lint, eta=eta))
# ---------- E: scale ladders for three flows (interview) 
flows = [('coffee', 0.3, 0.04, 1e-6), ('water pipe', 1.0, 0.05, 1e-6), ('atmosphere', 1.0, 100., 1.5e-5)]
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for (nm, uu, LL, nn), c, ls in zip(flows, 'krb', ['-', '--', '-.']):
    ee = uu**3/LL; et = (nn**3/ee)**0.25; tau = (nn/ee)**0.5; ue = (nn*ee)**0.25
    print('E %-10s u=%.2f L=%.3g nu=%.2g eps=%.4g eta=%.3g m tau_eta=%.3g s u_eta=%.3g m/s L/eta=%.3g ReL=%.3g ReL^.75=%.3g' % (nm, uu, LL, nn, ee, et, tau, ue, LL/et, uu*LL/nn, (uu*LL/nn)**.75))
    kap = np.logspace(np.log10(0.3/LL), np.log10(3/et), 400)
    Ek_ = C*ee**(2/3)*kap**(-5/3)*(kap*LL/np.sqrt((kap*LL)**2+cL))**(11/3)*np.exp(-beta*(((kap*et)**4+ceta**4)**0.25-ceta))
    ax.loglog(kap, Ek_, color=c, ls=ls, label=nm)
ax.set_xlabel(r'wavenumber $\kappa$ (m$^{-1}$)'); ax.set_ylabel(r'$E(\kappa)$ (m$^3$s$^{-2}$)'); ax.legend(fontsize=8, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch13_more6_ladder', params=dict(flows=str(flows)))
# ---------- F: DNS cost Re^3
Re = np.logspace(2, 8, 25); Lbox = 10; kme = 1.5
Ngrid = Lbox*Re**0.75*kme/np.pi; steps = 6*Ngrid/Lbox*Lbox/10*10/10*10/10  # steps=60 L/dx = 6 N (box 10L)
steps = 6*Ngrid; flop = 3000*Ngrid**3*steps
for R in (1e3, 1e4, 1e5, 1e6, 1e7): 
    n_ = Lbox*R**0.75*kme/np.pi; st = 6*n_; fl = 3000*n_**3*st
    print('F ReL=%.0e N=%.3g points=%.3g steps=%.3g flop=%.3g  days@1Pflop/s,10%%: %.3g' % (R, n_, n_**3, st, fl, fl/(1e14)/86400))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].loglog(Re, Ngrid**3, 'k'); ax[0].loglog(Re, 1e3*Re**2.25/Re[0]**2.25*Ngrid[0]**3/1e3, 'r--', label=r'slope $9/4$'); ax[0].set_xlabel(r'$\mathrm{Re}_L=u^\prime L/\nu$'); ax[0].set_ylabel(r'grid points $N^3$'); ax[0].legend(fontsize=8)
ax[1].loglog(Re, flop, 'k'); ax[1].loglog(Re, flop[0]*(Re/Re[0])**3, 'r--', label=r'slope $3$'); ax[1].axhline(1e14*86400*30, color='b', ls='-.', label=r'1 Pflop/s at 10\%, 30 days'); ax[1].set_xlabel(r'$\mathrm{Re}_L$'); ax[1].set_ylabel('total flop'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch13_more6_cost', params=dict(Lbox=Lbox, kmax_eta=kme))
print('total', time.time()-t0)
