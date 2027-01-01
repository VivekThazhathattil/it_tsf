import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
t0 = time.time()
cache = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'build', 'burgers_more6_snaps.npy')
N = 2048; nu = 6e-3; L = 2*np.pi; x = np.arange(N)*L/N; k = np.fft.fftfreq(N, 1/N)
if os.path.exists(cache): snaps = np.load(cache)
else:
    dealias = (np.abs(k) < N/3); dt = 1e-3; rng = np.random.default_rng(3); amp = 0.25; fm = (np.abs(k) >= 1) & (np.abs(k) <= 2)
    uh = np.fft.fft(np.sin(x)); E_lin = np.exp(-nu*k**2*dt); snaps = []
    def nl(uh): return -0.5j*k*np.fft.fft(np.fft.ifft(uh).real**2)*dealias
    for n in range(70000):
        a1 = nl(uh); u1 = E_lin**0.5*(uh+0.5*dt*a1); a2 = nl(u1); u2 = E_lin**0.5*uh+0.5*dt*a2; a3 = nl(u2); u3 = E_lin*uh+dt*E_lin**0.5*a3; a4 = nl(u3)
        uh = E_lin*uh+dt/6*(E_lin*a1+2*E_lin**0.5*(a2+a3)+a4)
        uh = uh+fm*N*amp*np.sqrt(dt)*(rng.standard_normal(N)+1j*rng.standard_normal(N))/np.sqrt(2); uh[0] = 0; uh = uh*dealias; uh[N//2] = 0
        if n > 20000 and n % 100 == 0: snaps.append(np.fft.ifft(uh).real.copy())
    snaps = np.array(snaps); os.makedirs(os.path.dirname(cache), exist_ok=True); np.save(cache, snaps)
print('data', snaps.shape, time.time()-t0, 'urms', snaps.std(), flush=True)
def filt(f, D): return np.fft.ifft(np.fft.fft(f, axis=-1)*np.exp(-k**2*D**2/24), axis=-1).real
def ddx(f): return np.fft.ifft(1j*k*np.fft.fft(f, axis=-1), axis=-1).real
S = snaps[::3]
res = {}
for D in (0.1, 0.2, 0.4):
    ub = filt(S, D); tau = filt(S*S, D)-ub**2; ux = ddx(ub)
    Pi = -0.5*tau*ux; Pim = Pi.mean()
    c = 2*Pim/np.mean(np.abs(ux)**3); tS = -c*np.abs(ux)*ux; tG = D**2/12*ux**2; tB = filt(ub*ub, D)-filt(ub, D)**2
    out = {}
    for nm, tm in (('Smagorinsky', tS), ('gradient', tG), ('similarity', tB)):
        rho = np.corrcoef(tau.ravel(), tm.ravel())[0, 1]; Pm = -0.5*tm*ux; rP = np.corrcoef(Pi.ravel(), Pm.ravel())[0, 1]
        out[nm] = (rho, Pm.mean()/Pim, rP, np.mean(Pm < 0)); print('A D=%.2f %-11s corr(tau)=%.3f <Pi>/<Pi_exact>=%.3f corr(Pi)=%.3f backscatter frac=%.3f' % (D, nm, *out[nm]))
    print('A D=%.2f exact backscatter frac %.3f  <Pi>=%.4g  Smag c=%.4g -> nuT-coefficient C_s^2 (tau=-2 (CsD)^2|ux|ux) = %.4g ; eps(1D)=%.4g' % (D, np.mean(Pi < 0), Pim, c, c/(2*D**2), nu*np.mean(ddx(S)**2)))
    res[D] = (ub, tau, tS, tG, tB, ux)
    # closure term size
    adv = ub*ux; clo = 0.5*ddx(tau); print('A D=%.2f rms(closure 0.5 tau_x)/rms(ub ub_x)=%.4f ; rms ratio dissip nu ub_xx / ub ub_x = %.4f' % (D, clo.std()/adv.std(), (nu*ddx(ddx(ub))).std()/adv.std()))
D = 0.2; ub, tau, tS, tG, tB, ux = res[D]; j = 5; sel = slice(0, 1024)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(x[sel], S[j][sel], color='0.6', lw=1, label=r'$u$'); ax[0].plot(x[sel], ub[j][sel], 'k', label=r'$\bar u$ ($\Delta=0.2$)'); ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel(r'$u$'); ax[0].legend(fontsize=8)
ax[1].plot(x[sel], tau[j][sel], 'k', label='exact'); ax[1].plot(x[sel], tS[j][sel], 'r--', label='Smagorinsky'); ax[1].plot(x[sel], tG[j][sel], 'b-.', label='gradient'); ax[1].plot(x[sel], tB[j][sel], 'c:', label='similarity')
ax[1].set_xlabel(r'$x$'); ax[1].set_ylabel(r'$\tau$'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch14_more6_models', params=dict(Delta=D, nu=nu))
Ds = np.logspace(np.log10(0.03), np.log10(1.2), 14); ratio = []; 
for D in Ds:
    ub = filt(S, D); tau = filt(S*S, D)-ub**2; ratio.append(0.5*ddx(tau).std()/(ub*ddx(ub)).std())
print('A closure ratio vs Delta', [(round(d, 3), round(r, 3)) for d, r in zip(Ds, ratio)])
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.semilogx(Ds, ratio, 'k-o', ms=3); ax.set_xlabel(r'filter width $\Delta$'); ax.set_ylabel(r'rms$(\frac{1}{2}\partial_x\tau)$ / rms$(\bar u\,\partial_x\bar u)$'); fig.tight_layout(); fs.save(fig, 'ch14_more6_closure', params=dict(nu=nu))
# ---------- B Favre
rho_u, rho_b, U_u, dl, Dl = 1.2, 0.2, 0.4, 0.2e-3, 1e-3
xx = np.linspace(-8e-3, 8e-3, 16001); h = xx[1]-xx[0]
rho = rho_u+(rho_b-rho_u)*(1+np.tanh(xx/dl))/2; m = rho_u*U_u; u = m/rho
def gf(f, D): 
    s = D/np.sqrt(12); kk = np.exp(-0.5*((np.arange(-4000, 4001)*h)/s)**2); kk /= kk.sum(); return np.convolve(f, kk, 'same')
rb = gf(rho, Dl); ub = gf(u, Dl); mb = gf(rho*u, Dl); ut = mb/rb
mid = (np.abs(xx) < 4e-3)
print('B max|ut-ub|/ub=%.3f at x=%.3g ; unclosed Reynolds mass flux (m - rb*ub)/m max=%.3f ; u range %.2f-%.2f' % (np.max(np.abs(ut-ub)[mid]/ub[mid]), xx[mid][np.argmax(np.abs(ut-ub)[mid])], np.max(np.abs(m-rb*ub)[mid]/m), u.min(), u.max()))
uuf = gf(rho*u*u, Dl)/rb; tfav = uuf-ut**2; tre = gf(u*u, Dl)-ub**2
print('B Favre stress max %.4g (rho_bar*tau) %.4g ; Reynolds-filter tau max %.4g ; flux rho u u = m u ; max rb*tfav=%.4g  max of (rho uu)bar-rb ub ub %.4g' % (tfav.max(), (rb*tfav).max(), tre.max(), (rb*tfav).max(), (gf(rho*u*u, Dl)-rb*ub*ub).max()))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); xm = xx*1e3
ax[0].plot(xm, rho/rho_u, color='0.6', label=r'$\rho/\rho_u$'); ax[0].plot(xm, rb/rho_u, 'g:', label=r'$\bar\rho/\rho_u$'); ax[0].set_xlabel(r'$x$ (mm)'); ax[0].set_ylabel(r'$\rho/\rho_u$'); ax[0].legend(fontsize=8)
ax[1].plot(xm, u, color='0.6', label=r'$u$'); ax[1].plot(xm, ub, 'k--', label=r'$\bar u$ (Reynolds)'); ax[1].plot(xm, ut, 'r-', label=r'$\tilde u$ (Favre)'); ax[1].set_xlabel(r'$x$ (mm)'); ax[1].set_ylabel(r'$u$ (m/s)'); ax[1].legend(fontsize=8)
for a in ax: a.set_xlim(-4, 4)
fig.tight_layout(); fs.save(fig, 'ch14_more6_favre', params=dict(rho_u=rho_u, rho_b=rho_b, U_u=U_u, delta=dl, Delta=Dl))
# ---------- C ABL numbers
us, z, Dz, nu_a, kv = 0.35, 50., 10., 1.5e-5, 0.41; C = 1.5
eps = us**3/(kv*z); eta = (nu_a**3/eps)**.25; S0 = us/(kv*z); Cs = 0.17
kc = np.pi/Dz; ksgs = 1.5*C*eps**(2/3)*kc**(-2/3); Sdel = np.sqrt(2*0.75*C*eps**(2/3)*kc**(4/3)); TKE = 5*us**2
print('C eps=%.4g eta=%.3g Delta/eta=%.3g S0=%.4g nuT(mean shear)=%.4g ratio nuT/nu=%.3g; dissipation share of mean shear %.3g' % (eps, eta, Dz/eta, S0, (Cs*Dz)**2*S0, (Cs*Dz)**2*S0/nu_a, (Cs*Dz)**2*S0**3/eps))
print('C ksgs=%.4g TKE=%.4g frac=%.3f ; |S|_Delta=%.4g nuT=%.4g ratio=%.3g dissip=%.4g (eps=%.4g)' % (ksgs, TKE, ksgs/TKE, Sdel, (Cs*Dz)**2*Sdel, (Cs*Dz)**2*Sdel/nu_a, (Cs*Dz)**2*Sdel**3, eps))
print('C cells 3km x 3km x 1km at 10 m:', 300*300*100, ' dt CFL 0.5, umax 10 m/s:', 0.5*Dz/10)
# ---------- D Cs vs Delta/eta
nu_ = 1.5e-5; eps_nom = 0.5; Lint = 0.3; beta = 5.2; ceta = 0.40; cL = 6.78
for LoE in (300, 1000, 10000):
    eta = Lint/LoE; epsn = nu_**3/eta**4
    kap = np.logspace(np.log10(0.02/Lint), np.log10(40/eta), 20000)
    Ek = C*epsn**(2/3)*kap**(-5/3)*(kap*Lint/np.sqrt((kap*Lint)**2+cL))**(11/3)*np.exp(-beta*(((kap*eta)**4+ceta**4)**0.25-ceta))
    et = 2*nu_*np.trapezoid(kap**2*Ek, kap)
    Ds_ = np.logspace(np.log10(2*eta), np.log10(Lint*1.0), 40); Cs_ = []; fv = []
    cum = np.concatenate([[0], np.cumsum(0.5*(kap[1:]**2*Ek[1:]+kap[:-1]**2*Ek[:-1])*np.diff(kap))])
    for D in Ds_:
        kc = np.pi/D; I = np.interp(kc, kap, cum); Pi = et-2*nu_*I
        Cs_.append(np.sqrt(max(Pi, 0)/(D**2*(2*I)**1.5)) if I > 0 else np.nan); fv.append(2*nu_*I/et)
    if LoE == 1000:
        res_ = (Ds_/eta, np.array(Cs_), np.array(fv)); 
        for q in (3, 6, 12, 30, 100, 300): i = np.argmin(abs(Ds_/eta-q)); print('D L/eta=1000 Delta/eta=%.1f Cs=%.4f visc share of eps resolved=%.4f' % (Ds_[i]/eta, Cs_[i], fv[i]))
    print('D L/eta=%d eps_model/eps_nominal=%.3f; Cs at Delta=L/10: %.4f ; Cs at Delta=20 eta: %.4f' % (LoE, et/epsn, np.interp(np.log(Lint/10), np.log(Ds_), Cs_), np.interp(np.log(20*eta), np.log(Ds_), Cs_)))
    if LoE != 1000: pass
    globals().setdefault('allc', {})[LoE] = (Ds_/eta, np.array(Cs_))
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for (LoE, (dd, cc)), c, ls in zip(allc.items(), 'krb', ['--', '-', '-.']): ax.semilogx(dd, cc, color=c, ls=ls, label=r'$L/\eta=%d$' % LoE)
ax.axhline(np.pi**-1*(1.5*C)**-0.75, color='g', ls=':', label=r'Lilly $0.173$'); ax.set_xlabel(r'filter width $\Delta/\eta$'); ax.set_ylabel(r'required $C_s$'); ax.legend(fontsize=8, loc='lower right'); ax.set_ylim(0, 0.25)
fig.tight_layout(); fs.save(fig, 'ch14_more6_cs', params=dict(C=C))
# ---------- E resolved/modelled picture + cost table
eta = 2.87e-4; epsn = 0.5
kap = np.logspace(0, np.log10(3/eta), 800); Lint = 0.3
Ek = C*epsn**(2/3)*kap**(-5/3)*(kap*Lint/np.sqrt((kap*Lint)**2+cL))**(11/3)*np.exp(-beta*(((kap*eta)**4+ceta**4)**0.25-ceta))
fig, ax = plt.subplots(figsize=(5.2, 3.4)); ax.loglog(kap, Ek, 'k')
kc = np.pi/(Lint/10); kd = 1.5/eta
ax.axvline(2*np.pi/Lint*0.5, color='r', ls='--'); ax.axvline(kc, color='b', ls='-.'); ax.axvline(kd, color='g', ls=':')
ax.text(11.5, Ek.min()*8e2, 'RANS: all\nmodelled', fontsize=8, color='r'); ax.text(kc*1.5, Ek.max()/30, 'LES cut-off', fontsize=8, color='b'); ax.text(kd*1.15, Ek.max()/3000, 'DNS\ncut-off', fontsize=8, color='g')
ax.set_xlabel(r'wavenumber $\kappa$ (m$^{-1}$)'); ax.set_ylabel(r'$E(\kappa)$ (m$^3$s$^{-2}$)'); ax.set_ylim(Ek.min()*5, Ek.max()*3)
fig.tight_layout(); fs.save(fig, 'ch14_more6_resolved', params=dict(L=Lint, eta=eta))
for R in (1e4, 1e6, 1e7):
    Nd = 10*R**.75*1.5/np.pi; Nl = (10*20)**3; stepsd = 6*Nd; stepsl = 60*20
    print('E ReL=%.0e DNS points=%.3g steps=%.3g work=%.3g | LES(Delta=L/10) points=%.3g steps=%d work=%.3g | ratio=%.3g' % (R, Nd**3, stepsd, 3000*Nd**3*stepsd, Nl, stepsl, 3000*Nl*stepsl, Nd**3*stepsd/(Nl*stepsl)))
# resolved TKE fraction of model spectrum at Delta=L/10 and L/50
Eall = np.trapezoid(Ek, kap)
for q in (5, 10, 50): kk_ = np.pi/(Lint/q); m_ = kap <= kk_; print('E Delta=L/%d resolved energy fraction=%.3f' % (q, np.trapezoid(Ek[m_], kap[m_])/Eall))
print('total', time.time()-t0)
