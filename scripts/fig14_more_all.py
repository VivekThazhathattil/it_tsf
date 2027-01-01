"""Extra figures for chapter 14 (FAQ round): commutation error, gradient model a-priori, dynamic-procedure ratio statistics, filter width for anisotropic cells, Galilean invariance of L/C/R."""
from figstyle import *
rng = np.random.default_rng(1414)
def synth(N, kmax, slope=-5/3, k0=2, seed=None):
    r = np.random.default_rng(seed); k = np.fft.rfftfreq(N, 1/N); A = np.zeros(len(k))
    m = (k >= k0) & (k <= kmax); A[m] = np.sqrt(k[m]**slope)   # |u_hat|^2 ~ E(k)
    ph = np.exp(2j*np.pi*r.random(len(k))); uh = A*ph*N/2
    u = np.fft.irfft(uh, N); return u/u.std()
def gfilt(u, delta):                                  # Gaussian filter with variance sigma^2=delta^2/12, periodic, on 2pi domain
    N = len(u); k = np.fft.rfftfreq(N, 1/N); return np.fft.irfft(np.exp(-k**2*delta**2/24)*np.fft.rfft(u), N)
# (a) commutation error with variable filter width
N = 4096; x = np.linspace(0, 2*np.pi, N, endpoint=False); dx = x[1]-x[0]
u = np.sin(2*x)+0.4*np.sin(5*x+1)
def sig(x, s0): return s0*(1+0.5*np.sin(x))
def filt_var(f, s0):
    s = sig(x, s0); out = np.zeros(N)
    for i in range(N):
        d = (x[i]-x+np.pi) % (2*np.pi)-np.pi; g = np.exp(-d**2/(2*s[i]**2))/(np.sqrt(2*np.pi)*s[i]); out[i] = np.sum(g*f)*dx
    return out
ux = 2*np.cos(2*x)+2*np.cos(5*x+1)
res = {}
for s0 in (0.05, 0.1, 0.2):
    ub = filt_var(u, s0); dub = np.gradient(ub, dx); dub[0] = (ub[1]-ub[-1])/(2*dx); dub[-1] = (ub[0]-ub[-2])/(2*dx)
    err = dub-filt_var(ux, s0); s = sig(x, s0); sp = s0*0.5*np.cos(x)
    uxx = -4*np.sin(2*x)-10*np.sin(5*x+1); pred = s*sp*filt_var(uxx, s0)   # sigma sigma' * filtered u_xx
    res[s0] = (err, pred); print('s0', s0, 'max err', np.abs(err).max(), 'max pred', np.abs(pred).max(), 'rms diff', np.sqrt(np.mean((err-pred)**2)))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
err, pred = res[0.2]; ax[0].plot(x, err, 'k', label=r'numerical'); ax[0].plot(x, pred, 'r--', label=r"$\sigma\sigma^{\prime}\,\overline{u_{xx}}$")
ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel('commutation error'); ax[0].set_xlim(0, 2*np.pi); ax[0].set_ylim(-0.17, 0.27); ax[0].legend(fontsize=7, loc='upper left')
s0s = np.array(list(res)); mx = [np.abs(res[s][0]).max() for s in s0s]
ax[1].loglog(s0s, mx, 'ko-', label='max error'); ax[1].loglog(s0s, np.array(mx)[0]*(s0s/s0s[0])**2, 'r--', label=r'$\propto\sigma_0^2$'); ax[1].set_xlabel(r'$\sigma_0$ (mean filter std. dev.)'); ax[1].set_ylabel('max |error|'); ax[1].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch14_more_commute', params=dict(sigma='s0(1+0.5 sin x)', u='sin2x+0.4 sin(5x+1)'))
# (b) gradient model a priori
N = 2**15; u = synth(N, N//8, seed=7); L2 = 2*np.pi; kk = np.fft.rfftfreq(N, 1/N)
D = np.fft.irfft(1j*kk*np.fft.rfft(u), N)
deltas = np.array([0.02, 0.04, 0.08, 0.16, 0.32, 0.64]); cc = []; rm = []
for d in deltas:
    ub = gfilt(u, d); tau = gfilt(u*u, d)-ub**2; ubx = np.fft.irfft(1j*kk*np.fft.rfft(ub), N); tg = d**2/12*ubx**2
    cc.append(np.corrcoef(tau, tg)[0, 1]); rm.append(tg.mean()/tau.mean())
    if d == 0.16: sc = (tau[::40], tg[::40]); xs = np.linspace(0, L2, N, endpoint=False); seg = slice(0, 3000); tau_s, tg_s = tau[seg], tg[seg]
print('corr', np.round(cc, 3), 'mean ratio', np.round(rm, 3), 'kmax', N//8, 'u rms', u.std())
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.5))
ax[0].plot(xs[seg], tau_s, 'k', label=r'exact $\tau$'); ax[0].plot(xs[seg], tg_s, 'r--', label=r'gradient model'); ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel(r'$\tau$'); ax[0].legend(fontsize=6)
ax[1].loglog(sc[0], sc[1], 'k.', ms=2); ax[1].plot([1e-6, 1], [1e-6, 1], 'r--'); ax[1].set_xlabel(r'exact $\tau$'); ax[1].set_ylabel(r'$\tau^{\rm grad}$'); ax[1].set_xlim(1e-6, 1); ax[1].set_ylim(1e-6, 1)
ax[2].semilogx(deltas, cc, 'ko-', label='correlation'); ax[2].semilogx(deltas, rm, 'rs--', label=r'$\langle\tau^{\rm grad}\rangle/\langle\tau\rangle$'); ax[2].set_xlabel(r'$\Delta$'); ax[2].set_ylabel('measure of agreement'); ax[2].legend(fontsize=7); ax[2].set_ylim(0, 1.1)
fig.tight_layout(); save(fig, 'ch14_more_gradmodel', params=dict(N=N, spectrum='k^-5/3 random phases, kmax=N/8', model='sigma^2=Delta^2/12'))
# (c) dynamic procedure: local vs averaged
C0, s, Np = 0.04, 0.1, 400000; M = rng.standard_normal(Np); Lf = C0*M+s*rng.standard_normal(Np); loc = Lf/M
blk = 64; Mb = M.reshape(-1, blk); Lb = Lf.reshape(-1, blk); avg = (Lb*Mb).sum(1)/(Mb*Mb).sum(1)
print('neg frac local', np.mean(loc < 0), 'theory', 0.5-np.arctan(C0/s)/np.pi, 'neg avg', np.mean(avg < 0), 'avg std', avg.std(), 'theory s/sqrt(blk)', s/np.sqrt(blk), '|local|>1 frac', np.mean(np.abs(loc) > 1))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7)); bins = np.linspace(-0.4, 0.4, 121)
ax[0].hist(loc, bins=bins, density=True, color='0.7', label='pointwise $L/M$'); ax[0].hist(avg, bins=bins, density=True, histtype='step', color='r', label=r'average of 64 points'); ax[0].axvline(C0, color='k', ls=':')
ax[0].set_xlabel(r'estimate of $C_s^2$'); ax[0].set_ylabel('PDF'); ax[0].legend(fontsize=7)
nn = np.arange(1, 13); ns = 2**nn; st = [np.std((Lf[:len(Lf)//n*n].reshape(-1, n)*M[:len(Lf)//n*n].reshape(-1, n)).sum(1)/(M[:len(Lf)//n*n].reshape(-1, n)**2).sum(1)) for n in ns]
ax[1].loglog(ns, st, 'ko', ms=4, label='simulation'); ax[1].loglog(ns, s/np.sqrt(ns), 'r--', label=r'$\propto n^{-1/2}$'); ax[1].set_xlabel(r'number $n$ of points averaged'); ax[1].set_ylabel(r'rms scatter of estimate'); ax[1].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch14_more_dynavg', params=dict(C0=C0, noise=s, model='L=C0*M+noise, M gaussian'))
# (d) filter width for anisotropic cells
a = np.logspace(0, np.log10(100), 100); dv = a**(2/3); dm = a; dr = np.sqrt((2*a**2+1)/3); dmin = np.ones_like(a)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7))
for y, c, ls, lab in [(dmin/dv, 'b', ':', r'$\min$'), (dr/dv, 'r', '--', 'rms'), (dm/dv, 'm', '-.', r'$\max$')]: ax[0].loglog(a, y, c, ls=ls, label=lab)
ax[0].axhline(1, color='k'); ax[0].set_xlabel(r'aspect ratio $a=\Delta x/\Delta y=\Delta z/\Delta y$'); ax[0].set_ylabel(r'$\Delta_{\rm def}/\Delta_{\rm vol}$'); ax[0].legend(fontsize=7, loc='lower left')
ax[1].loglog(a, (dm/dv)**2, 'm-.', label=r'$\max$'); ax[1].loglog(a, (dr/dv)**2, 'r--', label='rms'); ax[1].loglog(a, (dmin/dv)**2, 'b:', label=r'$\min$'); ax[1].axhline(1, color='k')
ax[1].set_xlabel(r'aspect ratio $a$'); ax[1].set_ylabel(r'$\nu_T/\nu_{T,\rm vol}$'); ax[1].legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch14_more_delta', params=dict(cell='dx=dz=a*dy'))
print('a=10:', dm[np.argmin(abs(a-10))]/dv[np.argmin(abs(a-10))], dr[np.argmin(abs(a-10))]/dv[np.argmin(abs(a-10))], 1/dv[np.argmin(abs(a-10))])
# (e) Galilean invariance of L, C, R
N = 4096; u = synth(N, 600, seed=11); xs = np.linspace(0, 2*np.pi, N, endpoint=False); d = 0.15
def LCR(u, d):
    ub = gfilt(u, d); up = u-ub; Lt = gfilt(ub*ub, d)-ub*ub; Ct = 2*gfilt(ub*up, d); Rt = gfilt(up*up, d); return ub, Lt, Ct, Rt
ub, L0, C0_, R0 = LCR(u, d); tau0 = gfilt(u*u, d)-ub**2
U = 3.0; ub1, L1, C1_, R1 = LCR(u+U, d); tau1 = gfilt((u+U)**2, d)-ub1**2
ubb = gfilt(ub, d); print('tau check', np.abs(tau0-(L0+C0_+R0)).max(), 'tau shift', np.abs(tau1-tau0).max(), 'L shift max', np.abs(L1-L0).max(), 'pred 2U(ubb-ub)', np.abs(L1-L0-2*U*(ubb-ub)).max(), 'C pred', np.abs(C1_-C0_+2*U*(ubb-ub)).max(), 'rms L, C, R, tau', [v.std() for v in (L0, C0_, R0, tau0)], 'rms dL', (L1-L0).std())
seg = slice(0, 500)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7))
for y, c, ls, lab in [(tau0, 'k', '-', r'$\tau$'), (L0, 'r', '--', r'$L$'), (C0_, 'b', '-.', r'$C$'), (R0, 'g', ':', r'$R$')]: ax[0].plot(xs[seg], y[seg], c, ls=ls, label=lab)
ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel('stress components ($U=0$)'); ax[0].legend(fontsize=7, ncol=2)
for y, c, ls, lab in [(tau1, 'k', '-', r'$\tau$ ($U=3$)'), (L1, 'r', '--', r'$L$ ($U=3$)'), (C1_, 'b', '-.', r'$C$ ($U=3$)')]: ax[1].plot(xs[seg], y[seg], c, ls=ls, label=lab)
ax[1].set_xlabel(r'$x$'); ax[1].set_ylabel('stress components ($U=3$)'); ax[1].legend(fontsize=7, ncol=2)
fig.tight_layout(); save(fig, 'ch14_more_galilean', params=dict(Delta=d, U=U, field='synthetic k^-5/3 random phase'))
