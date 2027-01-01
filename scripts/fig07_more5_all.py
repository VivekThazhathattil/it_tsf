import numpy as np, figstyle as fs
from scipy import integrate, signal
plt = fs.plt; LS = fs.LS; L2 = np.log(2)
def hb(p): p = np.clip(p, 1e-15, 1-1e-15); return -p*np.log2(p)-(1-p)*np.log2(1-p)
# ---- Q1 Bernoulli R(D) via Blahut-Arimoto
p = 0.11; px = np.array([1-p, p]); d = 1-np.eye(2)
def ba(s, it=3000):
    q = np.array([.5, .5])
    for _ in range(it):
        w = q[None]*np.exp(-s*d); W = w/w.sum(1, keepdims=True); q = px@W
    D = (px[:, None]*W*d).sum(); R = (px[:, None]*W*np.log2(W/q[None])).sum(); return D, R
pts = np.array([ba(s) for s in [2.4, 2.8, 3.2, 3.8, 4.5, 6]])
Dg = np.linspace(0, p, 300); Rg = hb(p)-hb(Dg)
for D, R in pts: print('BA', D, R, 'formula', hb(p)-hb(D))
D0 = .05; print('h(p)', hb(p), 'R(.05)', hb(p)-hb(D0), 'q', (p-D0)/(1-2*D0), 'timeshare', hb(p)*(1-D0/p))
fig, ax = plt.subplots(); ax.plot(Dg, Rg, 'k-', label='$R(D)=h_b(p)-h_b(D)$'); ax.plot([0, p], [hb(p), 0], 'r--', label='time sharing (straight line)')
ax.plot(pts[:, 0], pts[:, 1], 'bo', label='Blahut--Arimoto'); ax.set_xlabel('Hamming distortion $D$ (fraction of wrong flags)'); ax.set_ylabel('rate $R(D)$ (bit/flag)'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch07_more5_bernrd', params=dict(p=p))
# ---- Q2 noise simulation
N0 = 4.0e-21; W = 1e6; print('N0 W', N0*W, 'dBm', 10*np.log10(N0*W/1e-3))
rng = np.random.default_rng(2); fs_ = 8*W; n = 2**21; sd = np.sqrt(N0/2*fs_)
x = rng.standard_normal(n)*sd; X = np.fft.rfft(x); f = np.fft.rfftfreq(n, 1/fs_); X[f > W] = 0; x = np.fft.irfft(X, n)
print('var/(N0 W)', x.var()/(N0*W))
ff, Pxx = signal.welch(x, fs_, nperseg=4096, return_onesided=True)   # one-sided PSD
inb = (ff > 0.05*W) & (ff < 0.9*W); print('one-sided level / N0', Pxx[inb].mean()/N0, 'two-sided/(N0/2)', Pxx[inb].mean()/2/(N0/2))
def acf(y, k): y = y-y.mean(); return np.mean(y[:-k]*y[k:])/np.mean(y*y) if k else 1.0
s2 = x[::4]; s4 = x[::2]   # sampling at 2W (fs/4) and 4W (fs/2)
print('rho(1) at 2W', acf(s2, 1), 'rho(2)', acf(s2, 2), 'at 4W rho(1)', acf(s4, 1), 'theory sinc', np.sinc(0.5))
ks = np.arange(0, 7)
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.1))
axs[0].plot(ff/W, Pxx/N0, 'k-', lw=0.8, label='one-sided estimate $/N_0$'); axs[0].plot(ff/W, Pxx/2/N0, 'r--', lw=0.8, label='half of it $/N_0$ (two-sided)')
axs[0].axhline(1, color='b', ls=':'); axs[0].axhline(0.5, color='g', ls='-.'); axs[0].set_xlim(0, 2); axs[0].set_ylim(0, 1.4); axs[0].set_xlabel('frequency $f/W$'); axs[0].set_ylabel('PSD in units of $N_0$'); axs[0].legend(fontsize=8, loc='upper right')
axs[1].plot(ks, [acf(s2, k) for k in ks], 'ko', label='sampled at $2W$'); axs[1].plot(ks, [acf(s4, k) for k in ks], 'rs', label='sampled at $4W$')
kk = np.linspace(0, 6, 200); axs[1].plot(kk, np.sinc(kk/2), 'r:', lw=0.8); axs[1].set_xlabel('lag (samples)'); axs[1].set_ylabel('autocorrelation'); axs[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch07_more5_n0', params=dict(N0=N0, W=W))
# ---- Q3 AR(1) R(D)
a = 0.9; S = lambda w: (1-a*a)/(1+a*a-2*a*np.cos(w)); Smin = (1-a)/(1+a); print('Smin', Smin)
th = np.logspace(-4, 0, 400)*1.0
def RD(t):
    Dv = integrate.quad(lambda w: min(t, S(w)), 0, np.pi, limit=200)[0]/np.pi
    Rv = integrate.quad(lambda w: max(0, 0.5*np.log2(S(w)/t)), 0, np.pi, limit=200)[0]/np.pi; return Dv, Rv
tt = np.logspace(-3, np.log10(S(0)*0.999), 120); R_ = np.array([RD(t) for t in tt])
for D in [0.01, 0.05, 0.1, 0.3]:
    from scipy.optimize import brentq
    t = brentq(lambda t: RD(t)[0]-D, 1e-6, S(0)); print('D', D, 'theta', t, 'R', RD(t)[1], 'closed', 0.5*np.log2((1-a*a)/D) if D <= Smin else None, 'white', 0.5*np.log2(1/D))
fig, ax = plt.subplots(); ax.semilogx(R_[:, 0], R_[:, 1], 'k-', label='AR(1), $a=0.9$ (reverse water-filling)'); Dw = np.logspace(-3, 0, 100)
ax.semilogx(Dw, 0.5*np.log2(1/Dw), 'r--', label='white source, same variance'); Dc = np.logspace(-3, np.log10(Smin), 50); ax.semilogx(Dc, 0.5*np.log2((1-a*a)/Dc), 'bo', ms=3, label='$\\frac{1}{2}\\log_2[(1-a^2)/D]$')
ax.axvline(Smin, color='0.5', lw=0.8, ls=':'); ax.set_xlim(1e-3, 1); ax.set_ylim(0, 5); ax.set_xlabel('distortion $D$ (variance $=1$)'); ax.set_ylabel('rate $R(D)$ (bit/sample)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch07_more5_ar1rd')
# ---- Q4 elasticities
s = np.logspace(-3, 3, 300); eP = s/((1+s)*np.log(1+s)); print('elast at 10', 10/(11*np.log(11)), 1-10/(11*np.log(11)))
C = lambda W_, P_N0: W_*np.log2(1+P_N0/W_); P_N0 = 1e7; print('C', C(1e6, P_N0), 'x2P', C(1e6, 2*P_N0), 'x2W', C(2e6, P_N0), 'inf', P_N0/L2, 'ratios', C(1e6, 2*P_N0)/C(1e6, P_N0), C(2e6, P_N0)/C(1e6, P_N0), P_N0/L2/C(1e6, P_N0))
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.1)); axs[0].semilogx(s, eP, 'k-', label='$\\partial\\ln C/\\partial\\ln P$'); axs[0].semilogx(s, 1-eP, 'r--', label='$\\partial\\ln C/\\partial\\ln W$')
axs[0].set_xlabel('SNR $=P/(N_0W)$'); axs[0].set_ylabel('elasticity'); axs[0].legend(fontsize=8, loc='center right')
w = np.logspace(-2, 3, 300); axs[1].loglog(w, w*np.log2(1+1/w)*L2, 'k-'); axs[1].axhline(1, color='r', ls='--'); axs[1].plot(w, w*L2*0+np.nan)
axs[1].loglog(w, w*L2, 'b:', lw=0.8); axs[1].set_ylim(1e-2, 3); axs[1].set_xlabel('$WN_0/P$'); axs[1].set_ylabel('$C\\,N_0\\ln2/P$'); fig.tight_layout(); fs.save(fig, 'ch07_more5_elast')
