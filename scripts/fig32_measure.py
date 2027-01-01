"""ch32 measurement figures: hot-wire (King, frequency, spatial), aliasing, convergence, Welch, PIV."""
import numpy as np, figstyle as fs
from figstyle import plt, C, LS
rng = np.random.default_rng(32)
# ---------- King's law ----------
A, B, n = 1.2, 1.0, 0.45
U = np.linspace(0.5, 30, 300); E = np.sqrt(A + B*U**n)
Uc = np.array([1, 2, 4, 7, 10, 15, 20, 25, 30.]); Ec = np.sqrt(A + B*Uc**n) + 1e-3*rng.standard_normal(Uc.size)
p = np.polyfit(np.log(np.maximum(Ec**2 - A, 1e-9)), np.log(Uc), 1)
dEdU = B*n*U**(n-1)/(2*E); dU_rel = 1e-3/dEdU/U
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(U, E, 'k-', label="King's law $E^2=A+BU^{0.45}$"); ax[0].plot(Uc, Ec, 'ro', mfc='none', label='calibration points')
ax[0].set_xlabel('$U$ (m/s)'); ax[0].set_ylabel('bridge voltage $E$ (V)'); ax[0].legend()
ax[1].semilogy(U, 100*dU_rel, 'b--'); ax[1].set_xlabel('$U$ (m/s)'); ax[1].set_ylabel(r'$100\,\delta U/U$ for $\delta E=1$ mV')
fs.save(fig, 'ch32_king', params=dict(A=A, B=B, n=n))
print('king dU/U at U=1,10,30 (%):', [round(100*np.interp(u, U, dU_rel), 3) for u in (1, 10, 30)])
# ---------- hot-wire frequency response ----------
f = np.logspace(0, 5, 400); M = 1e-3
H1 = 1/np.sqrt(1 + (2*np.pi*f*M)**2); G = 100; Me = M/(1+G); H2 = 1/np.sqrt(1 + (2*np.pi*f*Me)**2)
fig, ax = plt.subplots(figsize=(5.2, 3.2))
ax.loglog(f, H1, 'k-', label=r'constant current, $M=1$ ms'); ax.loglog(f, H2, 'r--', label=r'constant temperature, $M/(1+G)$, $G=100$')
ax.axvline(7.96e3, color='b', ls=':'); ax.text(8.6e3, 0.03, r'$f_\eta=U/2\pi\eta$', color='b', rotation=90, va='bottom')
ax.set_ylim(1e-2, 1.5); ax.set_xlabel('$f$ (Hz)'); ax.set_ylabel('amplitude response $|H|$'); ax.legend(loc='lower left')
fs.save(fig, 'ch32_hw_freq', params=dict(M=M, G=G))
print('fc CCA', 1/(2*np.pi*M), 'fc CTA', 1/(2*np.pi*Me), 'f_eta', 10/(2*np.pi*2e-4))
# ---------- hot-wire spatial attenuation (isotropic Pope model, transverse 1-D spectrum) ----------
eta = 1.0; L = 1000.0; k = np.logspace(-4, 0.4, 6000)
def Emod(kk):
    fL = (kk*L/np.sqrt((kk*L)**2 + 6.78))**(5/3 + 2); fe = np.exp(-5.2*(((kk*eta)**4 + 0.4**4)**0.25 - 0.4))
    return 1.5*kk**(-5/3)*fL*fe
Ek = Emod(k); E11 = np.array([np.trapezoid(Ek[k >= k1]/k[k >= k1]*(1 - k1**2/k[k >= k1]**2), k[k >= k1]) for k1 in k])
Et = 0.5*(E11 - k*np.gradient(E11, k))
res = {}
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].loglog(k, k**2*Et/np.trapezoid(k**2*Et, k)*np.max(k), 'k-', label='true')
for l, c, ls in [(2, 'r', '--'), (5, 'b', '-.'), (10, 'm', ':')]:
    T = np.sinc(k*l/2/np.pi)**2   # sin(kl/2)/(kl/2) squared
    ax[0].loglog(k, k**2*Et*T/np.trapezoid(k**2*Et, k)*np.max(k), c=c, ls=ls, label=f'$l/\\eta={l}$')
    res[l] = (np.trapezoid(Et*T, k)/np.trapezoid(Et, k), np.trapezoid(k**2*Et*T, k)/np.trapezoid(k**2*Et, k))
ax[0].set_xlim(1e-2, 2); ax[0].set_ylim(1e-6, 3); ax[0].set_xlabel(r'$k\eta$'); ax[0].set_ylabel(r'dissipation spectrum $k^2E_t$ (arb.)'); ax[0].legend()
ll = np.linspace(0.2, 20, 80); rv = []; rd = []
for l in ll:
    T = np.sinc(k*l/2/np.pi)**2; rv.append(np.trapezoid(Et*T, k)/np.trapezoid(Et, k)); rd.append(np.trapezoid(k**2*Et*T, k)/np.trapezoid(k**2*Et, k))
ax[1].plot(ll, rv, 'k-', label='velocity variance'); ax[1].plot(ll, rd, 'r--', label='dissipation')
ax[1].set_xlabel(r'wire length $l/\eta$'); ax[1].set_ylabel('measured / true'); ax[1].legend(); ax[1].set_ylim(0, 1.02)
fs.save(fig, 'ch32_hw_spatial', params=dict(L_over_eta=L, model='Pope model spectrum, transverse 1-D, sinc^2 wire filter'))
print('spatial (var,diss):', {k_: tuple(round(x, 3) for x in v) for k_, v in res.items()})
# ---------- aliasing ----------
fsamp = 10.0; t = np.linspace(0, 2, 2000); ts = np.arange(0, 2, 1/fsamp)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].plot(t, np.sin(2*np.pi*9*t), 'k-', lw=0.8, label='9 Hz signal'); ax[0].plot(ts, np.sin(2*np.pi*9*ts), 'ro', label='samples at 10 Hz')
ax[0].plot(t, -np.sin(2*np.pi*1*t), 'b--', label='1 Hz alias'); ax[0].set_xlabel('$t$ (s)'); ax[0].set_ylabel('signal'); ax[0].legend(loc='lower right', fontsize=7)
ft = np.linspace(0, 30, 600); fa = np.abs(ft - fsamp*np.round(ft/fsamp))
ax[1].plot(ft, fa, 'k-'); ax[1].plot([9], [1], 'ro'); ax[1].set_xlabel('true frequency (Hz)'); ax[1].set_ylabel('apparent frequency (Hz)'); ax[1].axhline(5, color='b', ls=':')
fs.save(fig, 'ch32_alias_time', params=dict(fs=fsamp))
# ---------- convergence of statistics ----------
TI = 1.0; dt = 0.05; rho = np.exp(-dt/TI); Tn = np.array([5, 10, 20, 50, 100, 200, 500])*TI; nreal = 400
sm, sv = [], []
for Tt in Tn:
    N = int(Tt/dt); x = np.empty((nreal, N)); x[:, 0] = rng.standard_normal(nreal)
    w = rng.standard_normal((nreal, N))*np.sqrt(1 - rho**2)
    for i in range(1, N): x[:, i] = rho*x[:, i-1] + w[:, i]
    sm.append(x.mean(1).std()); sv.append((x**2).mean(1).std()/1.0)
sm, sv = np.array(sm), np.array(sv)
fig, ax = plt.subplots(figsize=(5.2, 3.2))
ax.loglog(Tn/TI, np.sqrt(2*TI/Tn), 'k-', label=r'theory $\sqrt{2T_I/T}$'); ax.loglog(Tn/TI, sm, 'ro', mfc='none', label='simulated: mean of $u$')
ax.loglog(Tn/TI, sv, 'bs', mfc='none', label='simulated: mean of $u^2$')
ax.set_xlabel('$T/T_I$'); ax.set_ylabel('relative standard error'); ax.legend()
fs.save(fig, 'ch32_converge', params=dict(nreal=nreal, TI=TI))
print('conv mean', sm, 'theory', np.sqrt(2*TI/Tn)); print('conv var', sv)
# ---------- Welch ----------
fsw = 1000.0; N = 2**18; TIw = 0.01; rhow = np.exp(-1/(fsw*TIw)); x = np.empty(N); x[0] = 0; w = rng.standard_normal(N)*np.sqrt(1 - rhow**2)
for i in range(1, N): x[i] = rhow*x[i-1] + w[i]
from scipy.signal import welch
fr, Pr = welch(x[:4096], fs=fsw, window='boxcar', nperseg=4096, detrend=False)
fw, Pw = welch(x, fs=fsw, window='hann', nperseg=4096, noverlap=2048)
Sx = 4*TIw/(1 + (2*np.pi*fw*TIw)**2)
fig, ax = plt.subplots(figsize=(5.2, 3.2))
ax.loglog(fr[1:], Pr[1:], c='0.65', lw=0.6, label='raw periodogram (1 record)'); ax.loglog(fw[1:], Pw[1:], 'r-', label='Welch, Hann, 50% overlap')
ax.loglog(fw[1:], Sx[1:], 'k--', label='exact Lorentzian'); ax.set_xlabel('$f$ (Hz)'); ax.set_ylabel(r'$S_{uu}$ (m$^2$/s$^2$/Hz)'); ax.legend(loc='lower left'); ax.set_ylim(1e-9, 1e-1)
fs.save(fig, 'ch32_welch', params=dict(N=N, nperseg=4096))
print('welch ratio mean in 10-100 Hz', np.mean(Pw[(fw > 10) & (fw < 100)]/Sx[(fw > 10) & (fw < 100)]))
# ---------- PIV ----------
def image(pos, S=32, d=2.5):
    y, x = np.mgrid[0:S, 0:S]; im = np.zeros((S, S))
    for px, py in pos: im += np.exp(-8*((x - px)**2 + (y - py)**2)/d**2)
    return im
def piv(NI, S=32, sh=(3.4, -1.7)):
    pos = rng.uniform(-6, S+6, (int(NI*(S+12)**2/S**2), 2))
    a = image(pos, S); b = image(pos + np.array(sh), S)
    a -= a.mean(); b -= b.mean(); Fa = np.fft.fft2(a, (2*S, 2*S)); Fb = np.fft.fft2(b, (2*S, 2*S))
    R = np.fft.fftshift(np.real(np.fft.ifft2(np.conj(Fa)*Fb))); c = np.unravel_index(np.argmax(R), R.shape)
    def g(m, z, p):
        l, c0, r = np.log(max(R[z] if False else m[0], 1e-12)), np.log(max(m[1], 1e-12)), np.log(max(m[2], 1e-12)); return p + (l - r)/(2*(l + r - 2*c0))
    iy, ix = c
    if 1 <= iy < 2*S-1 and 1 <= ix < 2*S-1 and min(R[iy, ix], R[iy, ix-1], R[iy, ix+1], R[iy-1, ix], R[iy+1, ix]) > 0:
        dx = g((R[iy, ix-1], R[iy, ix], R[iy, ix+1]), 0, ix) - S; dy = g((R[iy-1, ix], R[iy, ix], R[iy+1, ix]), 0, iy) - S
    else: dx, dy = ix - S, iy - S
    return R, dx, dy
R, dx, dy = piv(10); print('piv single', dx, dy)
NIs = [1, 2, 4, 6, 10, 15, 25]; rms = []; fail = []
for NI in NIs:
    e = []
    for _ in range(300):
        _, dx_, dy_ = piv(NI); e.append((dx_ - 3.4, dy_ + 1.7))
    e = np.array(e); bad = np.hypot(e[:, 0], e[:, 1]) > 1; fail.append(bad.mean()); rms.append(np.sqrt(np.mean(e[~bad]**2)) if (~bad).any() else np.nan)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
S = 32; ex = (-S, S-1, -S, S-1)
cs = ax[0].contour(np.arange(-S, S), np.arange(-S, S), R, 10, colors='k', linewidths=0.6)
ax[0].plot([3.4], [-1.7], 'r+', ms=10); ax[0].set_xlim(-12, 12); ax[0].set_ylim(-12, 12); ax[0].set_xlabel('shift $\\Delta x$ (px)'); ax[0].set_ylabel('shift $\\Delta y$ (px)')
ax[1].semilogy(NIs, rms, 'ko-', label='rms error (valid vectors) (px)'); ax[1].semilogy(NIs, fail, 'rs--', label='fraction of outliers'); ax[1].set_xlabel('particle images per window $N_I$'); ax[1].legend(fontsize=7)
fs.save(fig, 'ch32_piv', params=dict(window=32, d=2.5, shift=(3.4, -1.7), trials=300))
print('piv', list(zip(NIs, np.round(rms, 3), np.round(fail, 3))))
