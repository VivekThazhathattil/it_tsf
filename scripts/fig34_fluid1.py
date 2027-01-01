"""ch34 section 6a: PINN for steady Burgers, Fourier neural operator ingredients, super-resolution by regression."""
import numpy as np, time, figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from fig34_common import MLP, burgers
LS = fs.LS; rng = np.random.default_rng(7)
# ---- PINN: nu u'' = u u', u(-1)=-tanh(-1/(2nu))... exact u=-tanh(x/(2nu))
def unpack(th, H): return th[:H], th[H:2*H], th[2*H:3*H], th[3*H]
def net(th, x, H):
    c, a, b, d = unpack(th, H); t = np.tanh(np.outer(x, a)+b); return t@c+d, (1-t**2)*a@c if False else ((1-t**2)*a)@c, ((-2*t*(1-t**2))*a**2)@c
def solve_pinn(nu, H=20, nc=200, seed=0):
    r = np.random.default_rng(seed); xc = np.linspace(-1, 1, nc); ub = np.tanh(1/(2*nu))
    def res(th):
        u, ux, uxx = net(th, xc, H); ub_, _, _ = net(th, np.array([-1.0, 1.0]), H)
        return np.r_[(u*ux-nu*uxx)*(nu), 10*(ub_[0]-ub), 10*(ub_[1]+ub)]   # residual scaled by nu to be O(1) at shock; BC weight 10
    th0 = np.r_[r.normal(size=H)*0.5, r.normal(size=H)*2, r.normal(size=H)*1.0, 0.0]
    sol = least_squares(res, th0, method='lm', max_nfev=4000); xe = np.linspace(-1, 1, 2001); ue = net(sol.x, xe, H)[0]; ex = -np.tanh(xe/(2*nu))
    return np.linalg.norm(ue-ex)/np.linalg.norm(ex), sol.cost, xe, ue, ex
t0 = time.time(); out = {}
for nu in [0.3, 0.1, 0.03, 0.01]:
    errs = []; best = None
    for sd in range(6):
        e, c, xe, ue, ex = solve_pinn(nu, seed=sd); errs.append(e)
        if best is None or e < best[0]: best = (e, xe, ue, ex)
    out[nu] = (errs, best); print('PINN nu', nu, 'rel L2 errors over 6 inits', np.round(errs, 4), 'time', round(time.time()-t0))
fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.1))
for i, nu in enumerate([0.3, 0.1, 0.03]):
    e, xe, ue, ex = out[nu][1]; ax[0].plot(xe, ex, color='kbr'[i], ls='-', lw=1.0, label=f'$\\nu={nu}$ exact'); ax[0].plot(xe[::60], ue[::60], color='kbr'[i], ls='none', marker='o', ms=3)
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$u$'); ax[0].legend(fontsize=7, loc='lower left')
nus = list(out); ax[1].semilogx(nus, [min(out[n][0]) for n in nus], 'k-o', ms=3, label='best of 6 initialisations'); ax[1].semilogx(nus, [np.median(out[n][0]) for n in nus], 'r--s', ms=3, label='median of 6'); ax[1].set_yscale('log')
ax[1].set_xlabel('viscosity $\\nu$ (shock width $\\sim2\\nu$)'); ax[1].set_ylabel('relative $L^2$ error of PINN'); ax[1].legend(fontsize=7, loc='lower left'); fig.tight_layout(); fs.save(fig, 'ch34_pinn')
# ---- Fourier layer: heat equation operator learned from data, resolution independence; Burgers limit
nu_h, Th, kmax = 0.05, 0.5, 7; Ntr = 32
def rand_ic(n, N, decay=2.0):
    k = np.fft.rfftfreq(N, 1/N); amp = (1+k)**(-decay)*(k < 12); z = (rng.normal(size=(n, len(k)))+1j*rng.normal(size=(n, len(k))))*amp; z[:, 0] = z[:, 0].real; return np.fft.irfft(z, N)*N/4
U0 = rand_ic(400, Ntr); kk = np.fft.rfftfreq(Ntr, 1/Ntr)
UT = np.fft.irfft(np.fft.rfft(U0)*np.exp(-nu_h*kk**2*Th), Ntr)
A, B = np.fft.rfft(U0)[:, :kmax+1], np.fft.rfft(UT)[:, :kmax+1]; Rk = (B*np.conj(A)).sum(0)/(np.abs(A)**2).sum(0); print('learned R_k vs exp(-nu k^2 T), k=0..7', np.round(Rk.real, 4), np.round(np.exp(-nu_h*np.arange(kmax+1)**2*Th), 4), 'max imag', np.abs(Rk.imag).max())
def apply_layer(u, Rk):
    N = u.shape[-1]; uh = np.fft.rfft(u); out = np.zeros_like(uh); out[..., :kmax+1] = uh[..., :kmax+1]*Rk; return np.fft.irfft(out, N)
Ns = [16, 32, 64, 128, 256, 512]; eh, eb = [], []; Rb = None
# Burgers data at N=32 for best linear Fourier layer
nu_b, Tb = 0.02, 1.0
def burg_pair(N, n, seed):
    r = np.random.default_rng(seed); k = np.fft.rfftfreq(N, 1/N); amp = np.where(k > 0, (1+k)**(-1.5), 0)*(k < 8); z = (r.normal(size=(n, len(k)))+1j*r.normal(size=(n, len(k))))*amp; u0 = np.fft.irfft(z, N)*N/2
    return u0, burgers(u0, nu_b, Tb, 1000)
b0, bT = burg_pair(64, 150, 11); A2, B2 = np.fft.rfft(b0)[:, :kmax+1], np.fft.rfft(bT)[:, :kmax+1]; Rb = (B2*np.conj(A2)).sum(0)/(np.abs(A2)**2).sum(0)
print('Burgers u0 rms', b0.std(), 'u(T) rms', bT.std())
for N in Ns:
    u0 = rand_ic(50, N); kN = np.fft.rfftfreq(N, 1/N); ut = np.fft.irfft(np.fft.rfft(u0)*np.exp(-nu_h*kN**2*Th), N); eh.append(np.linalg.norm(apply_layer(u0, Rk)-ut)/np.linalg.norm(ut))
    u0b, utb = burg_pair(N, 20, 99) if N <= 256 else (None, None)
    eb.append(np.linalg.norm(apply_layer(u0b, Rb)-utb)/np.linalg.norm(utb) if u0b is not None else np.nan)
print('heat layer error vs N', Ns, np.array(eh), 'Burgers linear-layer error', np.round(eb, 3))
fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.1)); kz = np.arange(kmax+1); ax[0].plot(kz, np.exp(-nu_h*kz**2*Th), 'k-', label='exact $\\mathrm{e}^{-\\nu k^2T}$'); ax[0].plot(kz, Rk.real, 'r--o', ms=4, label='learned $R_k$ (heat)'); ax[0].plot(kz, Rb.real, 'b-.s', ms=3, label='best $R_k$ for Burgers')
ax[0].set_xlabel('wavenumber $k$'); ax[0].set_ylabel('multiplier $R_k$'); ax[0].legend(fontsize=7)
ax[1].loglog(Ns, np.array(eh)+1e-17, 'k-o', ms=3, label='heat operator, one Fourier layer'); ax[1].loglog(Ns[:5], eb[:5], 'b-.s', ms=3, label='Burgers, one linear Fourier layer'); ax[1].set_xlabel('grid points $N$ at test time (trained at $N=32$)'); ax[1].set_ylabel('relative $L^2$ error'); ax[1].legend(fontsize=7, loc='center right'); fig.tight_layout(); fs.save(fig, 'ch34_fno')
# ---- super-resolution: regression to the mean
Nf, Kc = 256, 8; nu_s = 0.02
def snap(n, seed):
    r = np.random.default_rng(seed); k = np.fft.rfftfreq(Nf, 1/Nf); amp = np.where(k > 0, (1+k)**(-1.5), 0)*(k < 6); z = (r.normal(size=(n, len(k)))+1j*r.normal(size=(n, len(k))))*amp; u0 = np.fft.irfft(z, Nf)*Nf/2
    return burgers(u0, nu_s, 1.0, 1500)
t0 = time.time(); Utr = snap(2500, 21); Ute = snap(300, 22); print('burgers snapshots', time.time()-t0, 'rms', Utr.std())
lowc = lambda U: np.c_[np.fft.rfft(U)[:, :Kc+1].real, np.fft.rfft(U)[:, 1:Kc+1].imag]/Nf
Xtr, Xte = lowc(Utr), lowc(Ute); lowpass = lambda U: np.fft.irfft(np.where(np.arange(Nf//2+1) <= Kc, np.fft.rfft(U), 0), Nf)
interp = lowpass(Ute)   # what spectral interpolation of the coarse data gives
lam = 1e-6; Wl = np.linalg.solve(Xtr.T@Xtr+lam*np.eye(Xtr.shape[1]), Xtr.T@Utr); lin = Xte@Wl
net_ = MLP([Xtr.shape[1], 128, 128, Nf], np.random.default_rng(1)); sc = Utr.std(); Xs = Xtr/Xtr.std(); Xts = Xte/Xtr.std()
for it in range(3000):
    y = net_.fwd(Xs); net_.step(2*(y-Utr/sc)/len(Xs), lr=2e-3 if it < 2000 else 5e-4)
mlp = net_.fwd(Xts)*sc
rel = lambda P: np.linalg.norm(P-Ute)/np.linalg.norm(Ute)
print('relative L2 error: spectral interpolation', rel(interp), 'linear regression', rel(lin), 'MLP regression', rel(mlp), 'energy above Kc fraction', 1-np.sum(interp**2)/np.sum(Ute**2))
spec = lambda U: np.mean(np.abs(np.fft.rfft(U))**2, 0)[1:Nf//2]/Nf**2; kx = np.arange(1, Nf//2)
st = spec(Ute); print('energy ratio pred/true at k=10,20,40 (MLP)', [(spec(mlp)/st)[k-1] for k in (10, 20, 40)], 'error in high band k>Kc: MLP rel', np.linalg.norm((np.fft.rfft(mlp)-np.fft.rfft(Ute))[:, Kc+1:])/np.linalg.norm(np.fft.rfft(Ute)[:, Kc+1:]), 'lin', np.linalg.norm((np.fft.rfft(lin)-np.fft.rfft(Ute))[:, Kc+1:])/np.linalg.norm(np.fft.rfft(Ute)[:, Kc+1:]))
fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.2)); xg = np.linspace(0, 2*np.pi, Nf, endpoint=False); i0 = 3
ax[0].plot(xg, Ute[i0], 'k-', label='truth'); ax[0].plot(xg, interp[i0], 'r--', lw=1, label='spectral interpolation'); ax[0].plot(xg, mlp[i0], 'b-.', lw=1.2, label='learned (MLP regression)'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$u$'); ax[0].set_ylim(-0.8, 1.7); ax[0].legend(fontsize=7, loc='upper center', ncol=3)
ax[1].loglog(kx, st, 'k-', label='truth'); ax[1].loglog(kx, spec(interp), 'r--', label='interpolation'); ax[1].loglog(kx, spec(mlp), 'b-.', label='MLP regression'); ax[1].axvline(Kc+0.5, color='0.6', ls=':'); ax[1].set_xlabel('wavenumber $k$'); ax[1].set_ylabel('energy spectrum $E(k)$'); ax[1].legend(fontsize=7, loc='lower left'); ax[1].set_ylim(1e-12, 10)
fig.tight_layout(); fs.save(fig, 'ch34_sr')
