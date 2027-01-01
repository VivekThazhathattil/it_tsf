"""ch32 more: noise floor in a measured spectrum and estimating the dissipation rate from a synthetic probe signal."""
from figstyle import *
from fig32_more_model import *
from scipy.signal import welch
rng = np.random.default_rng(4)
eps0, nu, L, U, fs = 1.0, 1.5e-5, 0.1, 5.0, 20000.0; eta = (nu**3/eps0)**0.25
kN = 2*np.pi*(fs/2)/U; print('eta mm', eta*1e3, 'k_Ny*eta', kN*eta)
T = 120.0; N = int(T*fs); f = np.fft.rfftfreq(N, 1/fs); k = 2*np.pi*f/U
kk = np.geomspace(0.5, kN, 500); Ek11 = E11(kk, eps0, nu, L); E1 = np.interp(np.maximum(k, kk[0]), kk, Ek11)   # one-sided E11(k1)
Ef = E1*2*np.pi/U   # one-sided frequency spectrum [m^2/s^2/Hz]
df = f[1]-f[0]; ph = rng.uniform(0, 2*np.pi, f.size)
# direct: u(t) = sum_j sqrt(2 Ef_j df) cos(2 pi f_j t + phi_j)
c = np.sqrt(Ef*df)*np.exp(1j*ph)*N/np.sqrt(2); c[0] = 0; u = np.fft.irfft(c, N)
print('var of synthetic u', u.var(), 'target', trapezoid(Ek11, kk))
sn = 0.01; un = u+sn*rng.standard_normal(N)
fw, Pw = welch(un, fs, nperseg=2**15); kw = 2*np.pi*fw/U; E_meas = Pw*U/(2*np.pi)
_, P0 = welch(u, fs, nperseg=2**15); E_clean = P0*U/(2*np.pi)
floor = E_meas[kw > 0.85*kN].mean(); print('estimated floor', floor, 'true', sn**2/kN)
def eps_int(E, kmax=kN): m = (kw <= kmax)&(kw > 0); return 15*nu*trapezoid(kw[m]**2*E[m], kw[m])
epstrue = 15*nu*trapezoid(np.geomspace(0.5, kN, 4000)**2*np.interp(np.geomspace(0.5, kN, 4000), kk, Ek11), np.geomspace(0.5, kN, 4000)); print('eps_true (model integral up to Nyquist)', epstrue)
res = {'clean': eps_int(E_clean), 'noisy, naive': eps_int(E_meas), 'noisy, floor subtracted': eps_int(np.maximum(E_meas-floor, 0)*0+E_meas-floor)}
# cutoff method: integrate noisy spectrum only up to k_c where signal ~ noise floor
Es = E_meas-floor; ic = np.where((Es < 2*floor) & (kw > 1000))[0][0]; kc = kw[ic]; print('cutoff k_c', kc, 'k_c eta', kc*eta); res['noisy, cut at floor'] = eps_int(E_meas-floor, kc)
# inertial-range fit: compensated spectrum
C1 = 18/55*1.5; m = (kw > 100) & (kw < 400); comp = E_meas[m]*kw[m]**(5/3)/C1; res['inertial fit (100<k<400)'] = np.median(comp)**1.5
for key, v in res.items(): print('%-28s eps=%.3f  ratio %.3f' % (key, v, v/epstrue))
print('E_clean at k eta=1', np.interp(1/eta, kw, E_clean), 'floor', sn**2/kN)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.1))
ax[0].loglog(kw[1:]*eta, E_meas[1:]*kw[1:]**(5/3)/eps0**(2/3), 'r-', lw=0.8, label=r'measured (noise $\sigma_n=%.0f$ mm/s)' % (sn*1e3))
ax[0].loglog(kw[1:]*eta, E_clean[1:]*kw[1:]**(5/3)/eps0**(2/3), 'k--', label='noise-free'); ax[0].loglog(kw[1:]*eta, (floor*kw[1:]**(5/3)/eps0**(2/3)), 'b:', label='white-noise floor (estimated)')
ax[0].axhline(C1, color='g', ls='-.', lw=0.8); ax[0].text(0.0012, C1*1.15, r'$C_1=0.49$', color='g', fontsize=8)
ax[0].set_xlabel(r'$k_1\eta$'); ax[0].set_ylabel(r'compensated $E_{11}k_1^{5/3}/\varepsilon^{2/3}$'); ax[0].legend(fontsize=7, loc='lower left'); ax[0].set_ylim(1e-4, 3)
ax[1].loglog(kw[1:]*eta, (kw[1:]**2*E_clean[1:])*15*nu/eps0*kw[1:], 'k--', label='noise-free'); ax[1].loglog(kw[1:]*eta, (kw[1:]**2*E_meas[1:])*15*nu/eps0*kw[1:], 'r-', lw=0.8, label='measured')
ax[1].loglog(kw[1:]*eta, (kw[1:]**2*(E_meas[1:]-floor).clip(1e-30))*15*nu/eps0*kw[1:], 'b-.', lw=0.8, label='floor subtracted')
ax[1].set_xlabel(r'$k_1\eta$'); ax[1].set_ylabel(r'premultiplied $15\nu k_1^3E_{11}/\varepsilon$'); ax[1].set_ylim(1e-3, 3); ax[1].legend(fontsize=8, loc='lower left')
fig.tight_layout(); save(fig, 'ch32_more_spectra', params=dict(eps=eps0, nu=nu, L=L, U=U, fs=fs, sigma_n=sn, T=T, seed=4, spectrum='Pope model (quoted constants)'))
