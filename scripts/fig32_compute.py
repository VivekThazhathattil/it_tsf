"""ch32 computation figures: resolution cost scaling, wall-function (Spalding) accuracy, 3/2 dealiasing demo."""
import numpy as np, figstyle as fs
from figstyle import plt
from scipy.optimize import brentq
rng = np.random.default_rng(7)
# ---------- cost scaling ----------
Re = np.logspace(5, 9, 50); r = Re/1e6
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for e, s, l in [(37/14, 'k-', r'DNS $\propto Re_L^{37/14}$'), (13/7, 'r--', r'wall-resolved LES $\propto Re_L^{13/7}$'), (1, 'b-.', r'wall-modelled LES $\propto Re_L$')]:
    ax[0].loglog(Re, r**e, s, label=l)
ax[0].set_xlabel(r'$Re_L$ (flat plate)'); ax[0].set_ylabel(r'grid points / value at $Re_L=10^6$'); ax[0].legend(fontsize=7)
R0 = np.logspace(2, 6, 50)
ax[1].loglog(R0, R0**(9/4)/1e4**(9/4), 'k-', label=r'points $Re^{9/4}$'); ax[1].loglog(R0, R0**3/1e4**3, 'r--', label=r'cost $Re^{3}$'); ax[1].loglog(R0, R0**0.75/1e4**0.75, 'b-.', label=r'steps $Re^{3/4}$')
ax[1].set_xlabel(r'$Re=u_0\ell_0/\nu$'); ax[1].set_ylabel(r'relative to $Re=10^4$'); ax[1].legend(fontsize=7)
fs.save(fig, 'ch32_cost', params=dict(exponents='37/14, 13/7, 1; 9/4, 3, 3/4'))
print('Re x10: points', 10**2.25, 'steps', 10**.75, 'cost', 1000)
# ---------- Spalding wall function ----------
kap, Bc = 0.41, 5.0
def yp_of_up(u): ku = kap*u; return u + np.exp(-kap*Bc)*(np.exp(ku) - 1 - ku - ku**2/2 - ku**3/6)
up = np.linspace(0.01, 30, 400); yp = yp_of_up(up)
yl = np.logspace(-0.5, 3.3, 200)
def Eerr(ymatch):
    u_true = brentq(lambda u: yp_of_up(u) - ymatch, 1e-6, 40)   # true u+ at y+ (Spalding)
    ut_ratio = u_true/(np.log(ymatch)/kap + Bc)  # log-law inverts: U/ut_model: u+_model(y+_model)=U/ut ; solve for ut
    # exact: find ut_model s.t. U/ut_m = ln(y ut_m/nu)/kap + B with y+ = ymatch*(ut_m/ut)
    Uu = u_true  # U/ut
    f = lambda ratio: Uu/ratio - (np.log(ymatch*ratio)/kap + Bc)  # ratio = ut_m/ut
    ra = brentq(f, 0.3, 3); return ra**2 - 1
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].semilogx(yp, up, 'k-', label='Spalding law'); ax[0].semilogx(yl, yl, 'b:', label='$u^+=y^+$'); ax[0].semilogx(yl[yl > 5], np.log(yl[yl > 5])/kap + Bc, 'r--', label='log law')
ax[0].set_xlim(0.3, 2000); ax[0].set_ylim(0, 25); ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('$u^+$'); ax[0].legend()
ym = np.logspace(np.log10(8), np.log10(1000), 60); err = [100*Eerr(y) for y in ym]
ax[1].semilogx(ym, err, 'k-'); ax[1].axhline(0, color='0.5', lw=0.6); ax[1].set_xlabel('matching height $y^+$'); ax[1].set_ylabel(r'error in $\tau_w$ from log-law inversion (%)')
fs.save(fig, 'ch32_wallfn', params=dict(kappa=kap, B=Bc))
print('tau err at y+=10,20,30,50,100,300:', [round(100*Eerr(y), 2) for y in (10, 20, 30, 50, 100, 300)])
# wall model numeric example: U=20 m/s at h=1 mm, nu=1.5e-5 (Spalding inversion)
U0, h, nu = 20., 1e-3, 1.5e-5
ut = brentq(lambda u: yp_of_up(U0/u) - h*u/nu, 0.05, 5); print('ut', ut, 'tauw/rho', ut**2, 'y+', h*ut/nu, 'u+', U0/ut)
# ---------- 3/2 rule ----------
K = 15; Ng = 32; Mp = 48; Mex = 256
ks = np.arange(-K, K+1); c = np.zeros(Mex, complex)
amp = 1/(1 + np.abs(ks))**1.0  # smooth-ish spectrum ~1/k
ph = np.exp(2j*np.pi*rng.random(K+1)); coef = {}
for kk in range(0, K+1):
    coef[kk] = amp[K+kk]*ph[kk] if kk else amp[K]*1.0
    coef[-kk] = np.conj(coef[kk])
def prodspec(M):
    a = np.zeros(M, complex)
    for kk, v in coef.items(): a[kk % M] = v
    u = np.fft.ifft(a)*M; w = np.fft.fft(u*u)/M; return {kk: w[kk % M] for kk in range(0, K+1)}
ex = prodspec(Mex); al = prodspec(Ng); pd = prodspec(Mp)
kk = np.arange(0, K+1)
e_al = np.array([abs(al[i] - ex[i]) for i in kk]); e_pd = np.array([abs(pd[i] - ex[i]) for i in kk])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].semilogy(kk, [abs(ex[i]) for i in kk], 'k-', label='exact'); ax[0].semilogy(kk, [abs(al[i]) for i in kk], 'r--', label='32 points (aliased)'); ax[0].semilogy(kk, [abs(pd[i]) for i in kk], 'bo', mfc='none', ms=4, label='48 points (3/2 rule)')
ax[0].set_xlabel('wavenumber $k$'); ax[0].set_ylabel(r'$|\widehat{u^2}(k)|$'); ax[0].legend(fontsize=7)
ax[1].semilogy(kk, e_al + 1e-18, 'r--', label='32 points'); ax[1].semilogy(kk, e_pd + 1e-18, 'bo-', mfc='none', ms=4, label='48 points'); ax[1].set_ylim(1e-17, 1)
ax[1].set_xlabel('wavenumber $k$'); ax[1].set_ylabel(r'error in $\widehat{u^2}(k)$'); ax[1].legend(fontsize=7)
fs.save(fig, 'ch32_dealias', params=dict(K=K, N=Ng, M=Mp))
print('alias err max', e_al.max(), 'padded', e_pd.max())
