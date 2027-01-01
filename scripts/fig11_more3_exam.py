"""ch11 round 3: exam-style problems and information-theory bridges."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
k, r, b, c, m, g = 'k', 'r', 'b', 'c', 'm', 'g'; LS = fs.LS
# 1 pipe wall shear, first cell
Dp, U, nu, rho = 0.1, 5., 1e-6, 1000.; Re = U*Dp/nu
f = brentq(lambda f: 1/np.sqrt(f)-(2*np.log10(Re*np.sqrt(f))-0.8), 1e-4, 0.1); fb = 0.316*Re**-0.25
tw = f*rho*U**2/8; ut = np.sqrt(tw/rho); lv = nu/ut; Ret = ut*Dp/2/nu
print('Re', Re, 'f', f, 'blasius', fb, 'tau_w', tw, 'ut', ut, 'nu/ut um', lv*1e6, 'Re_tau', Ret, 'dp/L', f*rho*U**2/(2*Dp), 'y1(y+=1) um', lv*1e6, 'y1(30) mm', 30*lv*1e3)
rg = 1.2; y1 = 2*lv  # first cell height for y+_centre=1 -> cell height 2 lv
n = 0; ytot = 0; h = y1; lay = []
while ytot < 300*lv: lay.append((ytot+h/2)/lv); ytot += h; h *= rg; n += 1
print('layers', n, 'top y+', ytot/lv, 'centres', np.round(lay[:5], 2), 'last', lay[-1])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); yp = np.logspace(-1, np.log10(Ret), 300)
ax[0].semilogx(np.arange(1, n+1), lay, 'ko-', ms=3); ax[0].set_xlabel('layer number $n$'); ax[0].set_ylabel('$y^+$ of the cell centre'); ax[0].set_yscale('log')
ax[0].axhspan(0.1, 5, color='0.9'); ax[0].axhspan(30, 300, color='0.95')
ax[1].semilogx(yp, 1/0.41*np.log(np.maximum(yp, 1))+5.2, color='r', ls=LS[1]); ax[1].semilogx(yp[yp < 5], yp[yp < 5], k); ax[1].set_ylim(0, 25); ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel('$U^+$ (viscous and log laws)')
fig.tight_layout(); fs.save(fig, 'ch11_more3_pipecell', params=dict(D=Dp, U=U, nu=nu, growth=rg))
# 2 probe sizing
Uinf, x, nua = 30., 1.0, 1.5e-5; Rex = Uinf*x/nua; cf = 0.0576*Rex**-0.2; delta = 0.371*x*Rex**-0.2; utb = Uinf*np.sqrt(cf/2); lvb = nua/utb
print('Rex', Rex, 'cf', cf, 'delta mm', delta*1e3, 'ut', utb, 'lv um', lvb*1e6, 'delta+', delta/lvb, 'tw', 0.5*1.2*Uinf**2*cf, 'y15 um', 15*lvb*1e6, 'tvisc us', nua/utb**2*1e6)
for lm in (0.25, 0.5, 1.0, 2.0):
    lp = lm*1e-3/lvb; sc = np.sinc(lp/100); print('l mm', lm, 'l+', lp, 'amp', sc, 'var', sc**2, 'attenuation of peak', 1-sc)
lp = np.linspace(0, 150, 300); fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(lp, np.sinc(lp/100)**2, k); [ax.plot([l*1e-3/lvb], [np.sinc(l*1e-3/lvb/100)**2], 'ro') for l in (0.25, 0.5, 1.0)]
ax.axvline(20, color='b', ls=LS[2], lw=0.8); ax.set_xlabel('probe length $l^+=lu_\\tau/\\nu$'); ax.set_ylabel('variance retained')
fig.tight_layout(); fs.save(fig, 'ch11_more3_probe', params=dict(U=Uinf, x=x, lam_z_plus=100))
# 3 entropy of the velocity PDF at different y+
from scipy.special import digamma, gammaln
def hstd_gamma(sk):
    if abs(sk) < 1e-6: return 0.5*np.log(2*np.pi*np.e)
    kk = 4/sk**2; return (kk+gammaln(kk)+(1-kk)*digamma(kk))-0.5*np.log(kk)  # h of gamma(kk,1) minus ln sigma (sigma=sqrt(kk))
ypt = np.array([1, 5, 10, 15, 30, 100, 300, 1000.]); urms = np.array([0.4, 1.7, 2.4, 2.7, 2.5, 2.0, 1.6, 1.2]); sk = np.array([0.9, 0.8, 0.4, 0.0, -0.2, -0.1, 0.2, 0.4])
Hg = 0.5*np.log2(2*np.pi*np.e); Delta = 0.1
hs = np.array([hstd_gamma(s)/np.log(2) for s in sk]); H = hs+np.log2(urms)-np.log2(Delta); Hgau = Hg+np.log2(urms)-np.log2(Delta)
for i in range(len(ypt)): print(ypt[i], urms[i], sk[i], 'h_std bits', round(hs[i], 4), 'negentropy bits', round(Hg-hs[i], 4), 'H(quant 0.1 u_tau) bits', round(H[i], 3), 'gauss', round(Hgau[i], 3))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].semilogx(ypt, urms, 'k-o', ms=3, label='$u_{rms}^+$'); ax[0].semilogx(ypt, sk, 'r--s', ms=3, label='skewness'); ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('model inputs'); ax[0].legend()
ax[1].semilogx(ypt, H, 'k-o', ms=3, label='gamma-family PDF'); ax[1].semilogx(ypt, Hgau, 'b-.', label='Gaussian, same $\\sigma$'); ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel('$H$ (bit/sample)'); ax[1].legend()
fig.tight_layout(); fs.save(fig, 'ch11_more3_entropy', params=dict(Delta=Delta))
# 4 near-wall Taylor expansion check with a model profile: u'=a y + b y^2, v'=c y^2, u'v' ~ y^3 ; random coefficients
rng = np.random.default_rng(3); N = 200000; a1 = 0.4*rng.standard_normal(N); b1 = -0.02*rng.standard_normal(N); c1 = -0.5*(a1*0+1)*0.0  # placeholder
# continuity: dv/dy=-du/dx => v=-(1/2) y^2 d a/dx : take da/dx = Gaussian with 0.1
dax = 0.05*rng.standard_normal(N) + 0.3*(-a1)*0.2
yy = np.logspace(-1, 0.7, 25); uv = np.array([np.mean((a1*y+b1*y**2)*(-0.5*dax*y**2)) for y in yy]); k2 = np.array([0.5*np.mean((a1*y+b1*y**2)**2) for y in yy])
print('uv slope', np.polyfit(np.log(yy[:8]), np.log(np.abs(uv[:8])), 1)[0], 'k slope', np.polyfit(np.log(yy[:8]), np.log(k2[:8]), 1)[0])
# 5 two-part code
def spald(yp):
    kap, B = 0.41, 5.2
    def Fn(Up): return Up+np.exp(-kap*B)*(np.exp(kap*Up)-1-kap*Up-(kap*Up)**2/2-(kap*Up)**3/6)-yp
    return brentq(Fn, 1e-6, 40)
ypg = np.logspace(np.log10(30), 3, 40); Ud = np.array([spald(y) for y in ypg])
A = np.vstack([np.log(ypg), np.ones_like(ypg)]).T; (s, i0), *_ = np.linalg.lstsq(A, Ud, rcond=None); res = Ud-A@[s, i0]
print('fit 1/kappa', s, 'kappa', 1/s, 'B', i0, 'rms res', res.std(), 'max', abs(res).max(), 'range', Ud.min(), Ud.max())
for Dl in (0.2, 0.05, 0.01):
    raw = np.log2((Ud.max()-Ud.min())/Dl); sr = res.std(); resb = max(0, np.log2(sr*np.sqrt(2*np.pi*np.e)/Dl)); tot = 2*10/len(Ud)+resb
    print('Delta', Dl, 'raw bits/pt', raw, 'model bits/pt', tot, 'total raw', raw*40, 'total model', tot*40)
Dls = np.logspace(-3, 0, 60); sr = res.std()
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.semilogx(Dls, np.log2((Ud.max()-Ud.min())/Dls)*40, 'k', label='raw samples'); ax.semilogx(Dls, 20+40*np.maximum(0, np.log2(sr*np.sqrt(2*np.pi*np.e)/Dls)), 'r--', label='log-law + residuals')
ax.set_xlabel('required accuracy $\\Delta$ in $U^+$'); ax.set_ylabel('total code length (bit)'); ax.legend(); ax.invert_xaxis(); fig.tight_layout(); fs.save(fig, 'ch11_more3_mdl', params=dict(kappa=0.41, B=5.2, N=40))
# 6 separation: Blasius vs 1/7
def blas(eta, y): return [y[1], y[2], -0.5*y[0]*y[2]]
sol = solve_ivp(blas, [0, 10], [0, 0, 0.33206], t_eval=np.linspace(0, 10, 2001), rtol=1e-10, atol=1e-12); 
fp = sol.y[1]; fp = fp/fp[-1]; eta = sol.t; d99 = np.interp(0.99, fp, eta); print('d99 eta', d99, "f'(0.1*d99)", np.interp(0.1*d99, eta, fp))
Hb = np.trapz(1-fp, eta)/np.trapz(fp*(1-fp), eta); print('H Blasius', Hb, 'H 1/7', (1/8)/(7/72))
ys = np.linspace(0, 1, 300); ub = np.interp(ys*d99, eta, fp); ut7 = ys**(1/7)
for yv in (0.05, 0.1, 0.2): print(yv, 'lam', np.interp(yv*d99, eta, fp), 'turb', yv**(1/7), 'KE ratio', (yv**(1/7)/np.interp(yv*d99, eta, fp))**2, 'lam KE', np.interp(yv*d99, eta, fp)**2, 'turb KE', yv**(2/7))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); ax[0].plot(ub, ys, k, label='laminar (Blasius)'); ax[0].plot(ut7, ys, r, ls=LS[1], label='turbulent, $1/7$ law'); ax[0].set_xlabel('$U/U_e$'); ax[0].set_ylabel('$y/\\delta$'); ax[0].legend(loc='upper left')
ax[1].plot(ub**2, ys, k); ax[1].plot(ut7**2, ys, r, ls=LS[1]); ax[1].set_xlabel('$(U/U_e)^2$'); ax[1].set_ylabel('$y/\\delta$')
fig.tight_layout(); fs.save(fig, 'ch11_more3_separation', params={})
# 7 power law vs log law
kap, B = 0.41, 5.2; Rt = np.logspace(2.5, 5, 40); al = []
for R in Rt:
    y = np.logspace(np.log10(30), np.log10(0.15*R), 60); Up = np.log(y)/kap+B; al.append(np.polyfit(np.log(y), np.log(Up), 1)[0])
al = np.array(al)
for R in (1e3, 4e3, 1e4, 1e5): 
    y = np.logspace(np.log10(30), np.log10(0.15*R), 60); Up = np.log(y)/kap+B; p = np.polyfit(np.log(y), np.log(Up), 1); print('Re_tau', R, 'exponent', p[0], '1/exp', 1/p[0], 'Uplus at 0.15Rt', Up[-1], 'max rel err', np.max(abs(np.exp(np.polyval(p, np.log(y)))/Up-1)))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); ax[0].semilogx(Rt, 1/al, k); ax[0].axhline(7, color='r', ls=LS[1], lw=0.8); ax[0].set_xlabel('$\\mathrm{Re}_\\tau$'); ax[0].set_ylabel('best-fit exponent $n$'); ax[0].set_ylim(5, 14)
y = np.logspace(1.5, 3.5, 100); ax[1].semilogx(y, 1/(kap*(np.log(y)/kap+B)), b); ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel('local exponent $1/(\\kappa U^+)$'); ax[1].axhline(1/7, color='r', ls=LS[1], lw=0.8)
fig.tight_layout(); fs.save(fig, 'ch11_more3_power', params=dict(kappa=kap, B=B))
