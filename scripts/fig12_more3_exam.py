"""ch12 round 3: exam-style problems and information-theory bridges."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
k, r, b, c, m, g = 'k', 'r', 'b', 'c', 'm', 'g'; LS = fs.LS
# 1 k-eps round jet inlet and spreading rate
d, Uj, nu, Cmu = 0.02, 40., 1.5e-5, 0.09; I = 0.05; l = 0.07*d
kin = 1.5*(I*Uj)**2; ein = Cmu**0.75*kin**1.5/l; nut_in = Cmu*kin**2/ein; wi = ein/(Cmu*kin)
nuT = 3/(32*5.8)*Uj*d; xi = np.sqrt(np.sqrt(2)-1)*2; beta = np.sqrt(3/64)
print('k', kin, 'eps', ein, 'nut_in', nut_in, 'ratio nu', nut_in/nu, 'omega', wi, 'nuT far', nuT, nuT/nu, 'ratio in/far', nut_in/nuT, 'S const', xi/beta, 'S(nuT)', xi/beta*nuT/(Uj*d), 'S 25% more', xi/beta*1.25*nuT/(Uj*d))
Ii = np.linspace(0.005, 0.2, 100)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); nn = np.linspace(0, 0.03, 100)
ax[0].plot(nn, xi/beta*nn, k); ax[0].plot([nuT/(Uj*d)], [xi/beta*nuT/(Uj*d)], 'ro'); ax[0].plot([1.25*nuT/(Uj*d)], [xi/beta*1.25*nuT/(Uj*d)], 'bs'); ax[0].set_xlabel('$\\nu_T/(U_jd)$'); ax[0].set_ylabel('spreading rate $r_{1/2}/x$')
ax[1].plot(Ii*100, Cmu**0.25*np.sqrt(1.5)*Ii*Uj*l/nuT, b); ax[1].set_xlabel('inlet intensity $I$ (\\%)'); ax[1].set_ylabel('$\\nu_{t,in}/\\nu_{T,far}$')
fig.tight_layout(); fs.save(fig, 'ch12_more3_jetinlet', params=dict(d=d, Uj=Uj, I=I))
# 2 k-omega freestream decay
be, bs = 0.075, 0.09; U, t = 50., 1.0/50; Tu_LE = 0.003; kLE = 1.5*(Tu_LE*U)**2; nu = 1.5e-5
print('omega max at LE', 1/(be*t), 'min nut/nu', kLE*be*t/nu)
R = 10; wLE = kLE/(R*nu); w0 = 1/(1/wLE-be*t); k0 = kLE*(1+be*w0*t)**(bs/be); print('wLE', wLE, 'w0', w0, 'k0', k0, 'Tu_in', np.sqrt(2*k0/3)/U, 'exponent', bs/be, 'nut/nu in', k0/w0/nu)
tt = np.linspace(0, t, 200); fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(tt*U, 100*np.sqrt(2*k0*(1+be*w0*tt)**(-bs/be)/3)/U, k); ax[0].set_xlabel('distance from the inlet $x=Ut$ (m)'); ax[0].set_ylabel('$Tu$ (\\%)')
ax[1].plot(tt*U, w0/(1+be*w0*tt), r, ls=LS[1], label='$\\omega$'); ax[1].plot(tt*U, 1/(be*np.maximum(tt, 1e-9)), b, ls=LS[2], label='bound $1/(\\beta t)$'); ax[1].legend(loc='center right'); ax[1].set_ylim(0, 1000); ax[1].set_xlabel('$x$ (m)'); ax[1].set_ylabel('$\\omega$ (1/s)')
fig.tight_layout(); fs.save(fig, 'ch12_more3_komega', params=dict(U=U, Tu_LE=Tu_LE, R=R))
# 3 rate-distortion of a turbulent field (Pope model spectrum)
nuv, L, eps = 1.5e-5, 0.1, 1.25; Cm = 1.5; eta = (nuv**3/eps)**0.25
Ek = lambda kk: Cm*eps**(2/3)*kk**(-5/3)*(kk*L/np.sqrt((kk*L)**2+6.78))**(11/3)*np.exp(-5.2*(((kk*eta)**4+0.4**4)**0.25-0.4))
Lb = 0.5; dk = 2*np.pi/Lb; n = np.arange(1, 4001); kn = n*dk; En = Ek(kn)*dk; dof = 8*np.pi*n**2; s2 = En/(dof/2)  # variance per dof, energy 1/2 s2 per dof
K = En.sum(); print('K', K, 'eta mm', eta*1e3, 'kmax eta', kn[-1]*eta, 'dof(kc eta=1.5)', dof[kn*eta <= 1.5].sum(), 'n at 1.5', (kn*eta <= 1.5).sum())
order = np.argsort(-s2); ths = np.logspace(np.log10(s2.max()), np.log10(s2.min()), 400); bits = []; lost = []
for th in ths:
    act = s2 > th; bits.append((dof[act]*0.5*np.log2(s2[act]/th)).sum()); lost.append(((dof*0.5*np.where(act, th, s2))/2).sum()/K)
bits = np.array(bits); lost = np.array(lost)
for ls in (0.1, 0.01, 1e-3, 1e-4):
    i = np.argmin(abs(lost-ls)); act = s2 > ths[i]; print('lost', lost[i], 'bits', bits[i], 'active shells n<=', np.max(np.where(act)), 'active dof', dof[act].sum(), 'k eta cut', kn[np.max(np.where(act))]*eta, 'bits/dof', bits[i]/dof[act].sum())
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].loglog(bits, lost, k); ax[0].set_xlabel('rate $R$ (bit per snapshot)'); ax[0].set_ylabel('energy lost $D/\\mathcal{K}$'); ax[0].set_ylim(1e-6, 1); ax[0].set_xlim(1e2, 2e9)
ax[1].loglog(kn*eta, s2, r, ls=LS[1]); ax[1].axhline(ths[np.argmin(abs(lost-1e-2))], color='b', ls=LS[2]); ax[1].set_ylim(1e-14, 1e-2); ax[1].set_xlabel('$k\\eta$'); ax[1].set_ylabel('variance per mode')
fig.tight_layout(); fs.save(fig, 'ch12_more3_ratedist', params=dict(L=L, eps=eps, nu=nuv, box=Lb))
# 4 negative eddy viscosity
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); kk = np.linspace(0, 2000, 300); nu0 = 1e-4
ax[0].plot(kk, nu0*kk**2, r, ls=LS[1], label='$\\nu_t=-10^{-4}$ m$^2$/s'); ax[0].plot(kk, -nu0*kk**2, k, label='$\\nu_t=+10^{-4}$ m$^2$/s'); ax[0].set_xlabel('wavenumber $k$ (1/m)'); ax[0].set_ylabel('growth rate $\\sigma$ (1/s)'); ax[0].legend()
lam = np.logspace(-3.5, 0, 100); ax[1].loglog(lam, np.log(1e3)/(nu0*(2*np.pi/lam)**2), b); ax[1].set_xlabel('wavelength $\\lambda$ (m)'); ax[1].set_ylabel('time to amplify $10^3\\times$ (s)')
fig.tight_layout(); fs.save(fig, 'ch12_more3_negnut', params=dict(nu0=nu0))
for lm in (0.1, 0.01, 0.001): print('lam', lm, 'sigma', nu0*(2*np.pi/lm)**2, 't1e3', np.log(1e3)/(nu0*(2*np.pi/lm)**2))
# 5 river mixing
h, Ur, ut, kap = 2., 1., 0.05, 0.41; N = 400; dz = h/N; zc = (np.arange(N)+0.5)*dz; zf = np.arange(N+1)*dz
Kf = kap*ut*zf*(1-zf/h); Kf[0] = 0; Kf[-1] = 0
Kfm = np.maximum(Kf, 1e-9)
A = np.zeros((N, N))
for i in range(N):
    if i > 0: A[i, i-1] += Kfm[i]/dz**2; A[i, i] -= Kfm[i]/dz**2
    if i < N-1: A[i, i+1] += Kfm[i+1]/dz**2; A[i, i] -= Kfm[i+1]/dz**2
ev = np.sort(np.linalg.eigvals(A).real)[::-1]; lam1 = -ev[1]; Kbar = kap*ut*h/6
print('Kbar', Kbar, 'lam1', lam1, 'uniform K lam1', np.pi**2*Kbar/h**2, 'tau', 1/lam1, 'L e-fold', Ur/lam1)
from scipy.linalg import expm
c0 = np.zeros(N); c0[-1] = 1/dz; ts = np.linspace(0, 400, 201); spread = []
E1 = expm(A*2.0); cc = c0.copy()
for tq in ts[:]:
    spread.append((cc.max()-cc.min())/cc.mean()); cc = E1@cc if False else cc
cc = c0.copy(); sp = []; tt_ = np.arange(0, 600, 2.0); step = expm(A*2.0)
for _ in tt_: sp.append((cc.max()-cc.min())/cc.mean()); cc = step@cc
sp = np.array(sp); i5 = np.argmax(sp < 0.05); print('t(5%)', tt_[i5], 'x', Ur*tt_[i5], 'x/h', Ur*tt_[i5]/h, 'u at 1/e check', sp[[i5-20, i5]])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); ax[0].plot(kap*ut*zf*(1-zf/h)*1e3, zf, k); ax[0].axvline(Kbar*1e3, color='r', ls=LS[1]); ax[0].set_xlabel('$K(z)$ ($10^{-3}$ m$^2$/s)'); ax[0].set_ylabel('$z$ (m)')
ax[1].semilogy(tt_, sp, k); ax[1].axhline(0.05, color='r', ls=LS[1], lw=0.8); ax[1].set_xlabel('time after a surface release $t$ (s)'); ax[1].set_ylabel('$(c_{max}-c_{min})/\\bar c$'); ax[1].set_ylim(1e-3, 100)
fig.tight_layout(); fs.save(fig, 'ch12_more3_river', params=dict(h=h, ut=ut, N=N))
# 6 Bayesian calibration of sigma_eps
Ce1, Ce2 = 1.44, 1.92; s = np.linspace(0.3, 3, 20000); kap_of = lambda s: np.sqrt(s*np.sqrt(Cmu)*(Ce2-Ce1)); mu0, sd0 = 1.3, 0.3
prior = np.exp(-0.5*((s-mu0)/sd0)**2); prior /= np.trapz(prior, s)
def post(kd, sk):
    p = prior*np.exp(-0.5*((kap_of(s)-kd)/sk)**2); return p/np.trapz(p, s)
def kl(p, q): ok = p > 1e-300; return np.trapz(p[ok]*np.log2(p[ok]/q[ok]), s[ok])
print('kap at 1.3', kap_of(1.3), 'sigma for 0.41', 0.41**2/(np.sqrt(Cmu)*(Ce2-Ce1)))
for sk in (0.04, 0.02, 0.01, 0.005):
    p = post(0.41, sk); mu = np.trapz(s*p, s); sd = np.sqrt(np.trapz((s-mu)**2*p, s)); print('sk', sk, 'post mean', mu, 'sd', sd, 'KL bits', kl(p, prior), 'log2 sdratio', np.log2(sd0/sd))
sks = np.logspace(-3, -1, 40); KL = [kl(post(0.41, q), prior) for q in sks]
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); ax[0].plot(s, prior, k, label='prior'); ax[0].plot(s, post(0.41, 0.02), r, ls=LS[1], label='posterior, $\\sigma_\\kappa=0.02$'); ax[0].set_xlim(0.4, 2.2); ax[0].set_xlabel('$\\sigma_\\varepsilon$'); ax[0].set_ylabel('density'); ax[0].legend()
ax[1].semilogx(sks, KL, b); ax[1].set_xlabel('measurement uncertainty $\\sigma_\\kappa$'); ax[1].set_ylabel('information gained (bit)'); ax[1].invert_xaxis()
fig.tight_layout(); fs.save(fig, 'ch12_more3_bayes', params=dict(prior=(mu0, sd0), kappa=0.41))
