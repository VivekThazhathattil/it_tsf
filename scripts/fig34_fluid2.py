"""ch34 section 6b: learned closure for two-scale Lorenz-96, equivariance, data leakage and extrapolation."""
import numpy as np, time, figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from fig34_common import MLP
LS = fs.LS; rng = np.random.default_rng(8)
# ---- equivariance
def rot(ax_, th):
    k = ax_/np.linalg.norm(ax_); Kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]]); return np.eye(3)+np.sin(th)*Kx+(1-np.cos(th))*Kx@Kx
cT, cB = -0.3, 0.2
def tau_true(S): S2 = S@S; return cT*S+cB*(S2-np.trace(S2)/3*np.eye(3))
def symfeat(S):  # unconstrained quadratic features of the 5 independent strain components
    v = np.array([S[0, 0], S[1, 1], S[0, 1], S[0, 2], S[1, 2]]); q = np.outer(v, v)[np.triu_indices(5)]; return np.r_[1, v, q]
def tauvec(T): return np.array([T[0, 0], T[1, 1], T[2, 2], T[0, 1], T[0, 2], T[1, 2]])
def rand_S(n, diag=False):
    out = []
    for _ in range(n):
        if diag: e = rng.normal(size=3); e -= e.mean(); S = np.diag(e)
        else: A = rng.normal(size=(3, 3)); S = 0.5*(A+A.T); S -= np.trace(S)/3*np.eye(3)
        out.append(S)
    return out
def fit_models(Str):
    Y = np.array([tauvec(tau_true(S)) for S in Str]); F1 = np.array([symfeat(S) for S in Str]); WB = np.linalg.lstsq(F1, Y, rcond=None)[0]
    dev = lambda S: S@S-np.trace(S@S)/3*np.eye(3)
    D = Y.reshape(-1); M = np.array([[tauvec(S)[i], tauvec(dev(S))[i]] for S in Str for i in range(6)])
    g = np.linalg.lstsq(M, D, rcond=None)[0]; return WB, g
def err_models(WB, g, Ste):
    eA, eB = [], []
    for S in Ste:
        T = tau_true(S); tA = g[0]*S+g[1]*(S@S-np.trace(S@S)/3*np.eye(3)); tB = np.zeros((3, 3)); v = symfeat(S)@WB; tB[0, 0], tB[1, 1], tB[2, 2] = v[:3]; tB[0, 1] = tB[1, 0] = v[3]; tB[0, 2] = tB[2, 0] = v[4]; tB[1, 2] = tB[2, 1] = v[5]
        eA.append(np.linalg.norm(tA-T)/np.linalg.norm(T)); eB.append(np.linalg.norm(tB-T)/np.linalg.norm(T))
    return np.mean(eA), np.mean(eB)
Str = rand_S(300, diag=True); WB, g = fit_models(Str); print('tensor-basis coefficients (true -0.3, 0.2):', g, 'features', len(symfeat(Str[0])), 'outputs 6 -> params', len(symfeat(Str[0]))*6)
Sbase = rand_S(200); angs = np.radians(np.arange(0, 91, 5)); eAs, eBs = [], []
for th in angs:
    Ste = [rot(np.array([1.0, 1, 0.5]), th)@S@rot(np.array([1.0, 1, 0.5]), th).T for S in rand_S(200, diag=True)]; a_, b_ = err_models(WB, g, Ste); eAs.append(a_); eBs.append(b_)
print('equivariance test error at 0,20,45,90 deg: A', np.array(eAs)[[0, 4, 9, 18]], 'B', np.array(eBs)[[0, 4, 9, 18]])
Ntrs = [10, 20, 40, 80, 160, 320, 640]; eAug = []; Ste_gen = rand_S(300)
for n in Ntrs:
    WBa, ga = fit_models(rand_S(n)); eAug.append(err_models(WBa, ga, Ste_gen)); 
eAug = np.array(eAug); print('augmented training (general S) test error: B(n)', eAug[:, 1], 'A', eAug[:, 0])
fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.1)); ax[0].plot(np.degrees(angs), eAs, 'k-o', ms=3, label='tensor-basis model (2 parameters)'); ax[0].plot(np.degrees(angs), eBs, 'r--s', ms=3, label='generic quadratic regression (126 parameters)'); ax[0].set_xlabel('rotation angle of the test strain frame (degrees)'); ax[0].set_ylabel('relative stress error'); ax[0].set_ylim(-0.02, 1.4); ax[0].legend(fontsize=7, loc='upper left')
ax[1].loglog(Ntrs, eAug[:, 1]+1e-16, 'r--s', ms=3, label='generic regression, general-orientation data'); ax[1].loglog(Ntrs, eAug[:, 0]+1e-16, 'k-o', ms=3, label='tensor-basis model'); ax[1].set_xlabel('training samples'); ax[1].set_ylabel('relative test error'); ax[1].legend(fontsize=7, loc='upper right'); ax[1].set_ylim(1e-16, 10); fig.tight_layout(); fs.save(fig, 'ch34_equi')
# ---- data leakage (Lorenz 63) and extrapolation (pipe friction)
# leakage: features are smooth in time, target = smooth function + slowly varying nuisance (OU drift, correlation time 200 samples) not predictable from the features
from scipy.spatial import cKDTree
nT = 6000; tt = np.arange(nT); Xf = np.c_[np.cos(0.05*tt), np.sin(0.05*tt), 5*tt/nT]
drift = np.zeros(nT); rho_ = np.exp(-1/200)
for i in range(1, nT): drift[i] = rho_*drift[i-1]+np.sqrt(1-rho_**2)*rng.normal()
Yf = Xf[:, 0]**2+drift; idx = rng.permutation(nT); ntr_ = int(0.7*nT)
def knn_pred(Xa, Ya, Xb, k): return Ya[cKDTree(Xa).query(Xb, k=k)[1]] if k == 1 else Ya[cKDTree(Xa).query(Xb, k=k)[1]].mean(1)
gap = 300; ks_ = [1, 4, 16, 64, 256]; rr, bb = [], []
for k in ks_:
    rr.append(np.sqrt(np.mean((knn_pred(Xf[idx[:ntr_]], Yf[idx[:ntr_]], Xf[idx[ntr_:]], k)-Yf[idx[ntr_:]])**2)))
    bb.append(np.sqrt(np.mean((knn_pred(Xf[:ntr_-gap], Yf[:ntr_-gap], Xf[ntr_+gap:], k)-Yf[ntr_+gap:])**2)))
print('leakage demo: std of drift', drift.std(), 'k-NN rmse random split', np.round(rr, 3), 'blocked split with gap', np.round(bb, 3), 'rmse of predicting the mean of f only (blocked)', np.sqrt(np.mean((Xf[ntr_+gap:, 0]**2-Yf[ntr_+gap:])**2)))
# pipe friction: Prandtl smooth-pipe law 1/sqrt(f)=2 log10(Re sqrt f)-0.8
def fprandtl(Re): return brentq(lambda f: 1/np.sqrt(f)-(2*np.log10(Re*np.sqrt(f))-0.8), 1e-4, 0.5)
lr_tr = np.linspace(3.7, 4.7, 40); f_tr = np.array([fprandtl(10**l) for l in lr_tr]); lr_te = np.linspace(3.7, 6.5, 100); f_te = np.array([fprandtl(10**l) for l in lr_te])
# models: (i) MLP on log10 Re -> log10 f ; (ii) cubic polynomial ; (iii) physics form 1/sqrt f = A log10(Re sqrt f)+B  (2 parameters)
mu, sd = lr_tr.mean(), lr_tr.std(); net2 = MLP([1, 16, 16, 1], np.random.default_rng(3)); Xin = ((lr_tr-mu)/sd)[:, None]; Yt = np.log10(f_tr)[:, None]; ym = Yt.mean()
for it in range(6000): y = net2.fwd(Xin); net2.step(2*(y-(Yt-ym))/len(Xin), lr=3e-3)
mlp_f = 10**(net2.fwd(((lr_te-mu)/sd)[:, None])[:, 0]+ym); pc = np.polyfit(lr_tr, np.log10(f_tr), 3); poly_f = 10**np.polyval(pc, lr_te)
from scipy.optimize import least_squares
def phys_res(p): return np.array([1/np.sqrt(f)-(p[0]*np.log10(10**l*np.sqrt(f))+p[1]) for l, f in zip(lr_tr, f_tr)])
pp = least_squares(phys_res, [2.0, -0.8]).x; phys_f = np.array([brentq(lambda f: 1/np.sqrt(f)-(pp[0]*np.log10(10**l*np.sqrt(f))+pp[1]), 1e-4, 0.5) for l in lr_te])
rerr = lambda m, mask: np.max(np.abs(m[mask]/f_te[mask]-1))
inr, outr = lr_te <= 4.7, lr_te > 4.7; print('friction: max rel err in training range  MLP', rerr(mlp_f, inr), 'poly', rerr(poly_f, inr), 'phys', rerr(phys_f, inr), '| beyond Re=5e4 up to 3e6: MLP', rerr(mlp_f, outr), 'poly', rerr(poly_f, outr), 'phys', rerr(phys_f, outr), 'phys params', pp, 'f at Re=1e6 true', fprandtl(1e6), 'MLP', mlp_f[-1] if False else mlp_f[np.argmin(abs(lr_te-6))], 'poly', poly_f[np.argmin(abs(lr_te-6))])
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.2)); ax[0].semilogx(ks_, rr, 'r--s', ms=3, label='random split'); ax[0].semilogx(ks_, bb, 'k-o', ms=3, label='blocked split with gap'); ax[0].set_xlabel('number of neighbours $k$'); ax[0].set_ylabel('RMSE on held-out data'); ax[0].legend(fontsize=7)
ax[1].loglog(10**lr_te, f_te, 'k-', label='Prandtl smooth-pipe law'); ax[1].loglog(10**lr_te, mlp_f, 'r--', label='neural network (16-16)'); ax[1].loglog(10**lr_te, poly_f, 'b-.', label='cubic polynomial in $\\log_{10}\\mathrm{Re}$'); ax[1].loglog(10**lr_te, phys_f, 'c:', label='2-parameter log law'); ax[1].axvspan(10**3.7, 10**4.7, color='0.9'); ax[1].set_xlabel('Reynolds number $\\mathrm{Re}$'); ax[1].set_ylabel('friction factor $f$'); ax[1].legend(fontsize=7, loc='upper right')
fig.tight_layout(); fs.save(fig, 'ch34_pitfall')
