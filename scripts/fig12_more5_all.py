import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
LS = fs.LS; K = 0.41; Cmu = 0.09
# ---- Q1 scales in the log layer
nu = 1.5e-5; ut = 0.5
print('Q1 Cmu^-3/4=%.3f L/y=%.3f' % (Cmu**-0.75, K*Cmu**-0.75))
for yp in [30, 100, 1000, 10000]:
    y = yp*nu/ut; k = ut**2/np.sqrt(Cmu); eps = ut**3/(K*y); L = k**1.5/eps; eta = (nu**3/eps)**0.25; lam = np.sqrt(10*nu*k/eps)
    Ret = k**2/(nu*eps); nut = Cmu*k**2/eps
    print('y+=%5d y=%.4f m k=%.3f eps=%.2f L=%.4f m (L/y=%.2f) l_m=%.4f eta=%.3e mm lam=%.3f mm Re_t=%.0f Re_lam=%.0f nut/nu=%.0f L/eta=%.0f' % (yp, y, k, eps, L, L/y, K*y, eta*1e3, lam*1e3, Ret, np.sqrt(20*k**2/(3*nu*eps)), nut/nu, L/eta))
yp = np.logspace(1.5, 4.5, 100); y = yp*nu/ut; k = ut**2/np.sqrt(Cmu); eps = ut**3/(K*y)
L = k**1.5/eps; eta = (nu**3/eps)**0.25; lam = np.sqrt(10*nu*k/eps)
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].loglog(yp, L/y, 'k', label=r'$L/y$'); ax[0].loglog(yp, K*np.ones_like(yp), 'r', ls='--', label=r'$\ell_m/y=\kappa$'); ax[0].set_ylim(0.1, 10)
ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel('length / $y$'); ax[0].legend(loc='center right')
ax[1].loglog(yp, L/eta, 'k', label=r'$L/\eta$'); ax[1].loglog(yp, lam/eta, 'r', ls='--', label=r'$\lambda/\eta$'); ax[1].loglog(yp, y/eta, 'b', ls='-.', label=r'$y/\eta$')
ax[1].set_xlabel(r'$y^+$'); ax[1].set_ylabel('length ratio'); ax[1].legend(loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch12_more5_scales', params=dict(nu=nu, utau=ut, kappa=K, Cmu=Cmu))
# ---- Q2 Favre
rh, rc, uh, uc = 0.4, 1.2, 10., 4.
print('Q2')
def fav(p):
    rb = p*rh+(1-p)*rc; ub = p*uh+(1-p)*uc; ru = p*rh*uh+(1-p)*rc*uc; ut_ = ru/rb
    return rb, ub, ru, ut_
rb, ub, ru, ut_ = fav(0.4); print('p=0.4 rhobar=%.3f ubar=%.3f <rho u>=%.3f utilde=%.3f  rhobar*ubar=%.3f err=%.1f%%  <u\'\'>=%.3f' % (rb, ub, ru, ut_, rb*ub, 100*(rb*ub/ru-1), ub-ut_))
rng = np.random.default_rng(2); n = 10**6; hot = rng.random(n) < 0.4
rho = np.where(hot, rh, rc); u = np.where(hot, uh, uc)+0.0*rng.standard_normal(n)
print('MC: <rho>=%.3f <u>=%.3f <rho u>=%.3f  <rho u\'\'>=%.4f' % (rho.mean(), u.mean(), (rho*u).mean(), (rho*(u-(rho*u).mean()/rho.mean())).mean()))
ur = u-u.mean(); uf = u-(rho*u).mean()/rho.mean()
print('Reynolds <u\'u\'>=%.3f  Favre <rho u\'\'u\'\'>/<rho>=%.3f' % ((ur**2).mean(), (rho*uf**2).mean()/rho.mean()))
pp = np.linspace(0.01, 0.99, 99); R = np.array([fav(p) for p in pp])
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].plot(pp, R[:, 1], 'k', label=r'Reynolds mean $\overline{u}$'); ax[0].plot(pp, R[:, 3], 'r', ls='--', label=r'Favre mean $\tilde u$')
ax[0].set_xlabel('probability $p$ of hot fluid'); ax[0].set_ylabel('mean velocity (m/s)'); ax[0].legend(loc='upper left')
ax[1].plot(pp, 100*(R[:, 0]*R[:, 1]/R[:, 2]-1), 'k', label=r'$\overline{\rho}\,\overline{u}$ against $\overline{\rho u}$'); ax[1].plot(pp, 100*(R[:, 0]*R[:, 3]/R[:, 2]-1), 'r', ls='--', label=r'$\overline{\rho}\,\tilde{u}$ against $\overline{\rho u}$')
ax[1].set_xlabel('probability $p$ of hot fluid'); ax[1].set_ylabel('error of mass flux (%)'); ax[1].legend(loc='upper left', fontsize=8); ax[1].set_ylim(-2, 37)
fig.tight_layout(); fs.save(fig, 'ch12_more5_favre', params=dict(rho_hot=rh, rho_cold=rc, u_hot=uh, u_cold=uc))
# ---- Q3 phase average, total variance
n = 400000; fshed = 1.0; dt = 0.01; t = np.arange(n)*dt
a = 1.0; phi = 2*np.pi*fshed*t; sn = 0.5
x = np.zeros(n); r = rng.standard_normal(n); al = np.exp(-dt/0.3)
for i in range(1, n): x[i] = al*x[i-1]+np.sqrt(1-al**2)*r[i]
x *= sn; u = 3.0+a*np.cos(phi)+x
nb = 24; idx = (np.floor((phi % (2*np.pi))/(2*np.pi)*nb)).astype(int)
pm = np.array([u[idx == b].mean() for b in range(nb)]); pv = np.array([u[idx == b].var() for b in range(nb)])
tot = u.var(); coh = pm[idx].var(); rnd = pv.mean()
print('Q3 total var %.4f  coherent %.4f (exact a^2/2=0.5)  random %.4f (exact %.4f) sum %.4f' % (tot, coh, rnd, sn**2, coh+rnd))
def mi(x, y, b=48):
    H, _, _ = np.histogram2d(x, y, bins=b); p = H/H.sum(); px = p.sum(1, keepdims=True); py = p.sum(0, keepdims=True); m = p > 0
    return np.sum(p[m]*np.log2(p[m]/(px@py)[m]))
ph = np.mod(phi, 2*np.pi); Iph = mi(ph[::1], u); P = a**2/2
print('I(phase;u)=%.3f bits ; Gaussian-channel bound 0.5log2(1+P/N)=%.3f ; MMSE-variance ratio bound' % (Iph, 0.5*np.log2(1+P/np.var(x))))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
m = t < 6; ax[0].plot(t[m], u[m], 'k', lw=0.8, label='$u(t)$'); ax[0].plot(t[m], 3+a*np.cos(phi[m]), 'r', ls='--', label='phase average')
ax[0].set_xlabel('$t$ (s)'); ax[0].set_ylabel('$u$ (m/s)'); ax[0].legend(loc='upper right', ncol=2, fontsize=8); ax[0].set_ylim(0.5, 5.7)
ax[1].bar([0, 1, 2, 3], [tot, coh, rnd, coh+rnd], color=['0.3', 'r', 'b', '0.7']); ax[1].set_xticks([0, 1, 2, 3]); ax[1].set_xticklabels(['total', 'phase\nmean', 'mean\nresidual', 'sum of\nlast two'])
ax[1].set_ylabel('variance (m$^2$/s$^2$)')
fig.tight_layout(); fs.save(fig, 'ch12_more5_phase', params=dict(a=a, sn=sn, nbins=nb))
# ---- Q4 anisotropy example
R = np.array([[2.4, -1.0, 0], [-1.0, 0.6, 0], [0, 0, 1.0]]); k = np.trace(R)/2; b = R/(2*k)-np.eye(3)/3
S = np.zeros((3, 3)); S[0, 1] = S[1, 0] = 0.5   # dU/dy=1
ev = np.linalg.eigvalsh(b); eta = np.sqrt(np.trace(b@b)/6); xi = np.cbrt(np.trace(b@b@b)/6)
th = 0.5*np.degrees(np.arctan2(2*R[0, 1], R[0, 0]-R[1, 1]))
print('Q4 k=%.3f b=' % k, np.round(b, 4).tolist(), 'eig', np.round(ev, 4), 'eta=%.3f xi=%.3f' % (eta, xi), 'theta=%.2f deg' % th)
print('nut=-uv/S12*... = %.4f (S=dU/dy=1)  Cmu-equivalent nut = Cmu k^2/eps needs eps' % (1.0/1.0))
print('Boussinesq stress with nut=1:', 2/3*k, 'diag, uv=-1 ; normal stresses all', 2*k/3)
fig, ax = plt.subplots(figsize=(4.2, 3.6)); tt = np.linspace(0, 2*np.pi, 200)
def ell(M):
    w, v = np.linalg.eigh(M); return v@np.diag(np.sqrt(w))@np.array([np.cos(tt), np.sin(tt)])
RB = np.array([[2*k/3, R[0, 1]], [R[0, 1], 2*k/3]]); wB, vB = np.linalg.eigh(RB); print('Boussinesq tensor eig', wB, 'axis angle', np.degrees(np.arctan2(vB[1, 1], vB[0, 1])))
E = ell(R[:2, :2]); EB = ell(RB)
ax.plot(E[0], E[1], 'k', label='measured $R_{ij}$'); ax.plot(EB[0], EB[1], 'r', ls='--', label='Boussinesq model')
ax.set_aspect('equal'); ax.set_xlabel(r'$x_1$ (streamwise)'); ax.set_ylabel(r'$x_2$ (wall-normal)'); ax.legend(loc='lower left', fontsize=8); ax.set_xlim(-2, 2); ax.set_ylim(-2.1, 2)
fig.tight_layout(); fs.save(fig, 'ch12_more5_axes', params=dict(R=R.tolist()))
