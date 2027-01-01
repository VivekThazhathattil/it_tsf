import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.integrate import solve_ivp, cumulative_trapezoid as cumtrz, trapezoid as trz
from matplotlib.patches import Ellipse
def sv(fig, *a, **k):
    fig.tight_layout(); return fs.save(fig, *a, **k)
# ---------- A: homogeneous shear, LRR-IP equilibrium vs linear EVM ----------
C1, C2, Ce1, Ce2, Cmu, S = 1.8, 0.6, 1.44, 1.92, 0.09, 1.0
def rhs(t, y):
    R = np.array([[y[0], y[3], 0], [y[3], y[1], 0], [0, 0, y[2]]]); eps = y[4]; k = 0.5*np.trace(R)
    G = np.zeros((3, 3)); G[0, 1] = S  # dU_i/dx_j
    P = -(R@G.T+G@R)  # P_ij = -R_ik dU_j/dx_k - R_jk dU_i/dx_k
    P = -(np.einsum('ik,jk->ij', R, G)+np.einsum('jk,ik->ij', R, G)); Pk = 0.5*np.trace(P)
    Phi = -C1*eps/k*(R-2/3*k*np.eye(3))-C2*(P-2/3*Pk*np.eye(3))
    dR = P-2/3*eps*np.eye(3)+Phi; de = (Ce1*Pk-Ce2*eps)*eps/k
    return [dR[0, 0], dR[1, 1], dR[2, 2], dR[0, 1], de]
sol = solve_ivp(rhs, [0, 40], [2/3, 2/3, 2/3, 0, 1.0], rtol=1e-10, atol=1e-12, dense_output=True)
y = sol.y[:, -1]; k = 0.5*(y[0]+y[1]+y[2]); b = np.array([y[0], y[1], y[2], y[3]])/(2*k)-np.array([1/3, 1/3, 1/3, 0])
print('A b', b, 'Sk/eps', S*k/y[4])
th_rsm = 0.5*np.degrees(np.arctan2(2*y[3], y[0]-y[1])); print('A angle RSM', th_rsm)
bevm = np.array([0, 0, 0, -Cmu*(S*k/y[4])/2]); sk = np.sqrt((Ce2-1)/(Ce1-1)/Cmu); print('A EVM Sk/eps', sk, 'b12', -Cmu*sk/2)
# tensor basis coefficients (Sstar = Omega star in simple shear)
G3 = -6*b[2]; G2 = -(b[0]-b[1]); print('A G2,G3', G2, G3, 'check b11,b22', -G2/2+G3/12, G2/2+G3/12)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
w = 0.27; xs = np.arange(4)
ax[0].bar(xs-w, b, w, color='w', edgecolor='k', label='LRR-IP RSM'); ax[0].bar(xs, bevm, w, color='w', edgecolor='r', hatch='//', label='linear eddy viscosity')
bq = np.array([-G2/2+G3/12, G2/2+G3/12, -G3/6, 0]); bq[3] = b[3]
ax[0].bar(xs+w, bq, w, color='w', edgecolor='b', hatch='..', label=r'quadratic ($G_2,G_3$ fitted)')
ax[0].set_xticks(xs); ax[0].set_xticklabels([r'$b_{11}$', r'$b_{22}$', r'$b_{33}$', r'$b_{12}$']); ax[0].axhline(0, color='k', lw=0.5); ax[0].set_ylabel(r'anisotropy $b_{ij}$'); ax[0].legend(fontsize=7, loc='upper right'); ax[0].set_ylim(-0.3, 0.5)
def ell(ax, R2, col, ls, lab):
    ev, V = np.linalg.eigh(R2); a_ = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
    ax.add_patch(Ellipse((0, 0), 2*np.sqrt(ev[1]), 2*np.sqrt(ev[0]), angle=a_, fill=False, ec=col, ls=ls, lw=1.4, label=lab))
Rr = np.array([[y[0], y[3]], [y[3], y[1]]])/(2*k/3*1.0)/1.0
Re_ = np.array([[2/3*k, -Cmu*(sk*sk/1)*0], [0, 2/3*k]])
Re_ = np.array([[2*k/3, 2*k*bevm[3]], [2*k*bevm[3], 2*k/3]]); Rr = np.array([[y[0], y[3]], [y[3], y[1]]])
ell(ax[1], Rr/k, 'k', '-', 'RSM'); ell(ax[1], Re_/k, 'r', '--', 'linear eddy viscosity')
ax[1].plot([-1.3, 1.3], [-1.3, 1.3], 'b-.', lw=0.8, label='extensional axis of $S_{ij}$'); ax[1].plot([1.3, -1.3], [-1.3, 1.3], 'g:', lw=0.9, label='compressive axis')
ax[1].set_xlim(-1.4, 1.4); ax[1].set_ylim(-1.4, 1.4); ax[1].set_aspect('equal'); ax[1].set_xlabel(r'$x_1$ (streamwise)'); ax[1].set_ylabel(r'$x_2$'); ax[1].legend(fontsize=7, loc='upper center', bbox_to_anchor=(0.5, -0.25), ncol=2)
sv(fig, 'ch12_more2_boussinesq', params=dict(C1=C1, C2=C2, Ce1=Ce1, Ce2=Ce2))
# ---------- B: Lumley triangle ----------
def inv(Bm): 
    return np.cbrt(np.trace(Bm@Bm@Bm)/6), np.sqrt(np.trace(Bm@Bm)/6)
def rdt(Amat, tmax, n=2500, dt=0.002, out=25):
    i = np.arange(n)+0.5; ph = np.arccos(1-2*i/n); th = np.pi*(1+5**.5)*i
    kk = np.stack([np.sin(ph)*np.cos(th), np.sin(ph)*np.sin(th), np.cos(ph)], 1)
    a = np.cross(kk, [0.3, 0.5, 0.8]); a /= np.linalg.norm(a, axis=1)[:, None]; bv = np.cross(kk, a)
    K = np.concatenate([kk, kk]); Uh = np.concatenate([a, bv])
    def f(K, Uh):
        k2 = (K*K).sum(1); AU = Uh@Amat.T; kAU = (K*AU).sum(1)
        return -K@Amat, -AU+2*K*(kAU/k2)[:, None]
    Rs = []
    for s in range(int(round(tmax/dt))+1):
        if s % out == 0: Rs.append(0.5*(Uh[:, :, None]*Uh[:, None, :]).mean(0))
        k1 = f(K, Uh); k2_ = f(K+dt/2*k1[0], Uh+dt/2*k1[1]); k3 = f(K+dt/2*k2_[0], Uh+dt/2*k2_[1]); k4 = f(K+dt*k3[0], Uh+dt*k3[1])
        K = K+dt/6*(k1[0]+2*k2_[0]+2*k3[0]+k4[0]); Uh = Uh+dt/6*(k1[1]+2*k2_[1]+2*k3[1]+k4[1])
    return np.array(Rs)
def bten(R): return R/np.trace(R)-np.eye(3)/3
Rc = rdt(np.diag([2., -1., -1.]), 1.2); Re = rdt(np.diag([-2., 1., 1.]), 1.2); Rsh = rdt(np.array([[0, 1., 0], [0, 0, 0], [0, 0, 0]]), 6.0, out=60)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
xi = np.linspace(-1/6, 1/3, 200); ax[0].plot(xi, np.sqrt(np.maximum(1/27+2*xi**3, 0)), 'k-', lw=1.2); xp = np.linspace(0, 1/3, 50); ax[0].plot(xp, xp, 'k-', lw=1.2); xn = np.linspace(-1/6, 0, 50); ax[0].plot(xn, -xn, 'k-', lw=1.2)
for Rr_, c_, ls, lab in zip((Rc, Re, Rsh), 'rbm', ['--', '-.', ':'], ('RDT axisymmetric contraction', 'RDT axisymmetric expansion', 'RDT simple shear')):
    p_ = np.array([inv(bten(R)) for R in Rr_]); ax[0].plot(p_[:, 0], p_[:, 1], c_+ls, label=lab)
    # Rotta return from the end state
    Bn = bten(Rr_[-1]); xe, ee = inv(Bn); a_ = np.linspace(0, 3, 30); ax[0].plot(xe*np.exp(-a_), ee*np.exp(-a_), c_+'-', lw=0.6)
ax[0].plot(inv(np.diag([b[0], b[1], b[2]]))[0], inv(np.diag([b[0], b[1], b[2]]))[1], 'ko', ms=4, label='LRR-IP shear equilibrium')
ax[0].set_xlabel(r'$\xi$'); ax[0].set_ylabel(r'$\eta$'); ax[0].legend(fontsize=7, loc='upper left'); ax[0].set_xlim(-0.2, 0.37); ax[0].set_ylim(0, 0.37)
t = np.linspace(0, 4, 200); b0 = 0.1
for C1v, c_, ls in zip((1.5, 1.8, 2.5), 'krb', ['-', '--', '-.']): ax[1].plot(t, b0*np.exp(-(C1v-1)*t), c_+ls, label=r'$C_1=%g$' % C1v)
ax[1].set_xlabel(r'$\int\varepsilon\,\mathrm{d}t/k$'); ax[1].set_ylabel(r'$b_{11}(t)$'); ax[1].legend(fontsize=8)
sv(fig, 'ch12_more2_lumley', params=dict(model='RDT Kelvin modes + Rotta'))
print('B contraction end b', np.diag(bten(Rc[-1])), 'xi,eta', inv(bten(Rc[-1])), 'shear end', inv(bten(Rsh[-1])), 'eq', inv(np.diag(b[:3])))
# ---------- D: URANS triple decomposition ----------
from scipy.signal import hilbert, welch, butter, filtfilt
rng = np.random.default_rng(5); fs_ = 2000.; N = 2**18; tt = np.arange(N)/fs_; f0 = 20.; A_ = 1.5; U0 = 10.
phi = 2*np.pi*f0*tt+np.cumsum(rng.standard_normal(N))*0.02
TI = 0.001; a = np.exp(-1/(fs_*TI)); up = np.empty(N); up[0] = 0
e = rng.standard_normal(N)*0.8*np.sqrt(1-a*a)
for i in range(1, N): up[i] = a*up[i-1]+e[i]
u = U0+A_*np.sin(phi)+up
bb, aa = butter(4, [f0*0.7, f0*1.3], 'band', fs=fs_); ub = filtfilt(bb, aa, u-U0); ph_est = np.angle(hilbert(ub))
bins = np.linspace(-np.pi, np.pi, 41); idx = np.digitize(ph_est, bins)-1; pa = np.array([ (u-U0)[idx == j].mean() for j in range(40)])
ut_ = pa[idx]; rnd = u-U0-ut_
print('D total var', (u-U0).var(), 'coherent var', ut_.var(), 'theory .5A^2', 0.5*A_**2, 'random var', rnd.var(), 'turb var', 0.64)
fr, S1 = welch(u-U0, fs=fs_, nperseg=2**14); fr2, S2 = welch(rnd, fs=fs_, nperseg=2**14)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); m = tt < 0.3
ax[0].plot(tt[m]*1e3, u[m], 'k-', lw=0.7, label='measured $u$'); ax[0].plot(tt[m]*1e3, (U0+ut_)[m], 'r--', label=r'phase average $U+\tilde u$')
ax[0].set_xlabel('$t$ (ms)'); ax[0].set_ylabel('$u$ (m/s)'); ax[0].legend(fontsize=8, loc='upper right'); ax[0].set_xlim(0, 300); ax[0].set_ylim(5, 16)
ax[1].loglog(fr[1:], S1[1:], 'k-', lw=0.8, label='full signal'); ax[1].loglog(fr2[1:], S2[1:], 'r--', lw=0.8, label='random part $u^\\prime$'); ax[1].axvline(f0, color='b', ls='-.', lw=0.7); ax[1].axvline(1/(2*np.pi*TI), color='g', ls=':', lw=1)
ax[1].set_xlabel('$f$ (Hz)'); ax[1].set_ylabel('PSD (m$^2$/s$^2$/Hz)'); ax[1].legend(fontsize=8, loc='lower left'); ax[1].set_xlim(1, 1000)
sv(fig, 'ch12_more2_urans', params=dict(f0=f0, A=A_, TI=TI))
# ---------- E: eddy viscosity profile ----------
def chan(Ret, A=26.0, n=40000):
    yp = np.concatenate([np.linspace(0, 5, 2000, endpoint=False), np.geomspace(5, Ret, n)]); eta = yp/Ret; T = 1-eta
    l = Ret*(0.14-0.08*(1-eta)**2-0.06*(1-eta)**4)*(1-np.exp(-yp/A)); g = 2*T/(1+np.sqrt(1+4*l**2*T)); return yp, g, T
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for Rt, c_, ls in zip((550, 2000, 10000), 'krb', ['-', '--', '-.']):
    yp, g, T = chan(Rt); nt = T/np.maximum(g, 1e-12)-1; nt[0] = 0
    ax[0].loglog(yp[1:], np.maximum(nt[1:], 1e-9), c_+ls, label=r'$\mathrm{Re}_\tau=%d$' % Rt); ax[1].plot(yp[1:]/Rt, nt[1:]/Rt, c_+ls)
    i = np.argmax(nt); print('E near-wall slope', np.polyfit(np.log(yp[(yp>1)&(yp<4)]), np.log(nt[(yp>1)&(yp<4)]), 1)[0]) if Rt==550 else None; print('E Rt', Rt, 'max nut/nu', nt[i], 'at y/d', yp[i]/Rt, 'nut/(u_tau d)', nt[i]/Rt, 'kappa/4', 0.41/4)
yy = np.linspace(0, 1, 100); ax[1].plot(yy, 0.41*yy*(1-yy), 'g:', lw=1.8, label=r'$\kappa(y/\delta)(1-y/\delta)$')
ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel(r'$\nu_t/\nu$'); ax[0].legend(fontsize=8, loc='upper left'); ax[0].set_xlim(1, 1e4); ax[0].set_ylim(1e-4, 3e3); ax[1].set_xlabel(r'$y/\delta$'); ax[1].set_ylabel(r'$\nu_t/(u_\tau\delta)$'); ax[1].legend(fontsize=8, loc='lower center')
sv(fig, 'ch12_more2_nut', params=dict(model='damped Nikuradse mixing length'))
# ---------- F: SST limiter ----------
a1, bs = 0.31, 0.09
r = np.linspace(0, 1, 300)  # S/omega
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(r, r, 'r--', label=r'$k$--$\omega$: $-\overline{u^\prime v^\prime}/k=S/\omega$'); ax[0].plot(r, np.minimum(r, a1), 'k-', label=r'SST: $\min(S/\omega,a_1)$')
ax[0].axvline(np.sqrt(bs), color='b', ls='-.', lw=0.8); ax[0].set_xlabel(r'$S/\omega$'); ax[0].set_ylabel(r'$-\overline{u^\prime v^\prime}/k$'); ax[0].legend(fontsize=8, loc='lower right'); ax[0].set_xlim(0, 0.7); ax[0].set_ylim(0, 0.7)
pe = np.linspace(0.5, 3, 200); sw = np.sqrt(bs*pe); ax[1].plot(pe, np.minimum(sw, a1)/sw, 'k-'); ax[1].set_xlabel(r'$\mathcal{P}/\varepsilon$'); ax[1].set_ylabel(r'$\nu_t^{SST}/\nu_t^{k\omega}$ (with $F_2=1$)'); ax[1].axvline(1, color='b', ls='-.', lw=0.8); ax[1].set_ylim(0.5, 1.05)
sv(fig, 'ch12_more2_sst', params=dict(a1=a1, beta_star=bs))
for pr in (1, 1.5, 2, 3): sw_ = np.sqrt(bs*pr); print('F P/eps', pr, 'S/w', sw_, 'ratio', min(sw_, a1)/sw_)
