"""ch12 round 4: rotation (RSM vs k-eps), Burgers a priori test, grid-convergence study, kappa/B sensitivity, quadratic constitutive relation."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
k_, r_, b_, c_, m_, g_ = 'k', 'r', 'b', 'c', 'm', 'g'; LS = fs.LS
# ---------- 1 rotation
C1, C2, Ce1, Ce2 = 1.8, 0.6, 1.44, 1.92
eps_ijk = np.zeros((3, 3, 3)); eps_ijk[0, 1, 2] = eps_ijk[1, 2, 0] = eps_ijk[2, 0, 1] = 1; eps_ijk[0, 2, 1] = eps_ijk[2, 1, 0] = eps_ijk[1, 0, 2] = -1
def rhs_rsm(t, q, S, Om):
    R = np.array([[q[0], q[3], 0], [q[3], q[1], 0], [0, 0, q[2]]]); e = q[4]; k = 0.5*np.trace(R)
    dUdx = np.zeros((3, 3)); dUdx[0, 1] = S   # dU_i/dx_j
    P = -(R@dUdx.T + dUdx@R)                   # P_ij=-R_ik dU_j/dx_k - R_jk dU_i/dx_k
    Om_v = np.array([0, 0, Om]); G = -2*(np.einsum('k,ikm,jm->ij', Om_v, eps_ijk, R) + np.einsum('k,jkm,im->ij', Om_v, eps_ijk, R))
    Pk = 0.5*np.trace(P); dR = P + G - C1*e/k*(R-2/3*k*np.eye(3)) - C2*(P-2/3*Pk*np.eye(3)) - 2/3*e*np.eye(3)
    de = e/k*(Ce1*Pk - Ce2*e); return [dR[0, 0], dR[1, 1], dR[2, 2], dR[0, 1], de]
def run(S, Om, T=60):
    k0 = 1.5; q0 = [1.0, 1.0, 1.0, 0.0, S*k0/6.]
    sol = solve_ivp(rhs_rsm, [0, T/S], q0, args=(S, Om), rtol=1e-9, atol=1e-13, dense_output=True, method='LSODA')
    t = np.linspace(0.6*T/S, T/S, 200); q = sol.sol(t); k = 0.5*(q[0]+q[1]+q[2]); return t, q, k
print('1 rotation (S=1)')
ratios = np.linspace(-0.6, 0.8, 57); lam = []; Pe = []
for Om in ratios:
    t, q, k = run(1.0, Om); lam.append(np.polyfit(t, np.log(k), 1)[0]); Pe.append(-q[3][-1]/q[4][-1])
lam = np.array(lam); Pe = np.array(Pe)
for Om in (-0.5, -0.25, 0, 0.1, 0.25, 0.4, 0.5, 0.75): j = np.argmin(abs(ratios-Om)); print('  Om/S %.2f' % ratios[j], 'lam/S %.4f' % lam[j], 'P/eps %.3f' % Pe[j])
pos = ratios[lam > 0.01]; print(' growth window (lam>0.01):', pos.min(), pos.max(), 'max lam', lam.max(), 'at', ratios[np.argmax(lam)])
Cmu = 0.09; Pr_ = (Ce2-1)/(Ce1-1); lam_ke = (Pr_-1)/np.sqrt(Pr_/Cmu); print(' k-eps P/eps', Pr_, 'lambda/S', lam_ke, 'Sk/eps', np.sqrt(Pr_/Cmu))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
ax[0].plot(ratios, lam, k_, label='RSM (Rotta + IP)'); ax[0].axhline(lam_ke, color=r_, ls=LS[1], label='$k$--$\\varepsilon$'); ax[0].axhline(0, color='0.6', lw=0.8); ax[0].set_xlabel('$\\Omega/S$'); ax[0].set_ylabel('late-time growth rate of $k$, $\\lambda/S$'); ax[0].legend(fontsize=8, loc='center right')
ax[1].plot(ratios, Pe, k_, label='RSM'); ax[1].axhline(Pr_, color=r_, ls=LS[1], label='$k$--$\\varepsilon$'); ax[1].set_xlabel('$\\Omega/S$'); ax[1].set_ylabel('$\\mathcal{P}/\\varepsilon$ at late time'); ax[1].legend(fontsize=8, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch12_more4_rotation', params=dict(C1=C1, C2=C2, Ce1=Ce1, Ce2=Ce2, Cmu=Cmu))
# G_ij symbolic check
import sympy as sp
a, b2, c2, d2, Om = sp.symbols('a b c d Omega')
R = sp.Matrix([[a, d2, 0], [d2, b2, 0], [0, 0, c2]]); G = sp.zeros(3, 3)
for i in range(3):
    for j in range(3):
        G[i, j] = -2*Om*sum(int(eps_ijk[i, 2, m])*R[j, m] + int(eps_ijk[j, 2, m])*R[i, m] for m in range(3))
print(' G_ij =', G.tolist())
# ---------- 2 Burgers a priori
print('2 Burgers')
N = 4096; Lx = 2*np.pi; x = np.arange(N)*Lx/N; kx = np.fft.rfftfreq(N, 1/N); nu = 5e-4
rng = np.random.default_rng(12); kk = np.arange(1, N//2+1)
uh = np.zeros(N//2+1, complex); sel = kk <= 40; uh[1:][sel] = kk[sel]**(-1.0)*np.exp(2j*np.pi*rng.random(sel.sum()))
u = np.fft.irfft(uh, N); u = 0.6*u/u.std()
dealias = (kx < N/3).astype(float)
def nl(uh_): u_ = np.fft.irfft(uh_, N); return -0.5j*kx*np.fft.rfft(u_*u_)*dealias
uh = np.fft.rfft(u); dt = 4e-4; E1 = np.exp(-nu*kx**2*dt/2); E2 = E1**2
def step(uh):
    k1 = nl(uh); k2 = nl(E1*(uh+dt/2*k1)); k3 = nl(E1*uh+dt/2*k2); k4 = nl(E2*uh+dt*E1*k3)
    return E2*uh+dt/6*(E2*k1+2*E1*(k2+k3)+k4)
Delta = Lx/32; Gf = np.exp(-kx**2*Delta**2/24)
snaps = []; nsteps = int(2.5/dt)
for n in range(nsteps):
    uh = step(uh)
    if n > int(1.0/dt) and n % 250 == 0:
        u_ = np.fft.irfft(uh, N); ub = np.fft.irfft(Gf*uh, N); ub2 = np.fft.irfft(Gf*np.fft.rfft(u_*u_), N); ubx = np.fft.irfft(1j*kx*Gf*uh, N)
        snaps.append((ub, ub2-ub*ub, ubx))
print(' snapshots', len(snaps), 'max|u|', np.abs(u_).max(), 'rms', u_.std())
tau = np.concatenate([s[1] for s in snaps]); sx = np.concatenate([s[2] for s in snaps]); Pi = -tau*sx
Cs2 = 0
mod = lambda C: -2*(C*Delta)**2*np.abs(sx)*sx
Cfit = np.sqrt(np.mean(Pi)/np.mean(2*Delta**2*np.abs(sx)*sx**2)); tm = mod(Cfit)
print(' mean SGS dissipation true', Pi.mean(), 'model (fitted C_s=%.3f)' % Cfit, (-tm*sx).mean(), 'correlation tau, tau_model', np.corrcoef(tau, tm)[0, 1], 'backscatter fraction true', np.mean(Pi < 0), 'model', np.mean(-tm*sx < 0))
nb = 300; edges = np.quantile(sx, np.linspace(0, 1, nb+1)); idx = np.clip(np.searchsorted(edges, sx)-1, 0, nb-1)
cm = np.array([tau[idx == i].mean() for i in range(nb)]); tau_c = cm[idx]; R2 = 1-np.var(tau-tau_c)/np.var(tau)
bs = np.sum(np.maximum(-Pi, 0))/np.sum(np.abs(Pi)); print(' energy-weighted backscatter share of |Pi|', bs, 'net/forward', Pi.sum()/np.sum(np.maximum(Pi, 0)))
print(' conditional-mean R^2', R2, ' linear (Smagorinsky shape) R^2', np.corrcoef(tau, tm)[0, 1]**2, ' tau rms', tau.std())
# mutual information tau;sx in bits (equal-probability bins)
nbm = 12; e1 = np.quantile(sx, np.linspace(0, 1, nbm+1)); e2 = np.quantile(tau, np.linspace(0, 1, nbm+1)); H, _, _ = np.histogram2d(sx, tau, bins=[e1, e2]); Pj = H/H.sum(); pm = Pj.sum(1, keepdims=True)*Pj.sum(0, keepdims=True)
MI = np.sum(Pj[Pj > 0]*np.log2(Pj[Pj > 0]/pm[Pj > 0])); print(' MI bits (12x12 equiprobable bins, %d samples)' % len(sx), MI, 'max log2 12 =', np.log2(12))
perm = rng.permutation(len(sx)); H0, _, _ = np.histogram2d(sx, tau[perm], bins=[e1, e2]); P0 = H0/H0.sum(); print(' shuffled MI (bias)', np.sum(P0[P0 > 0]*np.log2(P0[P0 > 0]/pm[P0 > 0])))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3)); s0 = snaps[len(snaps)//2]; xs = x/np.pi
ax[0].plot(xs, s0[0], k_); ax[0].set_xlabel('$x/\\pi$'); ax[0].set_ylabel('$\\bar u$')
a2 = ax[0].twinx(); a2.plot(xs, s0[1], r_, ls=LS[1]); a2.set_ylabel('$\\tau$ (red dashed)'); a2.tick_params(axis='y', colors='r')
sub = rng.choice(len(sx), 6000, replace=False); ax[1].plot(sx[sub], tau[sub], '.', color='0.7', ms=2); xs_ = np.linspace(sx.min(), sx.max(), 300)
ax[1].plot(0.5*(edges[1:]+edges[:-1]), cm, k_, lw=1.4, label='conditional mean $\\langle\\tau|\\bar u_x\\rangle$'); ax[1].plot(xs_, mod(Cfit)[0]*0+(-2*(Cfit*Delta)**2*np.abs(xs_)*xs_), r_, ls=LS[1], label='Smagorinsky (fitted)')
ax[1].set_xlabel('$\\partial_x\\bar u$'); ax[1].set_ylabel('$\\tau$'); ax[1].legend(fontsize=8, loc='lower left'); ax[1].set_xlim(np.quantile(sx, 0.002), np.quantile(sx, 0.998)); ax[1].set_ylim(np.quantile(tau, 0.002), np.quantile(tau, 0.998))
fig.tight_layout(); fs.save(fig, 'ch12_more4_apriori', params=dict(N=N, nu=nu, Delta=Delta))
# ---------- 3 grid convergence
print('3 grid convergence')
Ret = 550.; kap, Ap = 0.41, 26.
def solve(N, beta=3.0):
    s_ = np.linspace(0, 1, N+1); y = Ret*np.tanh(beta*s_)/np.tanh(beta); yf = 0.5*(y[1:]+y[:-1]); dy = np.diff(y)
    U = np.zeros(N+1); lf = kap*yf*(1-np.exp(-yf/Ap))
    vol = np.zeros(N+1); vol[1:N] = yf[1:]-yf[:-1]; vol[N] = y[N]-yf[N-1]; rhs = vol/Ret; rhs[0] = 0
    for it in range(400):
        w = (1+lf**2*np.abs(np.diff(U)/dy))/dy
        d0 = np.ones(N+1); d0[1:N] = w[:-1]+w[1:]; d0[N] = w[-1]
        dl = -w.copy(); du = -w.copy(); du[0] = 0
        Un = spsolve(diags([d0, dl, du], [0, -1, 1], format='csc'), rhs)
        if np.max(abs(Un-U)) < 1e-11: U = Un; break
        U = Un if it < 30 else 0.5*(U+Un)
    return np.sum(0.5*(U[1:]+U[:-1])*dy)/Ret, U, y, y[1]
res = {}
for N in (20, 40, 80, 160, 320, 640, 1280, 2560, 5120): res[N] = solve(N); print(' N', N, 'Ub+', res[N][0], 'first cell y+', res[N][3])
f1, f2, f3 = res[80][0], res[40][0], res[20][0]; p = np.log((f2-f3)/(f1-f2))/np.log(2) if False else np.log(abs((f3-f2)/(f2-f1)))/np.log(2)
print(' observed order from 20/40/80', p); 
for trio in ((40, 80, 160), (80, 160, 320), (160, 320, 640), (320, 640, 1280), (640, 1280, 2560)):
    fc, fm, ff = [res[n][0] for n in trio]; pp = np.log(abs((fc-fm)/(fm-ff)))/np.log(2); fext = ff+(ff-fm)/(2**pp-1); gci = 1.25*abs((ff-fm)/ff)/(2**pp-1)
    print('  grids', trio, 'p', pp, 'Richardson ext', fext, 'GCI fine %', 100*gci, 'true err of fine vs N=5120', ff-res[5120][0], 'rel %', 100*(ff-res[5120][0])/res[5120][0])
Ns = np.array([20, 40, 80, 160, 320, 640, 1280]); err = np.array([res[n][0]-res[5120][0] for n in Ns])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
ax[0].loglog(Ns, abs(err)/res[5120][0], 'o-', color='k', label='$|U_b^+-U_b^+(N=5120)|/U_b^+$'); ax[0].loglog(Ns, abs(err[-1])/res[5120][0]*(Ns/1280.)**-2, color=r_, ls=LS[1], label='slope $-2$')
ax[0].set_xlabel('number of cells $N$'); ax[0].set_ylabel('relative error'); ax[0].legend(fontsize=8, loc='lower left')
for N, col, ls in [(20, k_, LS[0]), (80, r_, LS[1]), (640, b_, LS[2])]: ax[1].semilogx(res[N][2][1:], res[N][1][1:], color=col, ls=ls, label='$N=%d$' % N)
ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel('$U^+$'); ax[1].legend(fontsize=8, loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch12_more4_grid', params=dict(Re_tau=Ret, beta=3.0, kappa=kap, A=Ap))
# ---------- 4 sensitivity of friction to kappa, B
print('4 sensitivity')
def Cf_of(Reb, kap, B):
    Ub = lambda Rt: (np.log(Rt)-1)/kap+B
    Rt = brentq(lambda Rt: 2*Ub(Rt)*Rt-Reb, 5, 1e6); return Rt, Ub(Rt), 2/Ub(Rt)**2
Reb = 4e4; base = Cf_of(Reb, 0.41, 5.2); print(' base', base)
tab = []
for lab, kp, B in [('kappa 0.39', 0.39, 5.2), ('kappa 0.43', 0.43, 5.2), ('B 5.0', 0.41, 5.0), ('B 5.4', 0.41, 5.4)]+[('kappa %.2f, B adj.' % kp, kp, 5.2+np.log(100)*(1/0.41-1/kp)) for kp in (0.39, 0.43)]:
    out = Cf_of(Reb, kp, B); print(' ', lab, 'B=%.3f' % B, 'Re_tau %.1f' % out[0], 'Ub+ %.3f' % out[1], 'Cf %.5f' % out[2], 'dCf %.2f%%' % (100*(out[2]/base[2]-1))); tab.append((lab, out))
Rebs = np.logspace(3.5, 6, 40)
fig, ax = plt.subplots(figsize=(4.8, 3.2))
for lab, kp, B, col, ls in [('$\\kappa=0.39$, $B=5.2$', 0.39, 5.2, r_, LS[1]), ('$\\kappa=0.43$, $B=5.2$', 0.43, 5.2, b_, LS[2]), ('$\\kappa=0.39$, $B$ matched at $y^+=100$', 0.39, 5.2+np.log(100)*(1/0.41-1/0.39), c_, LS[3])]:
    ax.semilogx(Rebs, [100*(Cf_of(R, kp, B)[2]/Cf_of(R, 0.41, 5.2)[2]-1) for R in Rebs], color=col, ls=ls, label=lab)
ax.axhline(0, color='0.6', lw=0.8); ax.set_xlabel('$Re_b=2\\delta U_b/\\nu$'); ax.set_ylabel('change of $C_f$ (\\%)'); ax.set_ylim(-9, 16); ax.legend(fontsize=8, loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch12_more4_sens', params=dict(ref='kappa=0.41,B=5.2'))
# ---------- 5 quadratic constitutive relation
print('5 quadratic')
uu, vv, ww, uvs = 4.0, 0.8, 1.4, -1.0; kt = 0.5*(uu+vv+ww); b11, b22, b33, b12 = uu/(2*kt)-1/3, vv/(2*kt)-1/3, ww/(2*kt)-1/3, uvs/(2*kt); St = kt/(-uvs)
print(' k', kt, 'S tau', St, 'b', b11, b22, b33, b12)
Cm = -b12*2/St; be2 = (b11-b22)/St**2; be13 = -b33*1.5/(St/2)**2
print(' C_mu_eff', Cm, 'beta2', be2, 'beta1+beta3', be13, '; linear Cmu=0.09 gives b12', -0.09*St/2)
fig, ax = plt.subplots(figsize=(5.0, 3.2)); lab = ['$b_{11}$', '$b_{22}$', '$b_{33}$', '$b_{12}$']; xx = np.arange(4); w = 0.27
ax.bar(xx-w, [b11, b22, b33, b12], w, color='0.3', label='log-layer ratio 4:0.8:1.4'); ax.bar(xx, [0, 0, 0, -0.09*St/2], w, color='w', edgecolor='r', hatch='//', label='linear, $C_\\mu=0.09$')
ax.bar(xx+w, [b11, b22, b33, b12], w, color='w', edgecolor='b', hatch='\\\\', label='quadratic (fitted)')
ax.set_xticks(xx); ax.set_xticklabels(lab); ax.axhline(0, color='k', lw=0.6); ax.set_ylabel('anisotropy $b_{ij}$'); ax.legend(fontsize=8, loc='upper right')
fig.tight_layout(); fs.save(fig, 'ch12_more4_quad', params=dict(ratio='4:0.8:1.4', uv=-1))
