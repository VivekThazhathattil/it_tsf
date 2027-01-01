import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
LS = fs.LS; rng = np.random.default_rng(5)
N = 64; kk = np.fft.fftfreq(N, 1/N); KX, KY, KZ = np.meshgrid(kk, kk, kk, indexing='ij'); K2 = KX**2+KY**2+KZ**2; Km = np.sqrt(K2); K2s = np.where(K2 == 0, 1, K2)
kp = 4.0; Et = lambda k: k**4*np.exp(-2*(k/kp)**2)
Et_norm = Et(np.arange(0.01, 60, 0.01)).sum()*0.01; A = 1.0/Et_norm  # total KE = 1 (m2/s2)
def make(weight=None):
    g = [np.fft.fftn(rng.standard_normal((N, N, N))) for _ in range(3)]
    amp = np.sqrt(A*Et(Km)*N**3/(4*np.pi*K2s))*(Km > 0)
    if weight is not None: amp = amp*weight
    uh = [amp*gi for gi in g]; kv = [KX, KY, KZ]; dv = sum(kv[i]*uh[i] for i in range(3))/K2s
    uh = [uh[i]-kv[i]*dv for i in range(3)]
    u = [np.fft.ifftn(c).real for c in uh]; return [np.fft.fftn(c) for c in u], u
uh, u = make()
KE_phys = 0.5*sum((c**2).mean() for c in u)
# correct shell spectrum: E_shell(n) = sum over shell of 0.5*|uh/N^3|^2
e3 = 0.5*sum(np.abs(c/N**3)**2 for c in uh); sh = np.floor(Km+0.5).astype(int)
nsh = sh.max()+1; Esh = np.bincount(sh.ravel(), e3.ravel(), nsh); cnt = np.bincount(sh.ravel(), minlength=nsh)
print('Q1 KE phys %.12f  shells sum %.12f' % (KE_phys, Esh.sum()))
kq = np.arange(nsh); tgt = A*Et(kq)  # target E(k)*dk with dk=1 (midpoint)
for n in [1, 2, 3, 4, 6, 8, 16, 24]: print('kappa=%2d  modes=%5d  4pi k^2=%7.1f  shell/target=%.3f' % (n, cnt[n], 4*np.pi*n*n, Esh[n]/tgt[n]))
expd = np.bincount(sh.ravel(), (A*Et(Km)/(4*np.pi*K2s)*(Km > 0)).ravel(), nsh)
for n in [1, 2, 4, 8, 16]: print('kappa=%d shell/expected-discrete=%.3f' % (n, Esh[n]/expd[n]))
wrong_fft = Esh*N**6; wrong_4pi = Esh*4*np.pi*kq**2; wrong_half = Esh*0.5
print('wrong ratios at kappa=4: noscale %.3g, x4pik2 %.3g, half %.3g' % (wrong_fft[4]/Esh[4], wrong_4pi[4]/Esh[4], 0.5))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3)); m = slice(1, 31)
ax[0].loglog(kq[m], tgt[m], 'k', label=r'target $E(\kappa)\Delta\kappa$'); ax[0].loglog(kq[m], Esh[m], 'ro', mfc='none', label='shell sum (correct)')
ax[0].loglog(kq[m], wrong_4pi[m], 'b', ls='-.', label=r'times $4\pi\kappa^2$ (wrong)'); ax[0].loglog(kq[m], Esh[m]/(4*np.pi*kq[m]**2), 'm', ls=':', label=r'divided by $4\pi\kappa^2$ (wrong)')
ax[0].set_ylim(1e-6, 1e3); ax[0].set_xlabel(r'$\kappa$ (box units)'); ax[0].set_ylabel('shell energy'); ax[0].legend(loc='upper right', fontsize=7)
ax[1].plot(kq[1:25], Esh[1:25]/expd[1:25], 'ko-', ms=3, label='shell sum / discrete expectation'); ax[1].plot(kq[1:25], Esh[1:25]/tgt[1:25], 'b-.', label='shell sum / continuous target'); ax[1].plot(kq[1:25], cnt[1:25]/(4*np.pi*kq[1:25]**2), 'r--s', ms=3, label=r'modes in shell / $4\pi\kappa^2$')
ax[1].axhline(1, color='0.6', lw=0.6); ax[1].set_ylim(0, 3.5); ax[1].set_xlim(0, 25); ax[1].set_xlabel(r'$\kappa$'); ax[1].set_ylabel('ratio'); ax[1].legend(loc='upper right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch13_more5_shell', params=dict(N=N, kp=kp))
# ---- Q3 dissipation definitions
nu = 0.01
def dissip(uh):
    kv = [KX, KY, KZ]; g = [[np.fft.ifftn(1j*kv[j]*uh[i]).real for j in range(3)] for i in range(3)]  # g[i][j]=du_i/dx_j
    S2 = sum(((g[i][j]+g[j][i])/2)**2 for i in range(3) for j in range(3)).mean()
    om = [g[2][1]-g[1][2], g[0][2]-g[2][0], g[1][0]-g[0][1]]; W2 = sum((o**2).mean() for o in om)
    P = sum((g[i][j]**2).mean() for i in range(3) for j in range(3)); i11 = (g[0][0]**2).mean()
    return 2*nu*S2, nu*W2, nu*P, 15*nu*i11
print('Q3 iso: eps(2nuSS)=%.6f nuW2=%.6f pseudo=%.6f 15nu<u1,1^2>=%.6f' % dissip(uh))
w = 1+4*KX**2/K2s; uha, ua = make(weight=w)
r = dissip(uha); print('aniso: %.6f %.6f %.6f %.6f  ratio15/eps=%.3f' % (*r, r[3]/r[0]))
r0 = dissip(uh); 
for s in range(4):
    uhs, _ = make(); rr = dissip(uhs); print('iso seed %d ratio 15nu u11^2/eps=%.3f' % (s, rr[3]/rr[0]))
# anisotropic variants: weight along x vs along z
res = []
for name, wt in [('isotropic', None), ('x-weighted', 1+4*KX**2/K2s), ('z-weighted', 1+4*KZ**2/K2s)]:
    ss = []
    for s in range(6):
        uhs, _ = make(wt); rr = dissip(uhs); ss.append(rr[3]/rr[0])
    res.append((name, np.mean(ss), np.std(ss))); print(name, 'mean %.3f std %.3f' % (np.mean(ss), np.std(ss)))
fig, ax = plt.subplots(figsize=(4.6, 3.3)); ax.bar(range(3), [r[1] for r in res], yerr=[r[2] for r in res], color=['0.4', 'r', 'b'], capsize=3)
ax.axhline(1, color='k', lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels([r[0] for r in res]); ax.set_ylabel(r'$15\nu\langle(\partial_1u_1)^2\rangle/\varepsilon$')
fig.tight_layout(); fs.save(fig, 'ch13_more5_dissip', params=dict(N=N, nu=nu))
# ---- Q2 2D turbulence (set ALL=1 to rerun)
if os.environ.get('ALL'):
  pass
  n2 = 128; k1 = np.fft.fftfreq(n2, 1/n2); KX2, KY2 = np.meshgrid(k1, k1, indexing='ij'); K22 = KX2**2+KY2**2; K22s = np.where(K22 == 0, 1, K22); mask = (np.abs(KX2) < n2/3) & (np.abs(KY2) < n2/3)
  nu2 = 2e-4; ph = rng.uniform(0, 2*np.pi, (n2, n2))
  Km2 = np.sqrt(K22); amp = np.where((Km2 > 0), np.sqrt(Km2/(1+(Km2/8)**6*0+1))*np.exp(-(Km2/12)**2), 0)  # vorticity amplitude
  wh = amp*np.exp(1j*ph)*mask; w0 = np.fft.ifft2(wh).real; wh = np.fft.fft2(w0/np.sqrt((w0**2).mean()))*mask   # omega_rms = 1
  def rhs(wh):
      ps = wh/K22s; ux = np.fft.ifft2(1j*KY2*ps).real; uy = np.fft.ifft2(-1j*KX2*ps).real
      wx = np.fft.ifft2(1j*KX2*wh).real; wy = np.fft.ifft2(1j*KY2*wh).real
      return -np.fft.fft2(ux*wx+uy*wy)*mask-nu2*K22*wh
  def diag(wh):
      uhk = (np.abs(wh)/n2**2)**2/K22s; E = 0.5*uhk.sum(); Z = 0.5*(np.abs(wh)/n2**2).__pow__(2).sum()
      kE = (Km2*0.5*uhk).sum()/E; return E, Z, kE
  dt = 0.004; T = 60; t = 0; rec = []; snaps = {}
  E0, Z0, _ = diag(wh); sp = lambda wh: np.bincount(np.floor(Km2+0.5).astype(int).ravel(), (0.5*(np.abs(wh)/n2**2)**2/K22s).ravel())
  snaps[0] = sp(wh).copy()
  for i in range(int(T/dt)):
      k1_ = rhs(wh); k2_ = rhs(wh+0.5*dt*k1_); k3_ = rhs(wh+0.5*dt*k2_); k4_ = rhs(wh+dt*k3_); wh = wh+dt/6*(k1_+2*k2_+2*k3_+k4_); t += dt
      if i % 50 == 0: rec.append((t,)+diag(wh))
      for ts in (20, 60):
          if abs(t-ts) < dt/2: snaps[ts] = sp(wh).copy()
  rec = np.array(rec); print('Q2 E0=%.4f Z0=%.4f ; t=60: E/E0=%.3f Z/Z0=%.3f kE0=%.2f kE60=%.2f  Z/E-> sqrt = %.2f -> %.2f' % (E0, Z0, rec[-1, 1]/E0, rec[-1, 2]/Z0, rec[0, 3], rec[-1, 3], np.sqrt(Z0/E0), np.sqrt(rec[-1, 2]/rec[-1, 1])))
  fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
  ax[0].plot(rec[:, 0], rec[:, 1]/E0, 'k', label=r'energy $E/E_0$'); ax[0].plot(rec[:, 0], rec[:, 2]/Z0, 'r', ls='--', label=r'enstrophy $Z/Z_0$'); ax[0].plot(rec[:, 0], rec[:, 3]/rec[0, 3], 'b', ls='-.', label=r'energy centroid $k_E/k_{E0}$')
  ax[0].set_xlabel(r'$t\,\omega_{rms}(0)$'); ax[0].set_ylabel('ratio to initial value'); ax[0].legend(loc='center right', fontsize=8)
  for (ts, c, l) in zip([0, 20, 60], 'krb', LS): ax[1].loglog(np.arange(1, 50), snaps[ts][1:50], c, ls=l, label=r'$t=%d$' % ts)
  ax[1].set_xlabel(r'$\kappa$'); ax[1].set_ylabel(r'$E(\kappa)$ (shell sum)'); ax[1].legend(loc='lower left'); ax[1].set_ylim(1e-8, 1)
  fig.tight_layout(); fs.save(fig, 'ch13_more5_2d', params=dict(n=n2, nu=nu2, T=T))
print('fjortoft fractions', (16-4)/(16-1))
# ---- Q4 restricted Euler
def f(s): Q, R = s; return np.array([-3*R, 2*Q*Q/3])
def traj(s0, tmax=30., dt=1e-3):
    s = np.array(s0, float); out = [s.copy()]; t = 0
    while t < tmax and np.abs(s).max() < 1e3:
        k1 = f(s); k2 = f(s+0.5*dt*k1); k3 = f(s+0.5*dt*k2); k4 = f(s+dt*k3); s = s+dt/6*(k1+2*k2+2*k3+k4); t += dt; out.append(s.copy())
    return np.array(out), t
fig, ax = plt.subplots(figsize=(4.8, 3.6)); Rr = np.linspace(-3, 3, 200); Qd = -(27*Rr**2/4)**(1/3); ax.plot(Rr, Qd, 'k', lw=1.8, label=r'$D=0$')
cols = ['r', 'b', 'g', 'm', 'c']
for (s0, c, l) in zip([(-1, 0), (1, 0.5), (1, -1), (-0.5, -0.8), (-2, 1.0)], cols, LS+LS):
    tr, tt = traj(s0); D0 = s0[0]**3+27*s0[1]**2/4; Dend = tr[-1, 0]**3+27*tr[-1, 1]**2/4
    print('start', s0, 'D0=%.4f Dend=%.4f  stop t=%.3f  end=%s' % (D0, Dend, tt, np.round(tr[-1], 1)))
    ax.plot(tr[:, 1], tr[:, 0], c, ls=l, label='start $(R,Q)=(%.1f,%.1f)$' % (s0[1], s0[0]))
ax.set_xlim(-3, 3); ax.set_ylim(-3, 3); ax.set_xlabel('$R$ (1/s$^3$)'); ax.set_ylabel('$Q$ (1/s$^2$)'); ax.legend(loc='upper right', fontsize=6)
fig.tight_layout(); fs.save(fig, 'ch13_more5_qr', params=dict(note='restricted Euler')); 
