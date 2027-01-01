"""wk3 item 35: pressure from velocity snapshots (2-D periodic turbulence, spectral): Poisson from one snapshot, momentum equation from three snapshots, noise; and the pointwise mutual information between p and a local velocity-gradient invariant."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
N = 64; Lb = 2*np.pi; k = np.fft.fftfreq(N, 1/N); KX, KY = np.meshgrid(k, k, indexing='ij'); K2 = KX**2 + KY**2; K2i = np.where(K2 == 0, 0, 1/np.where(K2 == 0, 1, K2))
mask = (np.abs(KX) < N/3) & (np.abs(KY) < N/3); nu = 2e-3; rho = 1.0
D = lambda fh, KK: np.fft.ifft2(1j*KK*fh).real
def vel(wh): ph = wh*K2i; return np.fft.ifft2(1j*KY*ph).real, np.fft.ifft2(-1j*KX*ph).real
def rhs(wh): u, v = vel(wh); return -np.fft.fft2(u*D(wh, KX) + v*D(wh, KY))*mask - nu*K2*wh
def step(wh, dt): k1 = rhs(wh); k2 = rhs(wh + .5*dt*k1); k3 = rhs(wh + .5*dt*k2); k4 = rhs(wh + dt*k3); return wh + dt/6*(k1 + 2*k2 + 2*k3 + k4)
def field(seed):
    r = np.random.default_rng(seed); wh = (r.normal(size=(N, N)) + 1j*r.normal(size=(N, N)))*np.exp(-K2/(2*6.**2))*(K2 > 0)*mask
    w = np.fft.ifft2(wh).real; w /= w.std(); return np.fft.fft2(w)*(np.sqrt(1.5)/ 1.0)
def pressure_poisson(uh, vh):   # uh, vh Fourier coefficients of velocity; lap p = -rho (u_i,j u_j,i)
    ux, uy, vx, vy = D(uh, KX), D(uh, KY), D(vh, KX), D(vh, KY); rhsP = -rho*(ux**2 + 2*uy*vx + vy**2); return np.fft.ifft2(-np.fft.fft2(rhsP)*K2i).real
def pressure_momentum(um, u0, up, vm, v0, vp, dtau):   # three snapshots: a = (u+ - u-)/(2 dtau) + u.grad u, then lap p = div(-rho a + mu lap u)
    out = []
    uh, vh = np.fft.fft2(u0), np.fft.fft2(v0)
    ax = (up - um)/(2*dtau) + u0*D(uh, KX) + v0*D(uh, KY); ay = (vp - vm)/(2*dtau) + u0*D(vh, KX) + v0*D(vh, KY)
    fx = -rho*ax + rho*nu*np.fft.ifft2(-K2*uh).real; fy = -rho*ay + rho*nu*np.fft.ifft2(-K2*vh).real
    div = D(np.fft.fft2(fx), KX) + D(np.fft.fft2(fy), KY); return np.fft.ifft2(-np.fft.fft2(div)*K2i).real
def relerr(p, pt): p = p - p.mean(); pt = pt - pt.mean(); return np.sqrt(np.mean((p - pt)**2)/np.mean(pt**2))
wh = field(1); dts = 0.002; 
for _ in range(int(2.0/dts)): wh = step(wh, dts)
u0, v0 = vel(wh); ptrue = pressure_poisson(np.fft.fft2(u0), np.fft.fft2(v0))
print('u_rms', u0.std(), 'p_rms', ptrue.std(), 'eddy turnover ~', 1/ (np.sqrt(np.mean(D(np.fft.fft2(u0), KX)**2)))) 
rng = np.random.default_rng(5); deltas = np.array([0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2]); noises = [0, 0.01, 0.05]
res = {}
snap = {}
wmm = wh.copy(); 
for dl in deltas:
    wm = wh.copy(); 
    for _ in range(int(round(dl/0.001))): wm = step(wm, -0.001)   # backward in time (inviscid-reversible approx: use negative dt on full equation incl. viscosity)
    wp = wh.copy()
    for _ in range(int(round(dl/0.001))): wp = step(wp, 0.001)
    snap[dl] = (vel(wm), vel(wp))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for nz, c, ls, mk in zip(noises, ['k', 'r', 'b'], ['-', '--', '-.'], ['o', 's', '^']):
    eB = []; eA = []
    for dl in deltas:
        (um, vm), (up, vp) = snap[dl]; sc = nz*u0.std(); rr = lambda a: a + sc*np.random.default_rng(1).normal(size=a.shape) if sc > 0 else a
        n1 = [rr(a) for a in (u0, v0)]; nm = [np.random.default_rng(2).normal(size=u0.shape)*sc + um, np.random.default_rng(3).normal(size=u0.shape)*sc + vm]; npp = [np.random.default_rng(4).normal(size=u0.shape)*sc + up, np.random.default_rng(6).normal(size=u0.shape)*sc + vp]
        eB.append(relerr(pressure_momentum(nm[0], n1[0], npp[0], nm[1], n1[1], npp[1], dl), ptrue))
    ax[0].loglog(deltas, eB, color=c, ls=ls, marker=mk, ms=3, label='noise $%g$' % nz)
    sc = nz*u0.std(); 
    nu_, nv_ = u0 + sc*np.random.default_rng(1).normal(size=u0.shape), v0 + sc*np.random.default_rng(2).normal(size=u0.shape)
    res[nz] = (relerr(pressure_poisson(np.fft.fft2(nu_), np.fft.fft2(nv_)), ptrue), eB)
ax[0].set_xlabel(r'snapshot spacing $\Delta t$'); ax[0].set_ylabel('relative rms error of $p$'); ax[0].legend(fontsize=8, loc='upper right')
# panel b: pointwise MI p vs Q over many fields
def mi(a, c, B=16):
    h, _, _ = np.histogram2d(a, c, bins=B); p = h/h.sum(); px = p.sum(1, keepdims=True); py = p.sum(0, keepdims=True); m = p > 0; return np.sum(p[m]*np.log2(p[m]/(px @ py)[m]))
P = []; Q = []
for sd in range(60):
    w = field(100 + sd); 
    for _ in range(int(0.5/0.005)): w = step(w, 0.005)
    u, v = vel(w); uh, vh = np.fft.fft2(u), np.fft.fft2(v); P.append(pressure_poisson(uh, vh).ravel()); ux, uy, vx = D(uh, KX), D(uh, KY), D(vh, KX); Q.append((-(ux**2 + uy*vx)).ravel())
P = np.concatenate(P); Q = np.concatenate(Q)
Bs = [4, 8, 16, 32, 64]; mis = [mi(P, Q, B) for B in Bs]; hp = lambda B: (lambda h: -np.sum((h/h.sum())[h > 0]*np.log2((h/h.sum())[h > 0])))(np.histogram(P, B)[0])
ax[1].plot(Bs, mis, 'ko-', label=r'$I(p;Q)$ at one point'); ax[1].plot(Bs, [hp(B) for B in Bs], 'r--s', label=r'$H(p)$'); ax[1].set_xscale('log', base=2); ax[1].set_xlabel('bins per variable'); ax[1].set_ylabel('bit'); ax[1].legend(fontsize=8, loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch23_wk_pressure', params=dict(N=N, nu=nu))
print('Poisson (1 snapshot) rel err by noise', {k: round(v[0], 4) for k, v in res.items()})
for nz in noises: print('momentum 3 snapshots, noise', nz, np.round(res[nz][1], 4))
print('MI(p;Q)', dict(zip(Bs, np.round(mis, 3))), 'H(p)', [round(hp(B), 2) for B in Bs], 'corr(p,Q)', np.corrcoef(P, Q)[0, 1], 'deltas', deltas)
