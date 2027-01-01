import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
LS = fs.LS; rng = np.random.default_rng(11)
# ---- Q1 Burgers LES spectra
nu = 2e-2; Tend = 1.5; Mens = 12
PH = rng.uniform(0, 2*np.pi, (Mens, 6))
def ic(x, m=0): return sum(1.2/kk*np.sin(kk*x+PH[m, kk-1]) for kk in range(1, 7))
def spec_rhs_factory(N, dealias):
    k = np.fft.fftfreq(N, 1/N); kmax = N//2 if dealias == 'galerkin' else N//3
    m = (np.abs(k) <= (N//3 if dealias == '23' else N//2-1))
    def rhs(uh):
        if dealias == 'galerkin':  # 3/2 padding
            M = 3*N//2; up = np.zeros(M, complex); up[:N//2] = uh[:N//2]; up[-N//2:] = uh[-N//2:]; u = np.fft.ifft(up)*M
            nl = np.fft.fft(u*u)/M; nlh = np.zeros(N, complex); nlh[:N//2] = nl[:N//2]; nlh[-N//2:] = nl[-N//2:]
            nlh = nlh*m
        else:
            u = np.fft.ifft(uh).real*N if False else np.fft.ifft(uh)*N; nlh = np.fft.fft(u*u)/N*m
        return -0.5j*k*nlh-nu*k**2*uh, k
    return rhs, m
def run_spec(N, mode, T=Tend, dt=None, mem=0):
    x = np.arange(N)*2*np.pi/N; uh = np.fft.fft(ic(x, mem))/N; rhs, m = spec_rhs_factory(N, mode)
    uh = uh*m; dt = dt or 0.4*(2*np.pi/N)/1.5; n = int(np.ceil(T/dt)); dt = T/n
    for _ in range(n):
        k1 = rhs(uh)[0]; k2 = rhs(uh+0.5*dt*k1)[0]; k3 = rhs(uh+0.5*dt*k2)[0]; k4 = rhs(uh+dt*k3)[0]; uh = uh+dt/6*(k1+2*k2+2*k3+k4)
    return uh
t0 = time.time(); Nd = 1024
ED = sum(0.5*np.abs(run_spec(Nd, '23', dt=5e-4, mem=m))**2 for m in range(Mens))/Mens; print('DNS done %.1fs' % (time.time()-t0))
def Ek(uh, N): return 0.5*np.abs(uh)**2
kq = np.arange(1, 65)
N = 128; h = 2*np.pi/N; x = np.arange(N)*h
def run_fd(model, Cs=0.17, order=2, T=Tend, mem=0):
    u = ic(x, mem); dt = 0.3*h/1.5; n = int(np.ceil(T/dt)); dt = T/n
    def D1(f): return (np.roll(f, -1)-np.roll(f, 1))/(2*h) if order == 2 else (8*(np.roll(f, -1)-np.roll(f, 1))-(np.roll(f, -2)-np.roll(f, 2)))/(12*h)
    def rhs(u):
        conv = (u*D1(u)+D1(u*u)/1.0*0.5*1.0/1.0*1.0)/2*0+ (1/3)*(u*D1(u)+D1(u*u)); nue = nu*np.ones(N)
        if model: nue = nue+(Cs*h)**2*np.abs(D1(u))
        flux = nue*(np.roll(u, -1)-u)/h; visc = (flux-np.roll(flux, 1))/h
        # eddy viscosity on faces approximated by cell values average
        nf = 0.5*(nue+np.roll(nue, -1)); flux = nf*(np.roll(u, -1)-u)/h; visc = (flux-np.roll(flux, 1))/h
        return -conv+visc
    for _ in range(n):
        k1 = rhs(u); k2 = rhs(u+0.5*dt*k1); k3 = rhs(u+0.5*dt*k2); k4 = rhs(u+dt*k3); u = u+dt/6*(k1+2*k2+2*k3+k4)
    return np.fft.fft(u)/N
def ens(f): return sum(0.5*np.abs(f(m))**2 for m in range(Mens))/Mens
ES = ens(lambda m: run_spec(N, 'galerkin', dt=0.4*h/1.5, mem=m)); EF = ens(lambda m: run_fd(False, mem=m)); EF4 = ens(lambda m: run_fd(False, order=4, mem=m)); EM = ens(lambda m: run_fd(True, mem=m))
edges = np.array([1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 65]); kc = np.sqrt(edges[:-1]*(edges[1:]-1))
def band(Eall): return np.array([Eall[a:b].sum()/(b-a) for a, b in zip(edges[:-1], edges[1:])])
bD = band(ED); res = {}
for name, uh in [('spectral, no model', ES), ('FD2, no model', EF), ('FD4, no model', EF4), ('FD2 + Smagorinsky', EM)]:
    r = band(uh)/bD; res[name] = r
    print('%-20s band ratios: %s | total ratio %.3f' % (name, np.round(r, 2), uh[1:64].sum()/ED[1:64].sum()))
print('band centres', np.round(kc, 1)); print('DNS band E', bD)
print('dissipation of DNS (nu sum k^2 2E)= %.4f ; LES total-energy ratio uses sum' % (nu*2*np.sum(np.arange(len(ED))[1:2000]**2*ED[1:2000])))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].loglog(kc, bD, 'k', marker='o', ms=3, label='DNS ($1024$ modes, 12 members)')
for (name, c, l) in zip(res, 'rbcm', LS[1:]): ax[0].loglog(kc, res[name]*bD, c, ls=l, label=name)
ax[0].set_ylim(1e-7, 1); ax[0].set_xlabel(r'$k$ (band centre)'); ax[0].set_ylabel(r'band-averaged $E(k)$ (m$^2$/s$^2$)'); ax[0].legend(loc='lower left', fontsize=7)
for (name, c, l) in zip(res, 'rbcm', LS[1:]): ax[1].semilogx(kc, res[name], c, ls=l, marker='o', ms=3, label=name)
ax[1].axhline(1, color='k', lw=0.8); ax[1].set_ylim(0.3, 2); ax[1].set_xlabel(r'$k$ (band centre)'); ax[1].set_ylabel(r'$E_{LES}/E_{DNS}$ (band-averaged)')
fig.tight_layout(); fs.save(fig, 'ch15_more5_spectra', params=dict(nu=nu, T=Tend, N_les=N, N_dns=Nd, members=Mens))

# ---- Q2 Poisson cost and compatibility
print('Q2')
def poisson(N):
    k = np.fft.fftfreq(N, 1/N); kx, ky, kz = np.meshgrid(k, k, np.fft.rfftfreq(N, 1/N), indexing='ij'); k2 = kx**2+ky**2+kz**2; k2[0, 0, 0] = 1
    f = rng.standard_normal((N, N, N)); f -= f.mean(); t0 = time.perf_counter(); fh = np.fft.rfftn(f)/(-k2); fh[0, 0, 0] = 0; p = np.fft.irfftn(fh, s=(N, N, N)); return time.perf_counter()-t0
tm = {}
for N in [32, 64, 128, 192]:
    poisson(N); tm[N] = min(poisson(N) for _ in range(3)); print('N=%3d  %.4f s  per point %.1f ns' % (N, tm[N], tm[N]/N**3*1e9))
Nf = np.array(list(tm)); print('slope of log t vs log N^3: %.2f' % np.polyfit(np.log(Nf**3), np.log(list(tm.values())), 1)[0])
n = 100; xx = (np.arange(n)+0.5)/n; f = rng.standard_normal(n); f -= f.mean(); f0 = f+2.0
Lap = (np.diag(-2*np.ones(n))+np.diag(np.ones(n-1), 1)+np.diag(np.ones(n-1), -1)); Lap[0, 0] = -1; Lap[-1, -1] = -1; Lap *= n**2   # Neumann 1D
for name, ff in [('compatible', f), ('mean 2.0', f0)]:
    sol = np.linalg.lstsq(Lap, ff, rcond=None)[0]; print(name, 'best residual ||Lp-f||/||f|| = %.3e  (||f||=%.2f)' % (np.linalg.norm(Lap@sol-ff)/np.linalg.norm(ff), np.linalg.norm(ff)))
print('mean of f0 = %.3f ; mean of residual = %.3f' % (f0.mean(), (Lap@np.linalg.lstsq(Lap, f0, rcond=None)[0]-f0).mean()))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].loglog(Nf, [tm[N] for N in Nf], 'ko-', label='measured (numpy FFT)'); ax[0].loglog(Nf, tm[Nf[0]]*(Nf/Nf[0])**3*np.log(Nf**3)/np.log(Nf[0]**3), 'r--', label=r'$\propto N^3\log N^3$'); ax[0].set_xlabel('$N$ (points per direction)'); ax[0].set_ylabel('time of one Poisson solve (s)'); ax[0].legend(loc='upper left'); ax[0].set_xticks(Nf); ax[0].set_xticklabels([str(n) for n in Nf]); ax[0].minorticks_off()
sol0 = np.linalg.lstsq(Lap, f0, rcond=None)[0]; ax[1].plot(xx, f0, 'k', label=r'right-hand side $f$ (mean $2$)'); ax[1].plot(xx, Lap@sol0, 'r', ls='--', label=r'$\partial_x^2p$ of the best solution'); ax[1].set_xlabel('$x$'); ax[1].set_ylabel('value'); ax[1].legend(loc='upper right', fontsize=8); ax[1].set_ylim(-5, 8)
fig.tight_layout(); fs.save(fig, 'ch15_more5_poisson', params=dict(N=list(map(int, Nf)), note='timings are machine dependent'))
# ---- Q3 wall-normal viscous time-step limit
print('Q3')
Ret = 1000.; nuw = 1.0  # wall units: nu=1, u_tau=1, delta=Ret
for Ny, gam in [(128, 2.0), (192, 2.2), (256, 2.5)]:
    j = np.arange(Ny+1); y = (np.tanh(gam*(2*j/Ny-1))/np.tanh(gam)+1)/2*2*Ret; yi = y[1:-1]; hm = y[1:-1]-y[:-2]; hp = y[2:]-y[1:-1]
    Lm = np.zeros((Ny-1, Ny-1))
    for i in range(Ny-1):
        Lm[i, i] = -2/(hm[i]*hp[i]) 
        if i > 0: Lm[i, i-1] = 2/(hm[i]*(hm[i]+hp[i]))
        if i < Ny-2: Lm[i, i+1] = 2/(hp[i]*(hm[i]+hp[i]))
    lam = np.abs(np.linalg.eigvals(Lm)).max(); dtv3 = 2.51/lam; dtv4 = 2.78/lam
    print('Ny=%d gamma=%.1f y1+=%.3f dy+_max=%.1f  lambda_max+=%.3g  dt+_visc RK3=%.4f  RK4=%.4f' % (Ny, gam, y[1], np.diff(y).max(), lam, dtv3, dtv4))
Ny, gam = 192, 2.2; j = np.arange(Ny+1); y = (np.tanh(gam*(2*j/Ny-1))/np.tanh(gam)+1)/2*2*Ret
print('advective: dx+=40, U+max=24 -> dt+ = 1.0*40/24 = %.2f (CFL 1); dz+=15 spanwise w+~3' % (40/24))
# explicit vs ratio vs y1+
ys = np.array([0.1, 0.25, 0.5, 1, 2, 4]); dtv = 2.51/(4/ys**2*1.0)*0+2.51*(ys**2)/4
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
mk = (y <= Ret)&(y > 0); ax[0].plot(y[mk], np.gradient(y)[mk], 'k'); ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'local spacing $\Delta y^+$'); ax[0].set_xscale('log'); ax[0].set_yscale('log')
yy = np.logspace(-1, 1, 50); ax[1].loglog(yy, 2.51*yy**2/4, 'k', label=r'$\Delta t^+_{\rm visc}\approx2.51\,\Delta y_1^{+2}/4$ (RK3)'); ax[1].axhline(40/24, color='r', ls='--', label='advective limit (CFL $=1$, $\Delta x^+=40$)')
ax[1].set_xlabel(r'first spacing $\Delta y_1^+$'); ax[1].set_ylabel(r'$\Delta t^+$'); ax[1].legend(loc='lower right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch15_more5_viscdt', params=dict(Ret=Ret, Ny=Ny, gam=gam))
# ---- Q4 Lund rescaling
r = np.linspace(1, 2.5, 100); fig, ax = plt.subplots(figsize=(4.8, 3.3))
for (n_, c, l) in zip([0.25, 0.2], 'kr', LS): ax.plot(r, r**(n_/2), c, ls=l, label=r'$C_f\propto Re_\theta^{-%.2f}$' % n_)
ax.set_xlabel(r'$\theta_{rec}/\theta_{in}$'); ax.set_ylabel(r'$\gamma=u_{\tau,in}/u_{\tau,rec}$'); ax.legend(loc='upper left', fontsize=11)
fig.tight_layout(); fs.save(fig, 'ch15_more5_lund', params=dict(note='gamma=(theta_rec/theta_in)^(n/2)'))
print('Q4 gamma for x ratio 1.5: theta ratio %.3f gamma %.4f' % (1.5**0.8, 1.5**(0.8/8)))
