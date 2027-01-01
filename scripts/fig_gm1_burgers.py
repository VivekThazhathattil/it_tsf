"""gm1: Fourier-Galerkin vs POD-Galerkin for periodic viscous Burgers u_t+u u_x=nu u_xx on [0,2pi)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
N, nu, T, dt = 256, 0.05, 3.0, 0.002
x = 2*np.pi*np.arange(N)/N; k = np.fft.rfftfreq(N, 1/N)
def dx(u): return np.fft.irfft(1j*k*np.fft.rfft(u), N)
def dxx(u): return np.fft.irfft(-k**2*np.fft.rfft(u), N)
def rhs_full(u): return -u*dx(u)+nu*dxx(u)
def rk4(f, a, dt, n, save=1):
    out = [a.copy()]
    for i in range(n):
        k1 = f(a); k2 = f(a+dt/2*k1); k3 = f(a+dt/2*k2); k4 = f(a+dt*k3); a = a+dt/6*(k1+2*k2+2*k3+k4)
        if (i+1) % save == 0: out.append(a.copy())
    return np.array(out)
n = int(round(T/dt)); sv = 10
def full(u0): return rk4(rhs_full, u0, dt, n, sv)            # (nt, N)
w = 2*np.pi/N                                                 # quadrature weight: <f,g>=w sum fg
Utr = full(np.sin(x)); Ute = full(np.sin(x)+0.5*np.sin(2*x)); nt = len(Utr)
# POD of training snapshots (no mean removal: u has zero mean by symmetry)
U, S, Vt = np.linalg.svd(Utr.T*np.sqrt(w), full_matrices=False); Phi = U/np.sqrt(w)   # <phi_i,phi_j>=delta
en = S**2/np.sum(S**2)
def rom(Phi_, a0, nsteps):
    def f(a): return Phi_.T@rhs_full(Phi_@a)*w
    return rk4(f, a0, dt, nsteps, sv)
def sines(r): return np.array([np.sin(j*x)/np.sqrt(np.pi) for j in range(1, r+1)]).T   # <.,.>=delta on [0,2pi)
def err(Phi_, U_ref):
    a = rom(Phi_, Phi_.T@U_ref[0]*w, n); R = a@Phi_.T
    if not np.all(np.isfinite(R)): return np.nan
    return np.sqrt(np.sum((R-U_ref)**2)/np.sum(U_ref**2))
rs = np.arange(1, 11); res = {}
for name, Ref in [('train', Utr), ('test', Ute)]:
    ef, ep, pf, pp = [], [], [], []
    for r in rs:
        Pp, Pf = Phi[:, :r], sines(r) if name == 'train' else None
        Pf = sines(r)
        ef.append(err(Pf, Ref)); ep.append(err(Pp, Ref))
        pf.append(np.sqrt(np.sum((Ref-(Ref@Pf*w)@Pf.T)**2)/np.sum(Ref**2))); pp.append(np.sqrt(np.sum((Ref-(Ref@Pp*w)@Pp.T)**2)/np.sum(Ref**2)))
    res[name] = dict(ef=np.array(ef), ep=np.array(ep), pf=np.array(pf), pp=np.array(pp))
    print(name, 'ROM err Fourier', np.round(ef, 4), '\n  ROM err POD', np.round(ep, 4), '\n  proj err F', np.round(pf, 4), '\n  proj err P', np.round(pp, 4))
print('POD energy fractions', np.round(en[:8], 5))
# Fourier modes ARE the POD of homogeneous data: random-shift ensemble
rng = np.random.default_rng(0); sh = rng.uniform(0, 2*np.pi, 400)
Ush = np.array([np.interp((x-s) % (2*np.pi), x, Utr[-1], period=2*np.pi) for s in sh])
Us, Ss, Vs = np.linalg.svd(Ush.T*np.sqrt(w), full_matrices=False)
ke = np.abs(np.fft.rfft(Us[:, :6].T/np.sqrt(w), axis=1)).argmax(axis=1); print('dominant wavenumber of POD modes of shift-ensemble', ke, 'energies', np.round(Ss[:6]**2/np.sum(Ss**2), 4))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].semilogy(rs, res['train']['pf'], 'o-', color='k', label='Fourier sines, projection')
ax[0].semilogy(rs, res['train']['pp'], 's--', color='r', label='POD, projection')
ax[0].semilogy(rs, res['test']['pf'], 'o-.', color='b', mfc='none', label='Fourier, test projection')
ax[0].semilogy(rs, res['test']['pp'], 's:', color='c', mfc='none', label='POD (trained on $\\sin x$), test projection')
ax[0].set_xlabel('number of modes $r$'); ax[0].set_ylabel('relative $L^2$ error'); ax[0].legend(fontsize=7, loc='lower left')
ax[1].semilogy(rs, res['train']['ef'], 'o-', color='k', label='Fourier ROM, training')
ax[1].semilogy(rs, res['train']['ep'], 's--', color='r', label='POD ROM, training')
ax[1].semilogy(rs, res['test']['ef'], 'o-.', color='b', mfc='none', label='Fourier ROM, test')
ax[1].semilogy(rs, res['test']['ep'], 's:', color='c', mfc='none', label='POD ROM, test')
ax[1].set_xlabel('number of modes $r$'); ax[1].set_ylabel('relative $L^2$ error of ROM'); ax[1].legend(fontsize=7, loc='lower left')
for a_ in ax: a_.set_ylim(1e-9, 1)
fig.tight_layout(); fs.save(fig, 'ch32_gm_burgers', params=dict(N=N, nu=nu, T=T, dt=dt))
