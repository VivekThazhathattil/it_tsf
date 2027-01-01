"""nb9: GOY shell model forced at an intermediate shell: small-scale turbulence with weak large scales (ch29)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
N, lam, eps_g = 22, 2.0, 0.5; k = lam**np.arange(N); nu = 2e-7
kp = np.concatenate([[0, 0], k, [0, 0]])  # padded wavenumbers
def nl(u):
    up = np.concatenate([[0, 0], u, [0, 0]]).conj()  # conj of padded, index n -> n+2
    n = np.arange(2, N+2)
    return 1j*(kp[n]*up[n+1]*up[n+2] - eps_g*kp[n-1]*up[n-1]*up[n+1] - (1-eps_g)*kp[n-2]*up[n-1]*up[n-2])
# check: inviscid, unforced energy conservation
rng = np.random.default_rng(1); u = (rng.standard_normal(N)+1j*rng.standard_normal(N))*k**(-1/3.)*1e-3
def rk4(u, dt, f=None, L=None):
    E = np.exp(-L*dt/2) if L is not None else 1.0; E2 = E*E
    F = lambda v: nl(v) + (f if f is not None else 0)
    a = F(u); b = F(E*(u+0.5*dt*a)); c = F(E*u+0.5*dt*b); d = F(E2*u+dt*E*c)
    return E2*u + dt/6*(E2*a+2*E*(b+c)+d)
E0 = np.sum(np.abs(u)**2); v = u.copy()
for i in range(20000): v = rk4(v, 1e-4)
print('energy drift (inviscid, 2 time units):', abs(np.sum(np.abs(v)**2)-E0)/E0)
def run(nf, T, dt, fa, seed=2):
    rng = np.random.default_rng(seed); u = (rng.standard_normal(N)+1j*rng.standard_normal(N))*1e-3*k**(-1/3.); f = np.zeros(N, complex); f[nf] = fa*(1+1j)
    L = nu*k**2; acc = np.zeros(N); nacc = 0; epsd = 0.
    ns = int(T/dt)
    for i in range(ns):
        u = rk4(u, dt, f, L)
        if i > ns//4 and i % 20 == 0:
            acc += np.abs(u)**2; nacc += 1; epsd += np.sum(L*np.abs(u)**2)
    return acc/nacc, epsd/nacc
nf = 8; T = 400; dt = 2e-3
Ek, eps_d = run(nf, T, dt, 5e-3)
Ek_f, eps_f = run(0, T, dt, 5e-3)   # forcing at the largest scale for comparison
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'notes', 'onenote', 'nb9_shell.npz'), Ek=Ek, Ek_f=Ek_f)
fig, ax = plt.subplots(1, 2, figsize=(8.8, 3.3))
n = np.arange(N)
ax[0].loglog(k, Ek/k, 'ko-', ms=3, label='forced at $n_f=%d$' % nf); ax[0].loglog(k, Ek_f/k, 'rs--', ms=3, label='forced at $n=0$')
kk = k[3:14]; kk = k[nf+1:14]; ax[0].loglog(kk, 1.5*Ek[nf+1]/k[nf+1]*(kk/k[nf+1])**(-5/3.), 'b:', label='$k^{-5/3}$')
ax[0].axvline(k[nf], color='0.6', ls=':'); ax[0].set_ylim(1e-18, 1e-1); ax[0].set_xlim(0.8, 3e6); ax[0].set_xlabel('$k_n=2^n$'); ax[0].set_ylabel('$\\langle|u_n|^2\\rangle/k_n$'); ax[0].legend(loc='lower left'); ax[0].text(0.03, 0.92, '(a)', transform=ax[0].transAxes)
ax[1].semilogy(n, Ek*k**0, 'ko-', ms=3, label='forced at $n_f=%d$' % nf); ax[1].semilogy(n, Ek_f, 'rs--', ms=3, label='forced at $n=0$'); ax[1].axvline(nf, color='0.6', ls=':'); ax[1].set_ylim(1e-14, 1e0)
ax[1].set_xlabel('shell $n$'); ax[1].set_ylabel('$\\langle|u_n|^2\\rangle$'); ax[1].legend(loc='upper right'); ax[1].text(0.03, 0.08, '(b)', transform=ax[1].transAxes)
fig.tight_layout(); fs.save(fig, 'ch29_note_shell', params=dict(N=N, nu=nu, nf=nf, T=T, dt=dt, f=5e-3))
print('dissipation', eps_d, eps_f)
for nn in range(0, 16): print(nn, '%.3e %.3e' % (Ek[nn], Ek_f[nn]))
print('energy in shells below nf / total (forced at nf):', Ek[:nf].sum()/Ek.sum(), ' ratio of u_n^2 at n=0 to u_nf^2:', Ek[0]/Ek[nf])
