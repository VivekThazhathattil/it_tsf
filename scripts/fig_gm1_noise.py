"""gm1 (GM4): Stuart-Landau oscillator with additive noise as a phenomenological model of a turbulent-wake shedding mode."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
rng = np.random.default_rng(3)
import scipy.linalg as la
def lam1(D, sig=0.05, l=1.0, n=1500, R=1.0):
    # slowest decay rate of <A*(0)A(tau)>: lowest eigenvalue of the m=1 backward operator b h'+D(h''+h'/r-h/r^2), b=sig r-l r^3
    h = R/n; r = h*np.arange(1, n); b = sig*r-l*r**3; L = np.diag(-2*D/h**2-D/r**2)
    i = np.arange(n-2); L[i+1, i] = (D/h**2-D/(2*h*r)-b/(2*h))[1:]; L[i, i+1] = (D/h**2+D/(2*h*r)+b/(2*h))[:-1]
    return -np.max(la.eigvals(L).real)
sig, l, om = 0.05, 1.0, 2*np.pi*0.2            # time unit D/U, St=0.2
dt, M = 0.005, 4000
def run(D, T=300.0, Tc=100.0, lagmax=60.0):
    A = 0.2*(rng.standard_normal(M)+1j*rng.standard_normal(M)); n = int(T/dt); nc = int(Tc/dt)
    nl = int(lagmax/dt); ref = None; C = np.zeros(nl//20+1, complex); rr = []
    for i in range(n):
        A = (A+dt*((sig-l*np.abs(A)**2)*A)+np.sqrt(2*D*dt)*(rng.standard_normal(M)+1j*rng.standard_normal(M)))*np.exp(1j*om*dt)   # exact rotation (Euler would add spurious growth)
        if i == nc: ref = A.copy(); Cn = 0
        if i >= nc and (i-nc) % 20 == 0 and (i-nc) <= nl: C[(i-nc)//20] = np.mean(np.conj(ref)*A)
        if i > n//2 and i % 400 == 0: rr.append(np.abs(A))
    return np.concatenate(rr), C
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); res = {}
for j, D in enumerate([2e-4, 2e-3]):
    r, C = run(D); rg = np.linspace(1e-3, 0.8, 400); p = rg*np.exp((sig*rg**2/2-l*rg**4/4)/D); p /= np.trapezoid(p, rg)
    ax[0].hist(r, bins=50, density=True, histtype='step', color='kr'[j], ls='-', lw=1.0, label=f'simulation, $D={D:g}$')
    ax[0].plot(rg, p, color='kr'[j], ls='--', label='Fokker--Planck' if j == 0 else None)
    tau = np.arange(len(C))*20*dt; r0sq = sig/l; Dphi = D/r0sq
    ax[1].semilogy(tau, np.abs(C)/np.abs(C[0]), color='kr'[j], ls='-', label=f'simulation, $D={D:g}$')
    lm = lam1(D); ax[1].semilogy(tau, np.exp(-lm*tau), color='kr'[j], ls='--', lw=0.9, label='$e^{-\\Lambda\\tau}$ (eigenvalue)' if j == 0 else None)
    m = (tau > 20)&(tau < 60); fit = -np.polyfit(tau[m], np.log(np.abs(C[m])), 1)[0]
    print(f'D={D}: mean r sim {r.mean():.4f}, FP {np.trapezoid(rg*p, rg):.4f}; D_phi pred {Dphi:.4f}, fitted decay of |C| {fit:.4f}; deterministic r0={np.sqrt(sig/l):.4f}; eigenvalue Lambda {lm:.5f}; Q=om/(2 Lambda)={om/(2*lm):.1f}')
ax[0].set_xlabel('amplitude $|A|$'); ax[0].set_ylabel('probability density'); ax[0].legend(fontsize=7)
ax[1].set_xlabel('lag $\\tau$ (convective time units $D/U$)'); ax[1].set_ylabel('$|C(\\tau)|/C(0)$'); ax[1].legend(fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch32_gm_noise', params=dict(sigma=sig, l=l, St=0.2, dt=dt, M=M))
