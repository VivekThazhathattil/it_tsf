"""Burgers demos for comp2 (ch29/ch13): linear vs nonlinear transfer, triad counts, backscatter fraction."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt, itertools
def run(N, nu, u0, tend, dt, c=None, force=None, rng=None, sample=None):
    x = 2*np.pi*np.arange(N)/N; k = np.fft.fftfreq(N, 1/N); m = np.abs(k) < N/3
    uh = np.fft.fft(u0(x))*m
    def rhs(uh, fh):
        if c is None:
            u = np.fft.ifft(uh).real; nl = -0.5j*k*np.fft.fft(u*u)*m
        else: nl = -1j*k*c*uh
        return nl - nu*k**2*uh + fh
    t = 0; out = []; fh = 0
    while t < tend - 1e-12:
        if force is not None: fh = force(x, k, m, t)
        k1 = rhs(uh, fh); k2 = rhs(uh+.5*dt*k1, fh); k3 = rhs(uh+.5*dt*k2, fh); k4 = rhs(uh+dt*k3, fh)
        uh = uh + dt/6*(k1+2*k2+2*k3+k4); t += dt
        if sample and int(round(t/dt)) % sample[0] == 0: out.append(np.fft.ifft(uh).real.copy())
    return uh, out, x, k
# ---- A: two modes, nonlinear vs linear
N = 256; u0 = lambda x: np.sin(3*x) + np.sin(5*x)
uhN, _, x, k = run(N, 1e-3, u0, 0.3, 2e-4)
uhL, _, _, _ = run(N, 1e-3, u0, 0.3, 2e-4, c=1.0)
EN = 0.5*np.abs(uhN/N)**2*2; EL = 0.5*np.abs(uhL/N)**2*2
print("t=0.3 mode energies (k=1..14) nonlinear:", np.round(EN[1:15], 5)); print("linear   :", np.round(EL[1:15], 5))
print("mode energy initial: 0.25 each at k=3,5 (0.5*(1/2)^2*2)")
# ---- B: triad counts in 2D integer wavevectors
S = {(1, 0), (-1, 0), (0, 1), (0, -1)}
def gen(S):
    new = set(S)
    for a, b in itertools.product(S, S): new.add((a[0]+b[0], a[1]+b[1])); new.add((a[0]-b[0], a[1]-b[1]))
    return new
cur = S
for g in range(1, 4):
    cur = gen(cur); mx = max(np.hypot(*q) for q in cur)
    print(f"2D start (+-1,0),(0,+-1) after {g} rounds: {len(cur)} wavevectors, max |k|={mx:.2f}, smallest nonzero |k|={min(np.hypot(*q) for q in cur if q!=(0,0)):.2f}")
S = {8, 9, -8, -9}; c1 = gen({(q, 0) for q in S}); print("1D k=8,9 -> round1 magnitudes:", sorted({abs(q[0]) for q in c1}))
# ---- C: backscatter fraction in forced Burgers
N = 2048; nu = 2e-3; rng = np.random.default_rng(1); ph = rng.uniform(0, 2*np.pi, 2)
state = {'ph': ph}
def force(x, k, m, t):
    state['ph'] = state['ph'] + 0.05*rng.standard_normal(2)*np.sqrt(1e-3)*10
    f = 1.5*np.sin(x+state['ph'][0]) + 1.0*np.sin(2*x+state['ph'][1]); return np.fft.fft(f)*m
dt = 2e-4
uh, snaps, x, k = run(N, nu, lambda x: np.sin(x), 6.0, dt, force=force, sample=(250,))
uh, snaps, x, k = run(N, nu, lambda x: np.fft.ifft(uh).real, 0.0, dt) if False else (uh, snaps, x, k)
snaps = snaps[len(snaps)//2:]
res = {}
for Dl in [0.4, 0.2, 0.1, 0.05]:
    G = np.exp(-k**2*Dl**2/24); fr = []; mP = []; epsl = []
    for u in snaps:
        uhh = np.fft.fft(u); ub = np.fft.ifft(G*uhh).real; u2b = np.fft.ifft(G*np.fft.fft(u*u)).real
        tau = u2b-ub**2; dub = np.fft.ifft(1j*k*G*uhh).real; Pi = -0.5*tau*dub
        fr.append(np.mean(Pi < 0)); mP.append(Pi.mean()); epsl.append(nu*np.mean(np.fft.ifft(1j*k*uhh).real**2))
    res[Dl] = (np.mean(fr), np.mean(mP), np.mean(epsl)); print(f"Delta={Dl}: backscatter area fraction={np.mean(fr):.3f}, <Pi>={np.mean(mP):.4f}, <eps>={np.mean(epsl):.4f}, ratio={np.mean(mP)/np.mean(epsl):.3f}")
# ---- figure: A
fig, ax = plt.subplots()
ax.semilogy(k[1:15], EN[1:15]+1e-12, 'ko-', ms=4, label='Burgers (nonlinear)')
ax.semilogy(k[1:15], EL[1:15]+1e-12, 'rs--', ms=4, label='linear advection')
ax.set_xlabel('wavenumber $k$'); ax.set_ylabel('modal energy of mode $k$'); ax.set_ylim(1e-7, 1); ax.legend(loc='upper right')
fs.save(fig, 'ch29_comp_nonlin', params=dict(N=256, nu=1e-3, t=0.3, modes=(3, 5)))
