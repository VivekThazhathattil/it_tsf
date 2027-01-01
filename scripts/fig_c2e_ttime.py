"""Integral time scale: swept (fixed probe) vs co-moving probe in a random field with u'=0.5 m/s, L=0.1 m, U=10 m/s (ch13)."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(3)
L, up, U = 0.1, 0.5, 10.0; TL = L/up; dt = 1e-3; nst = 300000
Lb = 80*L; dk = 2*np.pi/Lb; k = dk*(np.arange(0, 790) + 0.5)   # midpoint rule: no hole at k=0; box 80L so the periodic revival lies at tau=0.8 s
S = (2*L/np.pi)/(1 + (k*L)**2); S = S/(S.sum()*dk)            # one-sided spectrum of exp(-r/L), int S dk = 1
sig = np.sqrt(S*dk)*up                    # rms of each cos mode amplitude
ph = np.exp(-1j*k*U*dt); a = np.exp(-dt/TL); b = np.sqrt(1 - a*a)
c = sig*(rng.standard_normal(k.size) + 1j*rng.standard_normal(k.size))
uf = np.empty(nst); um = np.empty(nst); w = np.ones(k.size, complex)
for n in range(nst):
    um[n] = c.real.sum(); uf[n] = (c*w).real.sum()
    w = w*ph
    c = a*c + b*sig*(rng.standard_normal(k.size) + 1j*rng.standard_normal(k.size))
def acf(x, m):
    x = x - x.mean(); f = np.fft.rfft(x, 2*x.size); r = np.fft.irfft(f*np.conj(f))[:m]
    return r/r[0]
m = 600; t = np.arange(m)*dt
rf, rm = acf(uf, m), acf(um, m)
Tf = 1/(1/TL + U/L)
cf = np.concatenate([[0], np.cumsum((rf[1:] + rf[:-1])/2)*dt]); cm = np.concatenate([[0], np.cumsum((rm[1:] + rm[:-1])/2)*dt])
print('rms', uf.std(), um.std(), 'T fixed sim', cf[30:100].mean(), 'theory', Tf, 'T comoving sim', cm[-1], 'theory', TL, 'L/U', L/U)
fig, (p, q) = plt.subplots(1, 2, figsize=(9.2, 3.4))
p.semilogx(t[1:], rf[1:], 'k-', label='fixed probe, $U=10$ m/s'); p.semilogx(t[1:], rm[1:], 'r--', label='co-moving probe')
p.semilogx(t[1:], np.exp(-t[1:]*(1/TL + U/L)), 'b:', label='theory (fixed)'); p.semilogx(t[1:], np.exp(-t[1:]/TL), 'c-.', label='theory (co-moving)')
p.set_xlabel('$\\tau$ (s)'); p.set_ylabel('$\\rho(\\tau)$'); p.set_ylim(-0.4, 1.05); p.legend(loc='lower center', ncol=2, fontsize=8, columnspacing=1.0, handlelength=1.8)
q.semilogx(t[1:], cf[1:]*1e3, 'k-', label='fixed probe'); q.semilogx(t[1:], cm[1:]*1e3, 'r--', label='co-moving probe')
q.axhline(L/U*1e3, color='b', ls=':', lw=1); q.axhline(TL*1e3, color='c', ls='-.', lw=1)
q.text(0.0013, 18, '$L/U=10$ ms', color='b'); q.text(0.0013, 208, '$L/u^\\prime=200$ ms', color='c'); q.set_ylim(-5, 230)
q.set_xlabel('$\\tau$ (s)'); q.set_ylabel('running integral of $\\rho$ (ms)'); q.legend(loc='center left', bbox_to_anchor=(0.0, 0.62))
fs.save(fig, 'ch13_c2_ttime', params=dict(L=L, up=up, U=U, dt=dt, nsteps=nst, modes=k.size, seed=3))
