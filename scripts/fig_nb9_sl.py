"""nb9: Stuart-Landau / Hopf, mean-flow saturation, frequency locking, flip-flop (ch27, ch30)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
# ---- Fig A: Hopf eigenvalue path and amplitude saturation
w0 = 1.0; mus = np.linspace(-0.5, 0.5, 101)
fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
ax[0].plot(mus, w0*np.ones_like(mus), 'k-'); ax[0].plot(mus, -w0*np.ones_like(mus), 'k-')
ax[0].plot([-0.5, 0.5], [0, 0], 'w'); ax[0].axvline(0, color='0.6', ls=':')
ax[0].annotate('', xy=(0.45, 1.0), xytext=(0.15, 1.0), arrowprops=dict(arrowstyle='->', color='r'))
ax[0].set_xlabel('$\\sigma=\\mathrm{Re}\\,\\lambda$'); ax[0].set_ylabel('$\\omega=\\mathrm{Im}\\,\\lambda$'); ax[0].set_ylim(-1.6, 1.6); ax[0].text(0.03, 0.92, '(a)', transform=ax[0].transAxes)
ax[0].text(-0.45, 0.2, 'stable', color='b'); ax[0].text(0.08, 0.2, 'unstable', color='r')
t = np.linspace(0, 60, 2000)
def r_of_t(mu, r0): # exact solution of dr/dt=mu r - r^3
    return np.sqrt(mu/((mu/r0**2 - 1)*np.exp(-2*mu*t) + 1))
for mu, ls, col in ((0.05, '-', 'k'), (0.15, '--', 'r'), (0.3, '-.', 'b')):
    for r0, lw in ((1e-3, 1.4), (1.2, 0.8)):
        ax[1].plot(t, r_of_t(mu, r0), color=col, ls=ls, lw=lw, label=('$\\mu=%.2f$' % mu) if r0 < 1 else None)
    ax[1].axhline(np.sqrt(mu), color=col, ls=':', lw=0.7)
ax[1].set_xlabel('$t$'); ax[1].set_ylabel('$|A|$'); ax[1].legend(loc='center right'); ax[1].text(0.03, 0.92, '(b)', transform=ax[1].transAxes)
mu = np.linspace(-0.3, 0.5, 400); ax[2].plot(mu[mu > 0], np.sqrt(mu[mu > 0]), 'k-', label='supercritical, stable')
ax[2].plot(mu[mu < 0], 0*mu[mu < 0], 'k-'); ax[2].plot(mu[mu > 0], 0*mu[mu > 0], 'k--', dashes=(3, 2))
ax[2].set_xlabel('$\\mu$'); ax[2].set_ylabel('limit-cycle amplitude $|A|$'); ax[2].text(0.03, 0.92, '(c)', transform=ax[2].transAxes)
ax[2].legend(loc='center left', bbox_to_anchor=(0.02, 0.6)); ax[2].axvline(0, color='0.6', ls=':')
fig.tight_layout(); fs.save(fig, 'ch27_note_hopfsat', params=dict(w0=w0, ell=1))
# ---- Fig B: mean-flow saturation model dA/dt=(s0-gM)A, dM/dt=-gam M+|A|^2
s0, g, gam = 0.2, 1.0, 0.5
f = lambda t, y: [(s0-g*y[1])*y[0], -gam*y[1]+y[0]**2]
tt = np.linspace(0, 120, 3000); sol = solve_ivp(f, [0, 120], [1e-4, 0.0], t_eval=tt, rtol=1e-10, atol=1e-14)
A, M = sol.y; sig = s0-g*M
fig, ax = plt.subplots(1, 3, figsize=(11, 3.1))
ax[0].semilogy(tt, A, 'k-', label='$|A|$ (wave amplitude)'); ax[0].semilogy(tt, np.maximum(M, 1e-8), 'r--', label='$M$ (mean-flow distortion)')
ax[0].axhline(np.sqrt(gam*s0/g), color='k', ls=':', lw=0.8); ax[0].set_ylim(1e-5, 2); ax[0].set_ylabel('amplitude'); ax[0].set_xlabel('$t$'); ax[0].legend(loc='lower right'); ax[0].text(0.03, 0.92, '(a)', transform=ax[0].transAxes)
ax[1].plot(tt, sig, 'b-'); ax[1].axhline(0, color='0.5', lw=0.8); ax[1].set_xlabel('$t$'); ax[1].set_ylabel('growth rate $\\sigma_0-gM$'); ax[1].text(0.6, 0.92, '(b)', transform=ax[1].transAxes)
ax[2].plot(M, A, 'k-'); ax[2].plot([s0/g], [np.sqrt(gam*s0/g)], 'ro'); ax[2].set_xlabel('$M$'); ax[2].set_ylabel('$|A|$'); ax[2].text(0.03, 0.92, '(c)', transform=ax[2].transAxes)
fig.tight_layout(); fs.save(fig, 'ch27_note_meanflow', params=dict(s0=s0, g=g, gam=gam))
print('saturated |A|', A[-1], 'theory', np.sqrt(gam*s0/g), 'M', M[-1], 'theory', s0/g, 'sigma_end', sig[-1], 'max A', A.max(), 'overshoot ratio', A.max()/np.sqrt(gam*s0/g))
# adiabatic limit gam>>s0: SL with l=g/gam
gam2 = 20.; sol2 = solve_ivp(lambda t, y: [(s0-g*y[1])*y[0], -gam2*y[1]+y[0]**2], [0, 120], [1e-4, 0], t_eval=tt, rtol=1e-10, atol=1e-14)
print('gam=20: A_end', sol2.y[0][-1], 'SL with l=g/gam:', np.sqrt(s0*gam2/g))
# ---- Fig C: frequency locking (Arnold tongue) of forced Stuart-Landau
mu = 0.2; Dets = np.linspace(-0.4, 0.4, 61); Fs = np.linspace(0.0, 0.16, 33)
Dg, Fg = np.meshgrid(Dets, Fs); z = 0.5*np.ones(Dg.shape, complex); Om = 1.0 + Dg  # forcing frequency; natural frequency 1
dt = 0.02; T1, T2 = 500, 500; nst1, nst2 = int(T1/dt), int(T2/dt)
def rhs(z, t): return (mu+1j)*z - np.abs(z)**2*z + Fg*np.exp(1j*Om*t)
def step(z, t):
    k1 = rhs(z, t); k2 = rhs(z+0.5*dt*k1, t+0.5*dt); k3 = rhs(z+0.5*dt*k2, t+0.5*dt); k4 = rhs(z+dt*k3, t+dt); return z+dt*(k1+2*k2+2*k3+k4)/6
for i in range(nst1): z = step(z, i*dt)
ph0 = np.angle(z); acc = np.zeros(z.shape)
for i in range(nst2):
    zn = step(z, (nst1+i)*dt); acc += np.angle(zn*np.conj(z)); z = zn
wobs = acc/T2; locked = np.abs(wobs-Om) < 2e-3
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.2))
ax[0].contourf(Dg, Fg, locked.astype(float), levels=[-0.5, 0.5, 1.5], colors=['w', '0.8'])
ax[0].plot(Dets, np.abs(Dets)*np.sqrt(mu), 'r--', label='Adler: $F=|\\Delta|\\sqrt{\\mu}$'); ax[0].set_xlim(-0.4, 0.4); ax[0].set_ylim(0, 0.16)
ax[0].set_xlabel('detuning $\\Delta=\\Omega-\\omega_0$'); ax[0].set_ylabel('forcing amplitude $F$'); ax[0].legend(loc='upper center'); ax[0].text(0.03, 0.92, '(a)', transform=ax[0].transAxes)
for j, col, ls in ((8, 'k', '-'), (16, 'r', '--'), (24, 'b', '-.')):
    ax[1].plot(Om[j], wobs[j], color=col, ls=ls, label='$F=%.2f$' % Fs[j])
ax[1].plot(Om[0], Om[0], 'c:', label='$\\omega_{\\rm obs}=\\Omega$'); ax[1].set_xlabel('forcing frequency $\\Omega$'); ax[1].set_ylabel('observed frequency $\\omega_{\\rm obs}$'); ax[1].legend(loc='upper left'); ax[1].text(0.85, 0.06, '(b)', transform=ax[1].transAxes)
fig.tight_layout(); fs.save(fig, 'ch27_note_lock', params=dict(mu=mu, dt=dt, T=[T1, T2]))
for j in (8, 16, 24):
    lk = Dets[locked[j]]; print('F=%.3f locked range' % Fs[j], (lk.min(), lk.max()) if len(lk) else None, 'Adler half-width', Fs[j]/np.sqrt(mu))
# ---- Fig D: flip-flop as noise-induced switching in a double well
rng = np.random.default_rng(3); sg = 0.45; dtt = 0.01; n = 2_000_000
x = np.empty(n); x[0] = 1.0; dW = rng.standard_normal(n-1)*np.sqrt(dtt)
for i in range(n-1): x[i+1] = x[i] + (x[i]-x[i]**3)*dtt + sg*dW[i]
s = np.sign(x); s[np.abs(x) < 0.2] = 0
# hysteretic state detection (switch when crossing +-0.5)
st = np.empty(n); cur = 1
for i in range(n):
    if cur > 0 and x[i] < -0.5: cur = -1
    elif cur < 0 and x[i] > 0.5: cur = 1
    st[i] = cur
sw = np.flatnonzero(np.diff(st) != 0); dwell = np.diff(sw)*dtt
rK = np.sqrt(2)/(2*np.pi)*np.exp(-2*0.25/sg**2)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.1)); tm = np.arange(n)*dtt
ax[0].plot(tm[:100000], x[:100000], 'k-', lw=0.6); ax[0].set_xlim(0, 1000); ax[0].set_xlabel('$t$'); ax[0].set_ylabel('gap-flow deflection $x$ (model)'); ax[0].text(0.03, 0.9, '(a)', transform=ax[0].transAxes)
hh, ed = np.histogram(dwell, bins=30, range=(0, 300), density=True); ctr = 0.5*(ed[1:]+ed[:-1])
ax[1].semilogy(ctr, hh, 'ko', mfc='none', label='simulated dwell times'); ax[1].semilogy(ctr, rK*np.exp(-rK*ctr), 'r--', label='Kramers: $r_K e^{-r_Kt}$')
ax[1].set_xlabel('dwell time $\\tau$'); ax[1].set_ylabel('probability density'); ax[1].legend(loc='upper right'); ax[1].text(0.03, 0.08, '(b)', transform=ax[1].transAxes)
fig.tight_layout(); fs.save(fig, 'ch30_note_flipflop', params=dict(sigma=sg, dt=dtt, n=n))
print('switches', len(sw), 'mean dwell', dwell.mean(), 'Kramers 1/rK', 1/rK)
