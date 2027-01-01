"""Temporal autocorrelation R(tau) and one-sided spectrum E(omega)/<u^2> (ch10). Analytic."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
T = 0.01; f0 = 50.0; w0 = 2*np.pi*f0; a = 1/T
fig, (p, q) = plt.subplots(1, 2, figsize=(8.6, 3.3))
t = np.linspace(0, 0.08, 800)
p.plot(t*1e3, np.exp(-t/T), 'k-', label='$e^{-\\tau/T}$')
p.plot(t*1e3, np.exp(-t/T)*np.cos(w0*t), 'r--', label='$e^{-\\tau/T}\\cos\\omega_0\\tau$')
p.axhline(0, color='0.6', lw=0.6); p.set_xlabel('$\\tau$ (ms)'); p.set_ylabel('$R(\\tau)$'); p.legend(loc='upper right')
w = np.logspace(0, 4.5, 800)
q.loglog(w, (2/np.pi)*T/(1+(w*T)**2), 'k-', label='exponential')
q.loglog(w, (2/np.pi)*0.5*(a/(a*a+(w-w0)**2)+a/(a*a+(w+w0)**2)), 'r--', label='damped cosine')
q.set_xlabel('$\\omega$ (rad/s)'); q.set_ylabel('$E(\\omega)/\\langle u^2\\rangle$ (s)'); q.legend(loc='lower left')
fs.save(fig, 'ch10_c2_autocorr', params=dict(T=T, f0=f0))
