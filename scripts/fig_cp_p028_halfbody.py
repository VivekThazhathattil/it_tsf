import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
m, U = 200., 10.; N = 10
fig, ax = plt.subplots(figsize=(6.4, 3.6))
xs, ys = np.meshgrid(np.linspace(-12, 30, 900), np.linspace(1e-3, 14, 500))
th = np.arctan2(ys, xs); psi = U*ys + m*th/(2*np.pi)
for j in range(1, N): ax.plot([0, 80*np.cos(j*np.pi/N)], [0, 80*np.sin(j*np.pi/N)], color='0.7', lw=0.6, ls=':')
for k in range(1, 15): ax.axhline(k, color='0.75', lw=0.6, ls=':')
ax.contour(xs, ys, psi, levels=[10*n for n in range(1, 10)], colors='b', linewidths=1.0, linestyles='-')
ax.contour(xs, ys, psi, levels=[m/2], colors='k', linewidths=1.8)
ax.contour(xs, ys, psi, levels=[10*n for n in range(11, 15)], colors='b', linewidths=1.0, linestyles='--')
jj, kk = np.meshgrid(np.arange(1, N), np.arange(1, 15))
r = kk/np.sin(jj*np.pi/N)*np.sin(jj*np.pi/N)
# lattice point: ray at angle theta_j meets horizontal line y=k at x=k/tan(theta_j)
X = kk/np.tan(jj*np.pi/N); Y = kk
sel = (X > -12) & (X < 30) & (jj+kk <= 14)
ax.plot(X[sel], Y[sel], 'r.', ms=4)
ax.plot(-m/(2*np.pi*U), 0, 'ko', ms=4)
ax.axhline(m/(2*U), color='k', lw=0.6, ls='--'); ax.axhline(0, color='k', lw=0.8)
ax.set_xlim(-12, 30); ax.set_ylim(0, 14); ax.set_aspect('equal')
ax.set_xlabel(r'$x$ (m)'); ax.set_ylabel(r'$y$ (m)')
fs.save(fig, 'ch25_cp_halfbody', params=dict(m=m, U=U))
