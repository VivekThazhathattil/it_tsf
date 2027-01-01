"""Stokes flow past a sphere (streamlines), drag laws Stokes/Oseen/Schiller-Naumann, Couette viscous heating."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
a = 1.; z = np.linspace(-4, 4, 400); w = np.linspace(0, 3, 300); Z, W = np.meshgrid(z, w); R = np.hypot(Z, W)
psi = 0.5*W**2*(1-1.5*a/R+0.5*a**3/R**3); psi = np.ma.masked_where(R < a, psi)
fig, axs = plt.subplots(1, 2, figsize=(9, 3.2), gridspec_kw=dict(width_ratios=[1.3, 1]))
ax = axs[0]
for s in (1, -1):
    ax.contour(Z, s*W, psi, levels=[0.02, 0.1, 0.25, 0.5, 1, 1.6, 2.4], colors='k', linewidths=.7)
ax.add_patch(plt.Circle((0, 0), a, fc='0.8', ec='k')); ax.set_aspect('equal'); ax.set_xlim(-4, 4); ax.set_ylim(-3, 3)
ax.set_xlabel('$z/a$ (flow direction)'); ax.set_ylabel('$\\varpi/a$')
Re = np.logspace(-2, 1.2, 200)
ax = axs[1]
ax.loglog(Re, 24/Re, 'k', label='Stokes $24/\\mathrm{Re}$'); ax.loglog(Re, 24/Re*(1+3*Re/16), 'r--', label='Oseen'); ax.loglog(Re, 24/Re*(1+0.15*Re**0.687), 'b-.', label='Schiller--Naumann (fit to data)')
ax.set_xlabel('$\\mathrm{Re}=2aU/\\nu$'); ax.set_ylabel('$C_D=F/(\\frac{1}{2}\\rho U^2\\pi a^2)$'); ax.legend(fontsize=8)
print('CD at Re=1: ', 24*(1+3/16), 24*(1+.15))
fs.save(fig, 'ch24_stokessphere', params=dict(a=a))
# Couette heating: k T'' = -mu (U/h)^2, T(0)=T(h)=T0 (both walls isothermal) and T(0)=T0, adiabatic upper wall
y = np.linspace(0, 1, 200); mu, U, h, k = 0.1, 10., 1e-3, 0.15
dT = mu*U**2/(2*k)
fig, ax = plt.subplots()
ax.plot(dT*y*(1-y), y, 'k', label='both walls at $T_0$'); ax.plot(dT*(y-y**2/2), y, 'r--', label='upper wall insulated')
ax.set_xlabel('$T-T_0$ (K)'); ax.set_ylabel('$y/h$'); ax.legend()
print('dT/4', dT/4, 'insulated max', dT/2)
fs.save(fig, 'ch24_couetteheat', params=dict(mu=mu, U=U, h=h, k=k))
