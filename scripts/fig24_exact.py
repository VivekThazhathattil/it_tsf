"""Exact Navier-Stokes solutions: Couette-Poiseuille, Hagen-Poiseuille, Stokes problems, Taylor-Couette, Jeffery-Hamel."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.special import erfc
from scipy.integrate import solve_bvp
y = np.linspace(0, 1, 200)
# Couette-Poiseuille u/U = y + P y(1-y), P = -(h^2/(2 mu U)) dp/dx ; Poiseuille between plates (symmetric) panel
fig, axs = plt.subplots(1, 3, figsize=(10, 3.1))
for P, c, ls in zip([-3, -1, 0, 1, 3, 6], 'krbcmg', LS):
    axs[0].plot(y+P*y*(1-y), y, c, ls=ls, label=f'$P={P}$')
axs[0].set_xlabel('$u/U$'); axs[0].set_ylabel('$y/h$'); axs[0].set_xlim(-0.6,3.2); axs[0].legend(fontsize=7, loc='center right')
eta = np.linspace(-1, 1, 200)
axs[1].plot(1-eta**2, eta, 'k', label='$u/u_{\\max}$'); axs[1].plot(eta, eta, 'r--', label='$\\tau/\\tau_w$')
axs[1].set_xlabel('$u/u_{\\max}$, $\\tau/\\tau_w$'); axs[1].set_ylabel('$y/H$'); axs[1].legend()
# flow rate
a = np.linspace(0, 1, 100)
axs[2].plot(1 - a**2, a, 'k', label='pipe $u/u_c$'); axs[2].set_xlabel('$u/u_c$'); axs[2].set_ylabel('$r/R$')
axs[2].plot((1-a)**(1/7), a, 'r--', label='turbulent $1/7$ power law'); axs[2].legend()
fs.save(fig, 'ch24_couette_poiseuille', params=dict(P=[-3, -1, 0, 1, 3, 6]))
# Stokes first and second problems
fig, axs = plt.subplots(1, 2, figsize=(8, 3.2))
nu = 1e-6; yy = np.linspace(0, 0.01, 300)
for t, c, ls in zip([1, 4, 16, 64], 'krbc', LS): axs[0].plot(erfc(yy/(2*np.sqrt(nu*t))), yy*1e3, c, ls=ls, label=f'$t={t}$ s')
axs[0].set_xlabel('$u/U$'); axs[0].set_ylabel('$y$ (mm)'); axs[0].legend()
om = 2*np.pi; d = np.sqrt(2*nu/om)*1; nu2 = 1e-6; om = 2*np.pi*1.0; d = np.sqrt(2*nu2/om); yy2 = np.linspace(0, 4*np.pi*d, 400)
for ph, c, ls in zip([0, np.pi/2, np.pi, 3*np.pi/2], 'krbc', LS):
    axs[1].plot(np.exp(-yy2/d)*np.cos(ph-yy2/d), yy2*1e3, c, ls=ls, label=f'$\\omega t={ph/np.pi:g}\\pi$')
axs[1].plot(np.exp(-yy2/d), yy2*1e3, 'g:'); axs[1].plot(-np.exp(-yy2/d), yy2*1e3, 'g:')
axs[1].set_xlabel('$u/U_0$'); axs[1].set_ylabel('$y$ (mm)'); axs[1].legend(fontsize=7)
print('delta (1 Hz, water) mm', d*1e3)
fs.save(fig, 'ch24_stokes_problems', params=dict(nu=nu, f_Hz=1))
# Taylor-Couette
R1, R2 = 1., 2.; r = np.linspace(R1, R2, 200)
def tc(O1, O2):
    A = (O2*R2**2-O1*R1**2)/(R2**2-R1**2); B = (O1-O2)*R1**2*R2**2/(R2**2-R1**2); return A*r+B/r
fig, axs = plt.subplots(1, 2, figsize=(8, 3.2))
for (O1, O2), c, ls, l in zip([(1, 0), (1, 0.5), (0, 1), (1, 1)], 'krbc', LS, ['inner only', 'both, same sign', 'outer only', 'solid body']):
    axs[0].plot(r, tc(O1, O2)*0+tc(O1, O2), c, ls=ls, label=f'$(\\Omega_1,\\Omega_2)=({O1},{O2})$ {l}')
axs[0].set_xlabel('$r/R_1$'); axs[0].set_ylabel('$u_\\theta/(\\Omega_1R_1)$'); axs[0].legend(fontsize=6)
for (O1, O2), c, ls in zip([(1, 0), (1, 0.5), (0, 1)], 'krb', LS):
    u = tc(O1, O2); circ = (r*u)**2
    axs[1].plot(r, circ/circ.max()*1.0, c, ls=ls, label=f'$(\\Omega_1,\\Omega_2)=({O1},{O2})$')
axs[1].set_xlabel('$r/R_1$'); axs[1].set_ylabel('$(ru_\\theta)^2$ (normalised)'); axs[1].legend(fontsize=7)
fs.save(fig, 'ch24_taylorcouette', params=dict(R1=R1, R2=R2))
# Jeffery-Hamel
al = np.pi/12; eta = np.linspace(0, 1, 201)
fig, axs = plt.subplots(1, 1)
guess = np.vstack([1-eta**2, -2*eta, -2*np.ones_like(eta)])
for Re, c, ls in zip([-100, 0, 40, 80, 120], 'krbcm', LS):
    f = lambda e, Y, Re=Re: np.vstack([Y[1], Y[2], -2*al*Re*Y[0]*Y[1]-4*al**2*Y[1]])
    bc = lambda a, b: np.array([a[0]-1, a[1], b[0]])
    s = solve_bvp(f, bc, eta, guess, tol=1e-8, max_nodes=100000); assert s.success
    print('Re', Re, "F'(1)", s.sol(1)[1]); axs.plot(s.sol(eta)[0], eta, c, ls=ls, label=f'$\\mathrm{{Re}}={Re}$')
    if Re == 0: print('check vs cos formula', np.max(np.abs(s.sol(eta)[0]-(np.cos(2*al*eta)-np.cos(2*al))/(1-np.cos(2*al)))))
axs.set_xlabel('$F=u_r/u_{r,\\max}$'); axs.set_ylabel('$\\theta/\\alpha$'); axs.legend(loc='upper right', fontsize=8)
fs.save(fig, 'ch24_jefferyhamel', params=dict(alpha_deg=15))

from scipy.optimize import brentq
def Fp(Re):
    f = lambda e, Y: np.vstack([Y[1], Y[2], -2*al*Re*Y[0]*Y[1]-4*al**2*Y[1]])
    bc = lambda a, b: np.array([a[0]-1, a[1], b[0]])
    return solve_bvp(f, bc, eta, guess, tol=1e-9, max_nodes=100000).sol(1)[1]
print('Re_crit', brentq(Fp, 20, 60))
