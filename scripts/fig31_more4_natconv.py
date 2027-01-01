"""Laminar natural convection on an isothermal vertical plate: similarity ODEs (Ostrach form) solved with solve_bvp.
f''' + 3 f f'' - 2 f'^2 + th = 0 ; th'' + 3 Pr f th' = 0 ; eta=(Gr_x/4)^(1/4) y/x ; u=(2 nu/x)(Gr_x/4)^(1/2) f'."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_bvp
def solve(Pr, L=14.):
    rhs = lambda e, Y: np.vstack([Y[1], Y[2], -3*Y[0]*Y[2]+2*Y[1]**2-Y[3], Y[4], -3*Pr*Y[0]*Y[4]])
    bc = lambda a, b: np.array([a[0], a[1], a[3]-1, b[1], b[3]])
    e = np.linspace(0, L, 400); Y0 = np.zeros((5, e.size)); Y0[3] = np.exp(-e); Y0[1] = e*np.exp(-e); Y0[0] = 1-np.exp(-e)
    s = solve_bvp(rhs, bc, e, Y0, tol=1e-8, max_nodes=200000); assert s.success; return s
out = {}
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
for Pr, c, ls in zip([0.71, 7.0], 'kr', fs.LS):
    s = solve(Pr); e = np.linspace(0, 10, 300); Y = s.sol(e); out[Pr] = (-s.sol(0)[4], s.sol(0)[2], Y[1].max(), e[Y[1].argmax()])
    print('Pr=%.2f: -th\'(0)=%.4f  f\'\'(0)=%.4f  max f\'=%.4f at eta=%.2f' % (Pr, *out[Pr]))
    ax[0].plot(e, Y[1]/Y[1].max(), c, ls=ls, label=r'$\mathrm{Pr}=%g$' % Pr); ax[1].plot(e, Y[3], c, ls=ls, label=r'$\mathrm{Pr}=%g$' % Pr)
ax[0].set_xlabel(r'$\eta=(\mathrm{Gr}_x/4)^{1/4}y/x$'); ax[0].set_ylabel(r'$u/u_{\max}$'); ax[0].legend(loc='upper right', fontsize=8)
ax[1].set_xlabel(r'$\eta=(\mathrm{Gr}_x/4)^{1/4}y/x$'); ax[1].set_ylabel(r'$(T-T_\infty)/(T_w-T_\infty)$'); ax[1].legend(loc='upper right')
fig.tight_layout(); fs.save(fig, 'ch31_more4_natconv', source_data=['solve_bvp similarity solution'], params=dict(Pr=[0.71, 7.0]))
nu, al, g, dT, T0 = 1.6e-5, 2.25e-5, 9.81, 20., 303.
for x in [0.1, 0.3, 1.0]:
    Gr = g*dT/T0*x**3/nu**2; Ra = Gr*nu/al; th = out[0.71][0]; Nu = th*(Gr/4)**0.25
    print('x=%.1f m Gr=%.3e Ra=%.3e Nu_x=%.1f h=%.2f W/m2K delta_eta5 =%.1f mm' % (x, Gr, Ra, Nu, Nu*0.026/x, 1e3*5*x/(Gr/4)**0.25))
