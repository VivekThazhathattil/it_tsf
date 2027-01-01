"""Gradient Richardson number of a tanh shear layer with a thicker tanh density interface, estimated by finite differences over spacing dz."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
U0, h, db, hb = 0.5, 0.5, 0.15, 1.0
U = lambda z: U0*np.tanh(z/h); b = lambda z: db*np.tanh(z/hb)   # b = -g(rho-rho0)/rho0, buoyancy (increases upward = stable)
Ri = lambda dz, z: ((b(z+dz/2)-b(z-dz/2))/dz)/(((U(z+dz/2)-U(z-dz/2))/dz)**2)
z = np.linspace(-3, 3, 601)
print('local Ri(0)=%.3f ; formula (db/hb)/(U0/h)^2' % ((db/hb)/(U0/h)**2))
for dz in [0.05, 0.25, 0.5, 1, 2, 4]: print('dz=%.2f m: Ri(0)=%.3f  min over z=%.3f' % (dz, Ri(dz, 0.), Ri(dz, z).min()))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].plot(U(z)/U0, z, 'k', label=r'$U/U_0$'); ax[0].plot(b(z)/db, z, 'r--', label=r'$b/\Delta b$'); ax[0].set_xlabel('scaled profile'); ax[0].set_ylabel(r'$z$ (m)'); ax[0].legend(loc='upper left')
for dz, c, ls in zip([0.05, 1, 2, 4], 'krbm', fs.LS): ax[1].plot(Ri(dz, z), z, c, ls=ls, label=r'$\Delta z=%g$ m' % dz)
ax[1].axvline(0.25, color='g', ls=':'); ax[1].set_xlim(0, 2); ax[1].set_xlabel(r'$\mathrm{Ri}_g$ from differences over $\Delta z$'); ax[1].set_ylabel(r'$z$ (m)'); ax[1].legend(loc='lower left', fontsize=7, framealpha=1)
fig.tight_layout(); fs.save(fig, 'ch31_more4_rires', source_data=['analytic'], params=dict(U0=U0, h=h, db=db, hb=hb))
