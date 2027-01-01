"""Corrected Couette viscous heating: k T''=-mu(U/h)^2; both walls at T0 and upper wall insulated (replaces ch24_couetteheat, whose dashed curve was low by a factor 2)."""
import numpy as np, figstyle as fs
from figstyle import plt
y = np.linspace(0, 1, 200); mu, U, h, k = 0.1, 10., 1e-3, 0.15
dT = mu*U**2/(2*k)
fig, ax = plt.subplots()
ax.plot(dT*y*(1-y), y, 'k', label='both walls at $T_0$'); ax.plot(2*dT*(y-y**2/2), y, 'r--', label='upper wall insulated')
ax.set_xlabel('$T-T_0$ (K)'); ax.set_ylabel('$y/h$'); ax.legend()
print('max both', dT/4, 'max insulated', dT)
fs.save(fig, 'ch24_couetteheat_v2', params=dict(mu=mu, U=U, h=h, k=k))
