"""Thorpe scale from a synthetic temperature profile with an overturn; effect of sensor noise. Temperature T(z) with z up; stable means T increases upward (a lake with T-driven density, rho decreasing with T: here we use buoyancy variable b ~ T increasing upward = stable)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
g, al, G, dz = 9.81, 2e-4, 0.02, 0.05   # al: assumed expansion coefficient; G: background dT/dz (K/m), stable
N2 = g*al*G; N = np.sqrt(N2); print('N=%.4f 1/s  N2=%.2e' % (N, N2))
z = np.arange(0, 40, dz)
A, Lw, z0 = 1.6, 8.0, 20.0; xi = np.where(np.abs(z-z0) < Lw/2, A*np.sin(2*np.pi*(z-z0)/Lw), 0.)   # displacement of isotherms
T = 10 + G*(z - xi)
def thorpe(T, z):
    idx = np.argsort(T, kind='stable'); d = z[idx] - z      # displacement of each sample to its sorted position
    return d, np.sqrt(np.mean(d[d != 0]**2)) if np.any(d != 0) else 0.
d, LT = thorpe(T, z); eps = LT**2*N**3
print('overturn: L_T=%.3f m  max|d|=%.2f m; eps~L_T^2 N^3=%.2e W/kg; extent %.2f m' % (LT, np.abs(d).max(), eps, (d != 0).sum()*dz))
rng = np.random.default_rng(3); res = []
for sT in [1e-4, 5e-4, 1e-3, 2e-3, 5e-3]:
    lt = []
    for _ in range(50):
        Tn = 10 + G*z + sT*rng.standard_normal(z.size); dn, l = thorpe(Tn, z); lt.append(l)
    res.append((sT, np.mean(lt), np.mean(lt)**2*N**3)); print('noise %.1e K: spurious L_T=%.3f m  eps=%.2e W/kg  (sT/G=%.3f m)' % (sT, res[-1][1], res[-1][2], sT/G))
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.6))
ax[0].plot(T, z, 'k'); ax[0].plot(10+G*z, z, 'r--'); ax[0].set_xlabel(r'$T$ ($^\circ$C)'); ax[0].set_ylabel(r'$z$ (m)'); ax[0].set_ylim(10, 30); ax[0].set_xlim(10.15, 10.65)
ax[0].xaxis.set_major_locator(plt.MaxNLocator(4))
ax[1].plot(d, z, 'b', lw=0.4); ax[1].set_xlabel(r'Thorpe displacement $d$ (m)'); ax[1].set_ylabel(r'$z$ (m)'); ax[1].set_ylim(10, 30)
res2 = [r for r in res if r[1] > 0]; ss = np.array([r[0] for r in res2]); ax[2].loglog(ss, [r[1] for r in res2], 'ko-', label='noise-only $L_T$'); ax[2].axhline(LT, color='r', ls='--', label='real overturn'); ax[2].loglog(ss, ss/G, 'b:', label=r'$\sigma_T/G$')
ax[2].set_xlabel(r'sensor noise $\sigma_T$ (K)'); ax[2].set_ylabel(r'Thorpe scale (m)'); ax[2].set_ylim(1e-2, 5); ax[2].legend(loc='center left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch31_more4_thorpe', source_data=['synthetic profile, seed 3'], params=dict(G=G, alpha=al, dz=dz, A=A, Lw=Lw))
