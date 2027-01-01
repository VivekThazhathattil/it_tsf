"""gm1: mean-field (Noack et al. 2003) 3-mode model: limit cycle, slaving to Stuart-Landau, relaxation rate."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
s0, be, om, lam = 0.1, 1.0, 1.0, 10.0
def f(t, a): s = s0-be*a[2]; return [s*a[0]-om*a[1], om*a[0]+s*a[1], -lam*(a[2]-a[0]**2-a[1]**2)]
sol = solve_ivp(f, [0, 150], [0.05, 0, 0], rtol=1e-10, atol=1e-12, dense_output=True, method='DOP853')
t = np.linspace(0, 150, 3000); a = sol.sol(t); r2 = a[0]**2+a[1]**2
print('final r^2, a3, predicted s0/be:', r2[-1], a[2, -1], s0/be)
# Jacobian eigenvalues at the limit cycle (radial/shift subsystem) and numerical decay rate
rs = np.sqrt(s0/be); ev = np.roots([1, lam, 2*lam*be*rs**2]); print('radial/shift eigenvalues', ev, ' lam->inf limit -2*s0=', -2*s0)
sol2 = solve_ivp(f, [0, 60], [1.2*rs, 0, s0/be], rtol=1e-11, atol=1e-13, dense_output=True, method='DOP853')
tt = np.linspace(0, 60, 6001); A = sol2.sol(tt); rr = np.hypot(A[0], A[1]); dev = np.abs(rr-rs)
m = (tt > 10) & (tt < 40); rate = np.polyfit(tt[m], np.log(dev[m]), 1)[0]; print('measured decay rate of |r-r*|', rate)
# Stuart-Landau slaved model r' = s0 r - be r^3 exact solution
r2L = (s0/be)/(1+((s0/be)/0.05**2-1)*np.exp(-2*s0*t))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(t, a[0], color='0.7', lw=0.8, label='$a_1(t)$'); ax[0].plot(t, r2, 'r--', label='$a_1^2+a_2^2$'); ax[0].plot(t, a[2], 'b-.', label='$a_3$ (shift mode)')
ax[0].plot(t, r2L, 'k:', label='Stuart--Landau $r^2(t)$'); ax[0].axhline(s0/be, color='g', ls=(0, (1, 3)), lw=0.8)
ax[0].set_xlabel('$t$'); ax[0].set_ylabel('amplitudes'); ax[0].set_ylim(-0.35, 0.62); ax[0].legend(fontsize=7, loc='upper center', ncol=2)
ax[1].plot(a[0], a[1], 'k-', lw=0.6, label='transient from $a_1=0.05$'); th = np.linspace(0, 2*np.pi, 200); ax[1].plot(rs*np.cos(th), rs*np.sin(th), 'r--', label='limit cycle $r=\\sqrt{\\sigma_0/\\beta}$')
ax[1].set_xlabel('$a_1$'); ax[1].set_ylabel('$a_2$'); ax[1].set_aspect('equal'); ax[1].set_ylim(-0.55, 0.55); ax[1].legend(fontsize=7, loc='lower center')
fig.tight_layout(); fs.save(fig, 'ch32_gm_noack', params=dict(sigma0=s0, beta=be, omega=om, lam=lam))
