"""ch31 more: (5) bent-over buoyant plume in a crosswind: z = (3F/(2 pi beta^2 u^3))^{1/3} x^{2/3} and a numerical check of the ODE."""
from figstyle import *
from scipy.integrate import solve_ivp
F = 300.0; beta = 0.4
C = lambda u: (3*F/(2*np.pi*beta**2*u**3))**(1/3)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
x = np.linspace(0, 2000, 400)
for u, c, ls in [(2, 'k', '-'), (5, 'r', '--'), (10, 'b', '-.')]:
    ax[0].plot(x, C(u)*x**(2/3), c+ls, label=r'$u=%d$ m/s' % u); print('u', u, 'z(1000)', C(u)*1000**(2/3), 'z(200)', C(u)*200**(2/3))
# numerical check of d(pi R^2 w)/dt = F/u, R = beta z, w = dz/dt
u = 5.0
def rhs(t, y): z, M = y; w = M/(np.pi*(beta*max(z, 1e-9))**2); return [w, F/u]   # M = pi R^2 w (vertical momentum per unit length)
z0 = C(u)*(1.0*u)**(2/3); M0 = np.pi*(beta*z0)**2*(2/3)*z0/ (1.0)   # start on the analytic solution at t=1 s
s = solve_ivp(rhs, [1.0, 400], [z0, F*1.0/u], rtol=1e-10, atol=1e-12, dense_output=True)
tt = np.linspace(1, 400, 200); print('max rel. dev. ODE vs formula', np.max(abs(s.sol(tt)[0]-C(u)*(u*tt)**(2/3))/(C(u)*(u*tt)**(2/3))))
ax[0].set_xlabel(r'downwind distance $x$ (m)'); ax[0].set_ylabel(r'plume rise $z$ (m)'); ax[0].legend(fontsize=8, loc='upper left')
Fs = np.geomspace(10, 3000, 50); xs = 1000.
for u_, c, ls in [(2, 'k', '-'), (5, 'r', '--'), (10, 'b', '-.')]:
    ax[1].loglog(Fs, (3*Fs/(2*np.pi*beta**2*u_**3))**(1/3)*xs**(2/3), c+ls, label=r'$u=%d$ m/s' % u_)
ax[1].set_xlabel(r'buoyancy flux $F$ (m$^4$/s$^3$)'); ax[1].set_ylabel(r'rise at $x=1$ km (m)'); ax[1].legend(fontsize=8, loc='upper left')
fig.tight_layout(); save(fig, 'ch31_more_bent', params=dict(F=F, beta=beta))
