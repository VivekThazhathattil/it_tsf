"""Mean-field pair separation model dr/dt = sqrt(S2(r)) with S2 from model spectrum: ballistic, Richardson t^3, diffusive regimes (ch13 more2)."""
from figstyle import *
from scipy.integrate import trapezoid, solve_ivp
def pope(k, L, eta, eps=1.0, C=1.5, p0=2, cL=6.78, beta=5.2, ce=0.40):
    fL = (k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe = np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce)); return C*eps**(2/3)*k**(-5/3)*fL*fe
nu, eps, L = 1e-6, 1.0, 1.0; eta = (nu**3/eps)**0.25
k = np.logspace(-1.5, np.log10(5/eta), 20000); E = pope(k, L, eta)
rr = np.logspace(np.log10(0.05*eta), np.log10(10*L), 300)
x = np.outer(rr, k); x = np.where(x < 1e-4, 1e-4, x)
S2 = 2*trapezoid(E[None, :]*2*(1/3-(np.sin(x)-x*np.cos(x))/x**3), k, axis=1)
f = lambda r: np.sqrt(np.interp(np.log(r), np.log(rr), S2))
r0 = 3*eta
sol = solve_ivp(lambda t, r: f(r[0]), [0, 400], [r0], dense_output=True, rtol=1e-8, atol=1e-12, max_step=0.5)
t = np.logspace(-3, np.log10(400), 300); r = sol.sol(t)[0]
# find the t^3 stretch by regression of log(r^2 - ...) in eta*30 < r < L/10 region
m = (r > 30*eta) & (r < 0.2*L); p = np.polyfit(np.log(t[m]), np.log(r[m]**2), 1)
print('Richardson exponent fit', p[0], ' g=', np.exp(p[1])/eps)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].loglog(t, r/eta, 'k', label='model solution')
g = (8/27)*1.97**1.5
ax[0].loglog(t[m], np.sqrt(g*eps*t[m]**3)/eta, 'r--', lw=0.8, label=r'$r^2=\frac{8}{27}C_2^{3/2}\varepsilon t^3$')
tt = t[t > 150]; ax[0].loglog(tt, r[t > 150][0]/eta*(tt/tt[0])**0.5, 'b-.', lw=0.8, label=r'$r\propto t^{1/2}$')
ax[0].set_xlabel(r'$t$ (s)'); ax[0].set_ylabel(r'$r/\eta$'); ax[0].legend(fontsize=8)
ax[1].loglog(rr/eta, S2/(eps*rr)**(2/3), 'k'); ax[1].axhline(1.97, color='r', ls='--', lw=0.8)
ax[1].set_xlabel(r'$r/\eta$'); ax[1].set_ylabel(r'$S_2/(\varepsilon r)^{2/3}$'); ax[1].set_ylim(1e-2, 10)
fig.tight_layout(); save(fig, 'ch13_more2_lagr', params=dict(nu=nu, eps=eps, L=L))
