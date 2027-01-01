"""ch14 more4: laminar plane Poiseuille flow with a Smagorinsky eddy viscosity: exact solution of (nu+c|U'|)U'=G(h-y)."""
from figstyle import *
from scipy.integrate import cumulative_trapezoid, trapezoid
h, nu, Uc = 0.01, 1.5e-5, 1.0; G = 2*nu*Uc/h**2; Cs = 0.17
print('Lilly Cs = (1/pi)(3C/2)^(-3/4) with C=1.5: %.4f' % ((1/np.pi)*(3*1.5/2)**(-0.75)))
y = np.linspace(0, h, 4001)
def solve(Delta):
    c = (Cs*Delta)**2; s = (-nu+np.sqrt(nu**2+4*c*G*(h-y)))/(2*c) if c > 0 else G*(h-y)/nu
    U = cumulative_trapezoid(s, y, initial=0); nuT = c*s; return U, nuT, s
U0, _, s0 = solve(0.0); Ub0 = trapezoid(U0, y)/h; print('laminar: Uc=%.4f (exact %.1f), Ub=%.4f (2/3Uc=%.4f), Re_b=%.1f, wall shear rate %.1f' % (U0[-1], Uc, Ub0, 2/3*Uc, Ub0*h/nu, s0[0]))
for r in (1/20, 1/10, 1/8, 1/4):
    U, nuT, s = solve(r*h); Ub = trapezoid(U, y)/h; print('Delta=h/%g: nuT/nu at wall %.3f, centreline 0; Ub %.4f (%.1f%% lower), tau_w ratio fixed; Uc %.4f' % (1/r, nuT[0]/nu, Ub, 100*(1-Ub/Ub0), U[-1]))
rs = np.logspace(-2, -0.3, 40); red = [1-trapezoid(solve(r*h)[0], y)/h/Ub0 for r in rs]
fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
for r, c, ls in zip((0, 1/20, 1/10, 1/4), 'krbg', ('-', '--', '-.', ':')):
    U, nuT, s = solve(r*h); lab = 'no model' if r == 0 else r'$\Delta=h/%d$' % round(1/r)
    ax[0].plot(U, y/h, color=c, ls=ls, label=lab)
    if r: ax[1].plot(nuT/nu, y/h, color=c, ls=ls, label=lab)
ax[0].set_xlabel('$U$ (m/s)'); ax[0].set_ylabel('$y/h$'); ax[0].legend(loc='lower right'); ax[1].set_xlabel(r'$\nu_T/\nu$'); ax[1].set_ylabel('$y/h$'); ax[1].legend(loc='upper right')
ax[2].semilogx(rs, 100*np.array(red), 'k-'); ax[2].set_xlabel(r'$\Delta/h$'); ax[2].set_ylabel('flow-rate loss (%)')
fig.tight_layout(); save(fig, 'ch14_more4_laminar', params=dict(h=h, nu=nu, Uc=Uc, Cs=Cs))
