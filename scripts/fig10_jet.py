from figstyle import *
from scipy.integrate import quad
S, Bu = 0.094, 5.8
fg = lambda x: np.exp(-np.log(2)*x**2); fs = lambda x: np.cosh(np.arccosh(np.sqrt(2))*x)**-2; a = np.sqrt(2)-1; fl = lambda x: (1+a*x**2)**-2
xi = np.linspace(0, 3.5, 500)
def Vprof(f, x): return np.array([S*(q*f(q) - quad(lambda t: t*f(t), 0, q)[0]/q) if q > 0 else 0 for q in x])
Vg = Vprof(fg, xi); iz = np.where(np.diff(np.sign(Vg[2:])) != 0)[0][0]+2
print('V zero crossing xi=%.2f, Vmax/Uc=%.4f at xi=%.2f, Vmin/Uc=%.4f at xi=%.2f' % (xi[iz], Vg.max(), xi[Vg.argmax()], Vg.min(), xi[Vg.argmin()]), ' V/Uc(3.5)=%.4f' % Vg[-1])
for nm, f in [('gauss', fg), ('sech2', fs), ('lorentz', fl)]:
    I2 = quad(lambda t: t*f(t)**2, 0, np.inf)[0]; I1 = quad(lambda t: t*f(t), 0, np.inf)[0]
    print(nm, 'I2=%.4f I1=%.4f  B*S from momentum=%.3f  Q/Q0 per x/d =%.3f' % (I2, I1, np.sqrt(1/(8*I2)), 8*Bu*S**2*I1))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.1))
for nm, f, ls, c in [('Gaussian', fg, '-', 'r'), (r'$\mathrm{sech}^2(0.881\,\xi)$', fs, '--', 'k'), (r'$(1+(\sqrt{2}-1)\xi^2)^{-2}$', fl, '-.', 'b')]: a1.plot(xi, f(xi), ls=ls, color=c, label=nm)
a1.plot(1, 0.5, 'ko', ms=4); a1.set_xlabel(r'$\xi=r/r_{1/2}$'); a1.set_ylabel(r'$f=U/U_c$'); a1.set_xlim(0, 3.5); a1.set_ylim(0, 1); a1.legend(fontsize=8)
a2.plot(xi, Vg, 'r-'); a2.axhline(0, color='0.5', lw=0.6); a2.set_xlabel(r'$\xi=r/r_{1/2}$'); a2.set_ylabel(r'$V/U_c$'); a2.set_xlim(0, 3.5)
fig.tight_layout(); save(fig, 'ch10_jetprof', params=dict(S=S, note='model profiles; V from continuity with Gaussian f'))
# ---- decay, spreading, entrainment
xd = np.linspace(0.01, 60, 800); x0 = 6-Bu; Uc = np.where(xd < 6, 1.0, Bu/np.maximum(xd-x0, 1e-9)); rh = np.where(xd < 6, 0.5+(S*(6-x0)-0.5)*xd/6, S*(xd-x0))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.1))
a1.plot(xd, 1/Uc, 'r-'); a1.set_xlabel(r'$x/d$'); a1.set_ylabel(r'$U_j/U_c$'); a1.set_xlim(0, 60); a1.set_ylim(0, 11)
a1.text(2, 3.2, 'potential core\n($x/d\\lesssim6$)', fontsize=8); a1.text(30, 3.0, r'$U_j/U_c=(x-x_0)/(B_ud)$', fontsize=8, ha='center')
a2.plot(xd, 0.32*xd, 'r-', label=r'Ricou--Spalding $0.32\,x/d$'); a2.plot(xd, 8*Bu*S**2*0.7213*(xd-x0), 'k--', label='similarity, Gaussian $f$'); a2.axhline(1, color='b', ls=':', lw=0.8)
a2.set_xlabel(r'$x/d$'); a2.set_ylabel(r'$Q/Q_0$'); a2.set_xlim(0, 60); a2.set_ylim(0, 20); a2.legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch10_jetdecay', params=dict(S=S, Bu=Bu, x0_d=x0, note='model curves'))
