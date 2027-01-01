import numpy as np, figstyle as fs
from figstyle import plt, LS
def sv(fig, *a, **k):
    fig.tight_layout(); return fs.save(fig, *a, **k)
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
Cmu, Ce1, Ce2 = .09, 1.44, 1.92
# A realizability
Ss = np.linspace(0, 12, 300); fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(Ss, 1-1.5*Cmu*Ss, 'k-', label='simple shear'); ax.plot(Ss, 1-3*Cmu*Ss, 'r--', label='plane strain / stagnation')
ax.axhline(0, color='k', lw=.6); ax.axvline(1/Cmu**.5, color='b', ls=':'); ax.text(3.2, -2.4, r'log layer $S^*=3.33$', color='b', fontsize=8, rotation=90, ha='right', va='bottom')
ax.set_ylim(-2.5, 1.1); ax.set_xlabel(r'$S^*=Sk/\varepsilon$'); ax.set_ylabel('smallest normal stress\n' + r'$\overline{u_\alpha^2}/(2k/3)$, Boussinesq'); ax.legend(fontsize=8, loc='upper right')
sv(fig, 'ch12_more_realiz', params=dict(Cmu=Cmu)); print('S* limits', 1/(1.5*Cmu), 1/(3*Cmu), 'log layer', Cmu**-.5, 'min comp at 3.33', 1-1.5*Cmu*3.333, 1-3*Cmu*3.333)
# B sigma_eps
kap = np.linspace(.3, .5, 100); fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
sg = lambda k, e1=Ce1, e2=Ce2: k**2/(np.sqrt(Cmu)*(e2-e1))
ax[0].plot(kap, sg(kap), 'k-'); ax[0].plot([.41, .4327], [sg(.41), 1.3], 'ro'); ax[0].set_xlabel(r'von Kármán constant $\kappa$'); ax[0].set_ylabel(r'required $\sigma_\varepsilon$')
ax[0].axhline(1.3, color='b', ls=':'); 
for s, c, l in zip((1.0, 1.3, 1.6), 'krb', LS): ax[1].plot(kap, Ce1+kap**2/(s*np.sqrt(Cmu)), color=c, ls=l, label=r'$\sigma_\varepsilon=%.1f$' % s)
ax[1].axhline(Ce2, color='g', ls=':'); ax[1].set_xlabel(r'$\kappa$'); ax[1].set_ylabel(r'required $C_{\varepsilon2}$'); ax[1].legend(fontsize=8)
sv(fig, 'ch12_more_sigeps'); print('sigma_eps at .41', sg(.41), 'kappa at 1.3', np.sqrt(1.3*np.sqrt(Cmu)*(Ce2-Ce1)), 'Ce2 at kappa .41, sigma 1.3', Ce1+.41**2/(1.3*.3))
# C wall function
def spald(yp, k=.41, B=5.2):
    f = lambda u: u+np.exp(-k*B)*(np.exp(k*u)-1-k*u-(k*u)**2/2-(k*u)**3/6)-yp
    return brentq(f, 0, 40)
y1 = np.geomspace(1, 1000, 60); err = []; 
for y in y1:
    U1 = spald(y); g = lambda u: u*(np.log(y*u)/.41+5.2)-U1   # nu=1, true u_tau=1 -> y1+=y
    try: u = brentq(g, 0.3, 3) if y > 11 else brentq(g, 1e-3, 3)
    except Exception: u = np.nan
    err.append(u)
err = np.array(err); fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.semilogx(y1, (err**2-1)*100, 'k-', label=r'log-law wall function'); ax.axhline(0, color='r', ls='--', label='Spalding (exact by construction)')
ax.axvspan(30, 300, color='0.9'); ax.set_xlabel(r'first-cell height $y_1^+$ (true)'); ax.set_ylabel(r'error in $\tau_w$ [\%]'); ax.legend(fontsize=8); ax.set_ylim(-70, 10)
sv(fig, 'ch12_more_wallfn')
for y in (5, 10, 15, 30, 100, 300, 1000): i = np.argmin(abs(y1-y)); print('y1+', y1[i], 'tau err %', (err[i]**2-1)*100)
# D decay
Ct = 1/(Ce2-1); fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); tt = np.geomspace(1e-2, 1e3, 300)
def ke(t, y): k, e = y; return [-e, -Ce2*e*e/k]
sol = solve_ivp(ke, [0, 1e3], [1, 1], t_eval=tt, rtol=1e-10, atol=1e-14); ka = (1+(Ce2-1)*tt)**(-1/(Ce2-1))
bs, b = .09, .075
def kw(t, y): k, w = y; return [-bs*k*w, -b*w*w]
sol2 = solve_ivp(kw, [0, 1e3], [1, 1/bs], t_eval=tt, rtol=1e-10, atol=1e-14)   # eps0/k0=1 -> w0=1/bs
ax[0].loglog(tt, sol.y[0], 'k-', label=r'$k$--$\varepsilon$ (ODE)'); ax[0].loglog(tt, ka, 'r--', label='analytic'); ax[0].loglog(tt, sol2.y[0], 'b-.', label=r'$k$--$\omega$ (ODE)')
ax[0].set_xlabel(r'$t\,\varepsilon_0/k_0$'); ax[0].set_ylabel(r'$k/k_0$'); ax[0].legend(fontsize=8); ax[0].set_ylim(1e-4, 2)
n1 = -np.gradient(np.log(sol.y[0]), np.log(tt)); n2 = -np.gradient(np.log(sol2.y[0]), np.log(tt)); ax[1].semilogx(tt, n1, 'k-', label=r'$k$--$\varepsilon$'); ax[1].semilogx(tt, n2, 'b-.', label=r'$k$--$\omega$')
ax[1].axhline(1/(Ce2-1), color='k', ls=':'); ax[1].axhline(bs/b, color='b', ls=':'); ax[1].set_xlabel(r'$t\,\varepsilon_0/k_0$'); ax[1].set_ylabel(r'local exponent $n=-\mathrm{d}\ln k/\mathrm{d}\ln t$'); ax[1].legend(fontsize=8)
sv(fig, 'ch12_more_decay'); print('n keps', 1/(Ce2-1), 'n kw', bs/b, 'num late', n1[-1], n2[-1], 'k at t=10,100 (keps)', (1+(Ce2-1)*10)**(-1/(Ce2-1)))
# E inlet
D, Uu, nu = .1, 10., 1.5e-5; fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); xD = np.linspace(0, 40, 200)
for lr, c, l in zip((.07, .01, .002), 'krb', LS):
    I0 = .05; k0 = 1.5*(Uu*I0)**2; e0 = Cmu**.75*k0**1.5/(lr*D); x = xD*D/Uu; k = k0*(1+(Ce2-1)*e0*x/k0)**(-1/(Ce2-1)); ax[0].plot(xD, np.sqrt(2*k/3)/Uu*100, color=c, ls=l, label=r'$\ell_0=%g\,D$' % lr)
ax[0].set_xlabel(r'$x/D$ (decay at convection speed $U_b$)'); ax[0].set_ylabel(r'$I=u_{rms}/U_b$ [\%]'); ax[0].legend(fontsize=8)
lD = np.geomspace(1e-3, .2, 100)
for I, c, l in zip((.01, .05, .1), 'krb', LS): k = 1.5*(Uu*I)**2; ax[1].loglog(lD, Cmu**.25*np.sqrt(k)*lD*D/nu, color=c, ls=l, label=f'$I={int(I*100)}\\%$')
ax[1].set_xlabel(r'$\ell_0/D$'); ax[1].set_ylabel(r'$\nu_t/\nu$'); ax[1].legend(fontsize=8)
sv(fig, 'ch12_more_inlet'); k0 = 1.5*(Uu*.05)**2; e0 = Cmu**.75*k0**1.5/(.07*D); print('k0', k0, 'eps0', e0, 'nut/nu', Cmu*k0**2/e0/nu, 'omega', np.sqrt(k0)/(Cmu**.25*.07*D))
for lr in (.07, .01): e0 = Cmu**.75*k0**1.5/(lr*D); kx = k0*(1+(Ce2-1)*e0*(30*D/Uu)/k0)**(-1/(Ce2-1)); print('lr', lr, 'I at 30D', np.sqrt(2*kx/3)/Uu)
# F Pr_t jet
xi = np.linspace(0, 4, 300); s_ = lambda z: z**2/(2*(np.sqrt(2)-1))*0+z**2   # xi=sqrt(d) r/x
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); sU = np.sqrt(2)-1
ax[0].plot(xi/np.sqrt(sU), (1+xi**2)**-2, 'k-', label='velocity $U/U_c$')
for Pr, c, l in zip((1.0, .85, .7), 'rbg', LS[1:]): ax[0].plot(xi/np.sqrt(sU), (1+xi**2)**(-2*Pr), color=c, ls=l, label=r'scalar, $\mathrm{Pr}_t=%.2f$' % Pr)
ax[0].set_xlim(0, 4); ax[0].set_xlabel(r'$r/r_{1/2,U}$'); ax[0].set_ylabel(r'$U/U_c$, $\Theta/\Theta_c$'); ax[0].legend(fontsize=8)
Pg = np.linspace(.5, 1.5, 100); ax[1].plot(Pg, np.sqrt((2**(1/(2*Pg))-1)/sU), 'k-'); ax[1].axhline(1, color='r', ls=':'); ax[1].set_xlabel(r'$\mathrm{Pr}_t$'); ax[1].set_ylabel(r'$r_{1/2,\Theta}/r_{1/2,U}$')
sv(fig, 'ch12_more_prt')
for Pr in (1, .85, .7): print('Pr', Pr, np.sqrt((2**(1/(2*Pr))-1)/sU))
# G homogeneous shear
C1, C2 = 1.8, .6
def rhs(t, y, mode):
    R = np.array([[y[0], y[3], 0], [y[3], y[1], 0], [0, 0, y[2]]]); e = y[4]; k = .5*np.trace(R)
    P = np.zeros((3, 3)); P[0, 0] = -2*R[0, 1]; P[0, 1] = P[1, 0] = -R[1, 1]; Pk = -R[0, 1]
    Phi = -C1*e/k*(R-2/3*k*np.eye(3))-C2*(P-2/3*Pk*np.eye(3)); dR = P-2/3*e*np.eye(3)+Phi
    return [dR[0, 0], dR[1, 1], dR[2, 2], dR[0, 1], (Ce1*Pk-Ce2*e)*e/k]
y0 = [2/3, 2/3, 2/3, 0, 1.]; sol = solve_ivp(rhs, [0, 40], y0, t_eval=np.linspace(0, 40, 800), args=(0,), rtol=1e-9, atol=1e-12)
R11, R22, R33, R12, e = sol.y; k = .5*(R11+R22+R33); b11 = R11/(2*k)-1/3; b22 = R22/(2*k)-1/3; b33 = R33/(2*k)-1/3; b12 = R12/(2*k); Pk = -R12; Ss = k/e*1.
print('RSM final: b11 %.3f b22 %.3f b33 %.3f b12 %.3f P/eps %.3f S* %.3f' % (b11[-1], b22[-1], b33[-1], b12[-1], (Pk/e)[-1], Ss[-1]))
# k-eps homogeneous shear
def kes(t, y): k, e = y; P = Cmu*k**2/e; return [P-e, (Ce1*P-Ce2*e)*e/k]
s2 = solve_ivp(kes, [0, 40], [1, 1.], t_eval=sol.t, rtol=1e-9, atol=1e-12); k2, e2 = s2.y; Ss2 = k2/e2; P2 = Cmu*k2**2/e2/e2
print('k-eps final: S* %.3f P/eps %.3f b12 %.3f' % (Ss2[-1], P2[-1], -Cmu*Ss2[-1]/2))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for q, c, l, nm in zip((b11, b22, b33, b12), 'krbc', LS, ('$b_{11}$', '$b_{22}$', '$b_{33}$', '$b_{12}$')): ax[0].plot(sol.t, q, color=c, ls=l, label=nm)
ax[0].axhline(0, color='0.5', lw=.5); ax[0].plot(sol.t, -Cmu*Ss2/2, 'g:', label=r'$b_{12}$ ($k$--$\varepsilon$)'); ax[0].set_xlabel('$St$'); ax[0].set_ylabel('anisotropy $b_{ij}$'); ax[0].legend(fontsize=8, ncol=2, loc='center right', bbox_to_anchor=(1.0, 0.68))
ax[1].plot(sol.t, Pk/e, 'k-', label=r'RSM $\mathcal{P}/\varepsilon$'); ax[1].plot(sol.t, P2, 'r--', label=r'$k$--$\varepsilon$ $\mathcal{P}/\varepsilon$'); ax[1].set_xlabel('$St$'); ax[1].set_ylabel(r'$\mathcal{P}/\varepsilon$'); ax[1].legend(fontsize=8)
sv(fig, 'ch12_more_rsmshear', params=dict(C1=C1, C2=C2, Ce1=Ce1, Ce2=Ce2))
