"""Extra explanatory figures for chapter 11 (jet fluxes, Reynolds decomposition, uv scatter, eddy viscosity, grids, cascade, Poiseuille, U0+)."""
from figstyle import *
from fig11_model import chan
kap, B = 0.41, 5.2
# 1 jet profiles at three stations: equal momentum flux, growing mass flux
uJ, d, Bc, S = 50.0, 0.01, 5.8, 0.094
fig, ax = plt.subplots(1, 2, figsize=(6.8, 3.1))
r = np.linspace(0, 0.25, 600); res = {}
for x, c, ls in zip([20, 40, 80], 'krb', ['-', '--', '-.']):
    Uc = Bc*uJ*d/(x*d); r12 = S*x*d; U = Uc*np.exp(-np.log(2)*(r/r12)**2)
    ax[0].plot(r*100, U, c+ls, label=rf'$x/d={x}$'); ax[1].plot(r*100, r*U**2*1e3, c+ls)
    res[x] = (2*np.pi*np.trapezoid(r*U, r), 2*np.pi*np.trapezoid(r*U**2, r), np.pi*np.trapezoid(r*U**3, r))
ax[0].set(xlabel=r'$r$ (cm)', ylabel=r'$U$ (m/s)', xlim=(0, 25)); ax[0].legend()
ax[1].set(xlabel=r'$r$ (cm)', ylabel=r'$rU^2$ (arb. units)', xlim=(0, 25))
fig.tight_layout(); save(fig, 'ch11_jet_profiles_x', params=dict(uJ=uJ, d=d, B=Bc, S=S, fluxes_per_rho=res))
print('jet fluxes (m,J,E per rho):', res)
# 2 Reynolds decomposition of a synthetic probe signal
rng = np.random.default_rng(3); n = 6000; t = np.linspace(0, 6, n); a = np.exp(-(t[1]-t[0])/0.05)
def ar(): 
    z = np.zeros(n)
    for i in range(1, n): z[i] = a*z[i-1]+np.sqrt(1-a*a)*rng.standard_normal()
    return z
z1, z2 = ar(), ar(); rho = -0.66
up = 1.9*z1; vp = 0.8*(rho*z1+np.sqrt(1-rho**2)*z2)
U0 = 12.0
fig, ax = plt.subplots(3, 1, figsize=(5.6, 5.2), sharex=True)
ax[0].plot(t, U0+up, 'k-', lw=0.7); ax[0].axhline(U0, color='r', ls='--'); ax[0].set(ylabel=r'$u=U+u^\prime$ (m/s)')
ax[1].plot(t, vp, 'b-', lw=0.7); ax[1].axhline(0, color='r', ls='--'); ax[1].set(ylabel=r'$v^\prime$ (m/s)')
ax[2].plot(t, up*vp, 'm-', lw=0.7); ax[2].axhline(np.mean(up*vp), color='r', ls='--'); ax[2].set(ylabel=r'$u^\prime v^\prime$ (m$^2$/s$^2$)', xlabel=r'$t$ (s)')
fig.tight_layout(); save(fig, 'ch11_decomp', params=dict(U=U0, urms=1.9, vrms=0.8, corr=rho, seed=3))
print('mean uv', np.mean(up*vp), 'rms u,v', up.std(), vp.std(), 'corr', np.corrcoef(up, vp)[0, 1])
# 3 scatter of (u',v') with Reynolds-stress ellipse
N = 1500; rng = np.random.default_rng(5); zz1 = rng.standard_normal(N); zz2 = rng.standard_normal(N)
us = 1.9*zz1; vs = 0.8*(rho*zz1+np.sqrt(1-rho**2)*zz2)
C = np.array([[3.6, -1.0], [-1.0, 0.64]]); w, V = np.linalg.eigh(C)
fig, ax = plt.subplots(figsize=(4.4, 3.6))
ax.plot(us, vs, 'k.', ms=2, alpha=0.4); th = np.linspace(0, 2*np.pi, 200)
for s, c in [(1, 'r'), (2, 'b')]:
    e = V@(np.sqrt(w)[:, None]*s*np.array([np.cos(th), np.sin(th)])); ax.plot(e[0], e[1], c+'-', lw=1.2, label=rf'${s}\sigma$ ellipse')
ax.axhline(0, color='gray', lw=0.5); ax.axvline(0, color='gray', lw=0.5)
ax.text(-5.9, 2.0, 'ejection\n($u^\\prime<0,v^\\prime>0$)', fontsize=8); ax.text(2.0, -2.4, 'sweep\n($u^\\prime>0,v^\\prime<0$)', fontsize=8)
ax.set(xlabel=r"$u^\prime/u_\tau$", ylabel=r"$v^\prime/u_\tau$", xlim=(-6.5, 6.5), ylim=(-3.2, 3.2)); ax.legend(loc='upper right', fontsize=8)
fig.tight_layout(); save(fig, 'ch11_uv_scatter', params=dict(C=C.tolist(), eig=w.tolist(), note='synthetic Gaussian sample'))
print('eig of <u_i u_j> in (u,v) plane', w, 'angle deg', np.degrees(np.arctan2(V[1, 1], V[0, 1])), 'mean uv', np.mean(us*vs))
# 4 eddy viscosity from the model
fig, ax = plt.subplots(figsize=(5.0, 3.2))
for rt, c, ls in zip([395, 5200], 'rb', ['-', '--']):
    yp, U, G, nut = chan(rt); m = (yp > 1) & (yp < rt); ax.plot(yp[m]/rt, 1+nut[m]/1, c+ls, label=rf'model $1+\nu_T/\nu$, $Re_\tau={rt}$')
    ax.plot(yp[m]/rt, 1+kap*yp[m]*(1-yp[m]/rt), c+':', lw=0.9)
ax.set(xlabel=r'$y/\delta$', ylabel=r'$(\nu+\nu_T)/\nu$', xlim=(0, 1), yscale='log', ylim=(1, 3000)); ax.legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch11_eddyvisc', params=dict(note='solid: mixing-length model; dotted: 1+kappa y+(1-y/delta)'))
yp, U, G, nut = chan(395); i = np.searchsorted(yp, 100); print('nuT/nu at y+=100 (395) model', nut[i], 'kappa y+(1-y/d)', kap*100*(1-100/395))
# 5 grid count
fig, ax = plt.subplots(figsize=(5.0, 3.2)); Rt = np.logspace(2, 4.5, 60)
def nstretch(Rt, y1=1.0, g=1.1):  # first cell centre y1+, spacing grows g
    return np.log(1+(g-1)*Rt/(2*y1))/np.log(g)
ax.loglog(Rt, Rt/1.0, 'k-', label=r'uniform, $\Delta y^+=1$'); ax.loglog(Rt, nstretch(Rt), 'r--', label=r'stretched, ratio 1.1, $y_1^+\!\approx\!0.5$')
ax.loglog(Rt, nstretch(Rt, 15, 1.1), 'b-.', label=r'wall-function type, $y_1^+\!\approx\!15$')
ax.set(xlabel=r'$Re_\tau$', ylabel=r'cells across the half-height'); ax.legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch11_gridcount', params=dict(note='N=ln(1+(g-1)Re_tau/(2 y1+))/ln g'))
for rt in [180, 395, 5200, 20000]: print('Re_tau', rt, 'N stretched', nstretch(rt), 'N wf', nstretch(rt, 15, 1.1))
# 6 cascade spectrum
from figmodel import model
fig, ax = plt.subplots(figsize=(5.2, 3.3))
for R_, c, ls in zip([1e3, 1e5], 'rb', ['-', '--']):
    k, E, nu, eta = model(R_); ax.loglog(k, E, c+ls, label=rf'$Re_L={R_:.0e}$ (model spectrum)')
k = np.logspace(0.3, 3.2, 30); ax.loglog(k, 1.5*k**(-5/3), 'k:', label=r'$k^{-5/3}$')
ax.set(xlabel=r'wavenumber $\kappa L$ ($L$ = energy-containing scale)', ylabel=r'$E(\kappa)\,\epsilon^{-2/3}L^{5/3}$', ylim=(1e-9, 1e2)); ax.legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch11_cascade', params=dict(note='model spectrum from figmodel.pope, eps=L=1'))
# 7 Poiseuille: velocity and stress
fig, ax = plt.subplots(1, 2, figsize=(6.4, 3.0)); z = np.linspace(-1, 1, 200)
ax[0].plot(1-z**2, z, 'k-'); ax[0].plot(np.full_like(z, 2/3), z, 'r--', label=r'$U_b=\frac{2}{3}U_0$'); ax[0].set(xlabel=r'$U/U_0$', ylabel=r'$z/\delta$ (centreline $=0$)'); ax[0].legend(fontsize=8, loc='lower center')
ax[1].plot(z, z, 'b-'); ax[1].set(xlabel=r'$\tau/\tau_w$ (in the $z$ direction)', ylabel=r'$z/\delta$', xlim=(-1.05, 1.05))
fig.tight_layout(); save(fig, 'ch11_poiseuille', params=dict(note='laminar plane Poiseuille, tau = -z dP/dx'))
# 8 U0+ versus Re_tau
fig, ax = plt.subplots(figsize=(5.0, 3.2)); Rt = np.logspace(2, 6, 100); A = 0.3
ax.semilogx(Rt, np.log(Rt)/kap+B+A, 'r-', label=r'$\kappa^{-1}\ln Re_\tau+B+A$')
for rt, c in [(180, 'k'), (395, 'k'), (1000, 'k'), (5200, 'k')]: ax.plot(rt, chan(rt)[1][-1], 'ko', ms=4)
ax.plot([], [], 'ko', label='mixing-length model'); ax.set(xlabel=r'$Re_\tau$', ylabel=r'$U_0^+=U_0/u_\tau$', xlim=(100, 1e6), ylim=(14, 36)); ax.legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch11_U0plus', params=dict(kappa=kap, B=B, A=A))
for rt in [180, 395, 1000, 5200, 1e5]: print('U0+', rt, np.log(rt)/kap+B+A, chan(int(rt))[1][-1] if rt < 1e4 else '')
