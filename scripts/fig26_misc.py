import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import brentq
# Colebrook / Moody
def colebrook(Re, rel):
    f = 0.3164*Re**-0.25
    for _ in range(80): f = (-2*np.log10(rel/3.7+2.51/(Re*np.sqrt(f))))**-2
    return f
Re = np.logspace(3, 8, 300); fig, ax = plt.subplots(figsize=(5.4, 3.8))
Rel = Re[Re >= 4000]
for i, rel in enumerate([0, 1e-5, 1e-4, 1e-3, 1e-2, 5e-2]):
    ff = np.array([colebrook(r, rel) if rel > 0 else (-2*np.log10(2.51/(r*0+1)) if False else colebrook(r, 1e-12)) for r in Rel])
    ax.loglog(Rel, ff, color=fs.C['krbcmg'[i]], ls=fs.LS[i], label=r'$\epsilon/D=%g$' % rel if rel else 'smooth')
Rl = np.logspace(2.8, 3.36, 20); ax.loglog(Rl, 64/Rl, 'k-', lw=2.2); ax.text(1.1e3, 0.09, r'$64/\mathrm{Re}_D$', fontsize=9)
Rb = np.logspace(3.5, 5, 20); ax.loglog(Rb, 0.3164*Rb**-0.25, 'k:', lw=0.8)
ax.axvspan(2300, 4000, color='0.9'); ax.set_xlim(6e2, 1e8); ax.set_ylim(6e-3, 0.12)
ax.set_xlabel(r'$\mathrm{Re}_D=U_bD/\nu$'); ax.set_ylabel(r'Darcy friction factor $f$'); ax.legend(fontsize=7, ncol=2, loc='upper right')
fs.save(fig, 'ch26_moody', params=dict(method='Colebrook fixed-point iteration, laminar 64/Re'))
for r, rel in [(1e5, 0), (1e5, 1e-3), (1e6, 1e-4), (1e7, 0), (4e4, 5e-4)]: print('colebrook', r, rel, colebrook(r, rel if rel else 1e-12))
# Stokes layer
fig, ax = plt.subplots(figsize=(5.2, 3.3)); y = np.linspace(0, 6, 400)
for i, wt in enumerate([0, np.pi/2, np.pi, 3*np.pi/2]):
    ax.plot(np.exp(-y)*np.cos(wt-y), y, color=fs.C['krbc'[i]], ls=fs.LS[i], label=r'$\omega t=%s$' % ['0', r'\pi/2', r'\pi', r'3\pi/2'][i])
ax.plot(np.exp(-y), y, color='0.6', lw=0.8); ax.plot(-np.exp(-y), y, color='0.6', lw=0.8)
ax.set_xlabel(r'$u/U_0$'); ax.set_ylabel(r'$y/\delta_s,\quad \delta_s=\sqrt{2\nu/\omega}$'); ax.legend(fontsize=8, loc='upper right')
fs.save(fig, 'ch26_stokeslayer')
# Sphere drag Morrison 2013
def cd_m(R): return 24/R+2.6*(R/5)/(1+(R/5)**1.52)+0.411*(R/263000)**-7.94/(1+(R/263000)**-8)+0.25*(R/1e6)/(1+R/1e6)
def cd_sn(R): return 24/R*(1+0.15*R**0.687)
def cd(R):
    w = np.clip((np.log10(R)-1.7)/(2.3-1.7), 0, 1); w = w*w*(3-2*w)
    return (1-w)*cd_sn(R)+w*cd_m(R)
R = np.logspace(-1, 7, 400); fig, ax = plt.subplots(figsize=(5.2, 3.5))
ax.loglog(R, cd(R), 'k-', label='sphere (correlations)'); ax.loglog(R[R < 1], 24/R[R < 1], 'r--', label=r'Stokes $24/\mathrm{Re}$'); ax.loglog(R[R<2], 24/R[R<2],'r--')
ax.set_xlabel(r'$\mathrm{Re}=UD/\nu$'); ax.set_ylabel(r'$C_D=F/(\rho U^2\pi D^2/8)$'); ax.set_ylim(0.05, 300); ax.axhline(0.47, color='b', ls=':'); ax.legend(loc='upper right', fontsize=8)
ax.text(2e3, 0.55, r'$\approx0.47$', color='b'); ax.annotate('drag crisis', xy=(3.5e5, 0.1), xytext=(1e6, 0.4), arrowprops=dict(arrowstyle='->'))
fs.save(fig, 'ch26_spheredrag', params=dict(correlation='Morrison 2013'))
for r in [1, 10, 100, 1e3, 1e5, 3e5, 1e6]: print('cd', r, cd(r))
# Stokes streamlines past sphere
a = 1.0; X, Y = np.meshgrid(np.linspace(-3, 3, 500), np.linspace(-3, 3, 500)); r = np.hypot(X, Y); r = np.where(r < a, np.nan, r)
sin2 = (Y/ np.hypot(X, Y))**2  # theta measured from flow axis x
psi = 0.5*r**2*sin2*(1-1.5*a/r+0.5*a**3/r**3); psiP = 0.5*r**2*sin2*(1-a**3/r**3)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
for k, (p, t) in enumerate([(psi, 'Stokes ($\\mathrm{Re}\\to0$)'), (psiP, 'potential ($\\mathrm{Re}\\to\\infty$, inviscid)')]):
    ax[k].contour(X, Y, p, levels=[0.0]+list(np.linspace(0.05, 4, 14)), colors='k', linewidths=0.6); ax[k].contour(X, -Y, p, levels=list(np.linspace(0.05, 4, 14)), colors='k', linewidths=0.6)
    ax[k].add_patch(plt.Circle((0, 0), a, color='0.8', ec='k')); ax[k].set_aspect('equal'); ax[k].set_xlabel('$x/a$'); ax[k].set_ylabel('$y/a$'); ax[k].text(-2.9, 2.5, t, fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch26_stokessphere')
# Rayleigh-Benard marginal
k = np.linspace(0.5, 8, 300); fig, ax = plt.subplots(figsize=(5.2, 3.3)); Ra = (np.pi**2+k**2)**3/k**2
ax.plot(k, Ra, 'k-', label='free-free: $(\\pi^2+k^2)^3/k^2$'); kc = np.pi/np.sqrt(2); ax.plot(kc, 27*np.pi**4/4, 'ro'); ax.axhline(1707.76, color='b', ls='--', label='rigid-rigid minimum 1708')
ax.text(kc+0.2, 27*np.pi**4/4-150, r'$657.5$ at $k=\pi/\sqrt{2}$', color='r', va='top'); ax.set_ylim(0, 4000); ax.set_xlim(0.5, 8)
ax.fill_between(k, Ra, 4000, color='0.92'); ax.text(5, 3300, 'unstable (convecting)'); ax.text(1.3, 300, 'stable (conduction)')
ax.set_xlabel(r'horizontal wavenumber $k$ (scaled with layer depth $d$)'); ax.set_ylabel(r'Rayleigh number $\mathrm{Ra}$'); ax.legend(loc='upper center', fontsize=8)
fs.save(fig, 'ch26_rb')
print('RB', 27*np.pi**4/4)
# Slider bearing
h1, h2 = 2.0, 1.0; xx = np.linspace(0, 1, 400); h = h1+(h2-h1)*xx; mu, U, L = 1, 1, 1
# dp/dx = 6 mu U (h-h*)/h^3 ; p(0)=p(1)=0
I0 = np.trapezoid(1/h**2, xx); I1 = np.trapezoid(1/h**3, xx); hs = I0/I1
dp = 6*mu*U*(h-hs)/h**3; p = np.concatenate([[0], np.cumsum(0.5*(dp[1:]+dp[:-1])*np.diff(xx))])
print('slider', hs, p[-1], 'W=', np.trapezoid(p, xx), 'analytic W (a=h1/h2=2)', 6*np.log(2)/ (1)**2 - 12/3 )
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.plot(xx, p/ (mu*U*L/h2**2), 'k-'); ax.set_xlabel('$x/L$'); ax.set_ylabel(r'$p\,h_2^2/(\mu UL)$')
ax2 = ax.twinx(); ax2.plot(xx, h/h2, 'b--'); ax2.set_ylabel('$h/h_2$ (gap, dashed)', color='b'); ax2.set_ylim(0, 3)
fs.save(fig, 'ch26_slider', params=dict(h1_over_h2=2))
