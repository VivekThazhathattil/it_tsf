"""Ch24 kinematics figures: Knudsen map, path/streak/streaklines, deformation of a material circle."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
# --- Knudsen map ---
kB, T, d = 1.380649e-23, 288., 3.7e-10
p = np.logspace(-3, 6, 200); lam = kB*T/(np.sqrt(2)*np.pi*d**2*p)
fig, ax = plt.subplots(figsize=(6, 4))
for Kn, ls, c in zip([1e-3, 1e-2, 1e-1, 10], LS, 'krbc'):
    ax.loglog(p, lam/Kn, c, ls=ls, label=rf'$\mathrm{{Kn}}={Kn:g}$')
pts = [('turbulence: $\\eta=0.24$ mm at 1 atm', 1.013e5, 2.4e-4, (-120, 12), 'o'), ('microchannel 1 $\\mu$m at 1 atm', 1.013e5, 1e-6, (-150, 18), 's'),
       ('capsule 1 m at 100 km', 3.2e-2, 1., (10, 14), '^'), ('sensor gap 100 nm at 1 atm', 1.013e5, 1e-7, (-150, -18), 'D')]
for lab, pp, LL, off, m in pts:
    ax.plot(pp, LL, 'k'+m, mfc='none'); ax.annotate(lab, (pp, LL), xytext=off, textcoords='offset points', fontsize=7, arrowprops=dict(arrowstyle='-', lw=.5))
ax.set_xlabel('pressure $p$ (Pa)'); ax.set_ylabel('flow length scale $L$ (m)'); ax.set_ylim(1e-8, 1e4); ax.set_xlim(1e-3, 1e6)
ax.legend(loc='upper right', ncol=2, fontsize=8); fs.save(fig, 'ch24_knudsen', params=dict(T=T, d=d))
# --- path/streak/stream lines for u=U, v=V sin(wt) ---
U, V, w = 1., 1., 2*np.pi; Tn = 1.75
fig, axs = plt.subplots(1, 3, figsize=(10, 2.9), sharey=True)
x = np.linspace(0, 1.8, 100)
for t, ls, c in zip([0.25, 0.5, 0.75, 0.0], LS, 'krbc'):
    for y0 in [0, .25, .5]:
        axs[0].plot(x, y0 + V/U*np.sin(w*t)*x, c, ls=ls, label=f'$t={t}$' if y0 == 0 else None)
axs[0].set_title(''); axs[0].legend(loc='lower right', ncol=2, fontsize=6)
t = np.linspace(0, Tn, 400)
for y0, c in zip([0, .25, .5], 'krb'): axs[1].plot(U*t, y0 + V/w*(1-np.cos(w*t)), c)
s = np.linspace(0, Tn, 600)
for y0, c in zip([0], 'k'): pass
axs[2].plot(U*(Tn-s), V/w*(np.cos(w*s)-np.cos(w*Tn)), 'k', label='streakline')
axs[2].plot(U*t, V/w*(1-np.cos(w*t)), 'r--', label='pathline')
axs[2].legend(loc='upper right', fontsize=8)
for a, l in zip(axs, ['streamlines at four instants', 'pathlines of particles released at $t=0$ from $y_0=0,0.25,0.5$', 'streakline vs pathline']):
    a.set_xlabel('$x$'); a.set_xlim(0, 1.8)
axs[0].set_ylabel('$y$'); axs[0].set_ylim(-1.0, 1.4)
fs.save(fig, 'ch24_pathlines', params=dict(U=U, V=V, omega=w, T=Tn))
# --- deformation of a material circle ---
th = np.linspace(0, 2*np.pi, 200); X, Y = np.cos(th), np.sin(th)
def maps():
    e = 0.5; yield 'pure strain $u=\\epsilon(x,-y)$', (X*np.exp(e), Y*np.exp(-e))
    a = 0.8; yield 'solid-body rotation', (X*np.cos(a)-Y*np.sin(a), X*np.sin(a)+Y*np.cos(a))
    g = 1.0; yield 'simple shear $u=\\gamma y$', (X+g*Y, Y)
fig, axs = plt.subplots(1, 3, figsize=(10, 3.1))
for a, (n, (xx, yy)) in zip(axs, maps()):
    a.plot(X, Y, 'k--'); a.plot(xx, yy, 'r'); a.set_aspect('equal'); a.set_xlim(-2.8, 2.8); a.set_ylim(-2, 2)
    a.plot([0, xx[0]], [0, yy[0]], 'b-'); a.plot([0, xx[50]], [0, yy[50]], 'b-')
    a.set_xlabel('$x$'); a.set_ylabel('$y$')
fs.save(fig, 'ch24_deform', params=dict(eps_t=0.5, rot=0.8, gamma_t=1.0))
