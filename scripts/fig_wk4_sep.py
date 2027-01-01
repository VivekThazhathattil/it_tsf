"""wk4: Falkner-Skan profiles (shear vanishing at separation) and Thwaites separation on a cylinder."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, C, LS
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from scipy.integrate import solve_bvp
EM = 10.0; eta_g = np.linspace(0, EM, 400)
def bvp(beta, guess=None):
    if guess is None: guess = np.vstack([eta_g-1+np.exp(-eta_g), 1-np.exp(-eta_g), np.exp(-eta_g)*0.5]); x = eta_g
    else: x, guess = guess
    return solve_bvp(lambda t, y: np.vstack([y[1], y[2], -y[0]*y[2]-beta*(1-y[1]**2)]), lambda a, b: [a[0], a[1], b[1]-1], x, guess, tol=1e-6, max_nodes=50000)
res = {}; sols = {}
prev = None
for b in [0.0, 0.5, 1.0]:
    pass
def run(seq):
    prev = None
    for b in seq:
        s = bvp(b, prev)
        if not s.success: print('fail', b); break
        prev = (s.x, s.y); res[round(b, 5)] = s.y[2, 0]; sols[round(b, 5)] = s
run([0.0, -0.01, -0.03, -0.06, -0.1, -0.13, -0.16, -0.18, -0.19, -0.192, -0.194, -0.196, -0.197, -0.198, -0.1985, -0.1988])
run([0.0, 0.1, 0.3, 0.6, 1.0])
print('beta=0 f2(0)=%.5f (Blasius 0.46960)' % res[0.0]); print('beta=1 f2(0)=%.5f' % res[1.0])
print('beta=-0.19884 f2(0)=%.5f' % res[-0.1988])
extra = [-0.05, -0.15, 0.2, 0.5, -0.17]
run([-0.0, -0.05, -0.1, -0.15, -0.17])
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.3))
eta = np.linspace(0, 8, 400)
for i, b in enumerate([1.0, 0.0, -0.1, -0.19]):
    b = round(b, 5)
    if b not in sols: run([0.0, -0.1, -0.19]) if b == -0.19 else None
    ax[0].plot(sols[b].sol(eta)[1], eta, color='krbc'[i], ls=LS[i], label=r'$\beta=%.2f$' % b)
ax[0].set_xlabel(r"$u/U_e$"); ax[0].set_ylabel(r"$\eta$"); ax[0].set_ylim(0, 6); ax[0].legend(loc='upper left', bbox_to_anchor=(0.0, 0.88))
bs = np.array(sorted(res)); ax[1].plot(bs, [res[x] for x in bs], 'k-o', ms=3); ax[1].axhline(0, color='r', ls='--', lw=1)
ax[1].axvline(-0.19884, color='b', ls=':'); ax[1].set_xlabel(r"$\beta$"); ax[1].set_ylabel(r"wall shear $f''(0)$")
# Thwaites on the cylinder, R=1, U_inf=1 (lambda independent of Re)
th = np.linspace(1e-4, np.pi, 4000)
def lam_l(th, Ue):
    dUe = np.gradient(Ue, th); I = cumulative_trapezoid(Ue**5, th, initial=0); th2 = 0.45*I/Ue**6
    lam = th2*dUe
    l = np.where(lam >= 0, 0.22+1.57*lam-1.8*lam**2, 0.22+1.402*lam+0.018*lam/(lam+0.107))
    return lam, l, th2
Ue_p = 2*np.sin(th)
nodes = np.deg2rad([0, 10, 20, 25, 40, 55, 70, 80, 100, 180]); cps = [1, 1-4*np.sin(np.deg2rad(10))**2, 1-4*np.sin(np.deg2rad(20))**2, 1-4*np.sin(np.deg2rad(25))**2, -0.55, -1.05, -1.2, -1.0, -1.0, -1.0]
Cp_m = PchipInterpolator(nodes, cps)(th); Ue_m = np.sqrt(np.maximum(1-Cp_m, 1e-3))
out = {}
for name, Ue, c, ls in [('potential', Ue_p, 'k', '-'), ('model', Ue_m, 'r', '--')]:
    lam, l, th2 = lam_l(th, Ue); k = np.where(lam < -0.082)[0]; sep = np.rad2deg(th[k[0]]) if len(k) else np.nan; out[name] = sep
    m = th < np.deg2rad(150) if name == 'potential' else th < np.deg2rad(150)
    sh = Ue*l/np.sqrt(th2)  # proportional to wall shear (times 1/sqrt(Re))
    ax[2].plot(np.rad2deg(th[m]), np.where(np.arange(len(th)) < (k[0] if len(k) else len(th)), sh, np.nan)[m], color=c, ls=ls, label='%s: $%.0f^\\circ$' % (name, sep))
    print(name, 'Thwaites separation at %.1f deg' % sep)
ax[2].axhline(0, color='b', ls=':', lw=1); ax[2].set_xlabel(r"$\theta$ (deg)"); ax[2].set_ylabel(r"wall shear (Thwaites, scaled)"); ax[2].set_ylim(0, 8); ax[2].legend()
for a, t in zip(ax, 'abc'): a.text(0.03, 0.93, '(%s)' % t, transform=a.transAxes)
fig.subplots_adjust(wspace=0.4)
fs.save(fig, 'ch26_wk4_sep', params=dict(thwaites_sep_deg=out, fs_f2_blasius=float(res[0.0]), fs_f2_sep=float(res[-0.1988]), model_cp_nodes_deg_cp=list(zip(np.rad2deg(nodes).round(0), np.round(cps, 3)))))
np.save(os.path.join(fs.ROOT, 'notes', 'onenote', 'wk4_cp_model.npy'), np.c_[th, Cp_m])
# print model Cp/Ue and lambda at some angles
lam, l, th2 = lam_l(th, Ue_m)
for a in [30, 60, 70, 80, 90]:
    i = np.argmin(abs(np.rad2deg(th)-a)); print(a, 'Cp=%.3f Ue=%.3f lam=%.4f l=%.4f' % (Cp_m[i], Ue_m[i], lam[i], l[i]))
lam, l, th2 = lam_l(th, Ue_p)
for a in [30, 60, 90, 100, 108]:
    i = np.argmin(abs(np.rad2deg(th)-a)); print('pot', a, 'lam=%.4f l=%.4f' % (lam[i], l[i]))
