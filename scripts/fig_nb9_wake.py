"""nb9: absolute growth rate omega_{0,i} of the tanh mixing layer U=1+R tanh y versus the velocity ratio R, with the pinch-point (saddle) procedure (ch27)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import fsolve, brentq
# ---------- (b) tanh mixing layer
Lm, M = 14., 300; hm = 2*Lm/M; ym = -Lm+hm*np.arange(1, M); sm = 1/np.cosh(ym)**2
D2m = (np.diag(-2*np.ones(M-1))+np.diag(np.ones(M-2), 1)+np.diag(np.ones(M-2), -1))/hm**2
def mix_c(alpha, R, cguess=None):
    U = 1+R*np.tanh(ym); Upp = -2*R*np.tanh(ym)*sm
    C = np.diag(U)-np.linalg.solve(D2m-alpha**2*np.eye(M-1), np.diag(Upp)); c = np.linalg.eigvals(C)
    return c[np.argmax(c.imag)] if cguess is None else c[np.argmin(np.abs(c-cguess))]
def saddle(R, a0, c0):
    st = {'c': c0}
    def om(a): c = mix_c(a, R, st['c']); st['c'] = c; return a*c
    def F(v):
        a = v[0]+1j*v[1]; d = 1e-4; g = (om(a+d)-om(a-d))/(2*d); return [g.real, g.imag]
    sol = fsolve(F, [a0.real, a0.imag], xtol=1e-10); a = sol[0]+1j*sol[1]
    return a, om(a), np.abs(F(sol)).max(), st['c']
Rs = np.array([2.0, 1.6, 1.4, 1.35, 1.3, 1.25]); res = []
a_g = None
for R in Rs:
    if a_g is None:
        als = np.linspace(0.1, 0.9, 33); g = [al_*mix_c(al_, R).imag for al_ in als]; a_g = als[int(np.argmax(g))]+0j
    c0 = mix_c(a_g, R); a0, w0, rr, c1 = saddle(R, a_g, c0); res.append((R, a0, w0, rr)); a_g = a0
    print('R=%.2f saddle alpha0=%.4f%+.4fi omega0=%.5f%+.5fi residual %.1e' % (R, a0.real, a0.imag, w0.real, w0.imag, rr), flush=True)
res = np.array([(r, a.real, a.imag, w.real, w.imag, e) for r, a, w, e in res])
f = lambda R: np.interp(R, res[::-1, 0], res[::-1, 4]); 
idx = np.argsort(res[:, 0]); Rc = brentq(lambda R: np.interp(R, res[idx, 0], res[idx, 4]), 1.25, 1.6); print('threshold R_c (interpolated)', Rc)
als = np.linspace(0.05, 1.0, 20)
tem = {R: np.array([max(0, al_*mix_c(al_, R).imag) for al_ in als]) for R in (1.4, 2.0)}
for R in tem: print('R=%.1f max temporal growth %.4f at alpha %.2f' % (R, tem[R].max(), als[np.argmax(tem[R])]))
fig, ax = plt.subplots(1, 2, figsize=(8.8, 3.3))
for R, col, ls in ((1.4, 'k', '-'), (2.0, 'r', '--')):
    ax[0].plot(als, tem[R], color=col, ls=ls, label='$R=%.1f$: real $\\alpha$' % R)
    w0 = np.interp(R, res[idx, 0], res[idx, 4]); ax[0].axhline(w0, color=col, ls=':', lw=1)
ax[0].set_xlabel('wavenumber $\\alpha$ ($\\delta=1$)'); ax[0].set_ylabel('growth rate'); ax[0].legend(loc='upper right'); ax[0].text(0.03, 0.92, '(a)', transform=ax[0].transAxes)
ax[1].plot(res[idx, 0], res[idx, 4], 'ko-', ms=3, label='$\\omega_{0,i}$ at the saddle'); ax[1].axhline(0, color='0.5', lw=0.8)
ax[1].axvline(Rc, color='r', ls='--', label='$R_c=%.3f$' % Rc); ax[1].set_xlabel('velocity ratio $R$'); ax[1].set_ylabel('absolute growth rate $\\omega_{0,i}$'); ax[1].legend(loc='upper left'); ax[1].text(0.85, 0.08, '(b)', transform=ax[1].transAxes)
fig.tight_layout(); fs.save(fig, 'ch27_note_wake', params=dict(Lm=Lm, M=M))
