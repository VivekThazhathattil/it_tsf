"""Information view of filtering (Gaussian-mode model) and a priori model skill on Burgers data (ch14 more3)."""
from figstyle import *
from scipy.integrate import trapezoid
from scipy.optimize import brentq
import fig14_more3_dynneg as dn
import fig13_more3_bits as bt
k, E, sig2, dof, eta = bt.k, bt.E, bt.sig2, bt.dof, bt.eta; Lk = 0.9487
theta = 10**bt.theta_for(1e-4)
def bits_unf(): return trapezoid(0.5*np.log2(1+sig2/theta)*dof, k)
def bits_g(D): return trapezoid(0.5*np.log2(1+np.exp(-D**2*k**2/12)*sig2/theta)*dof, k)
def bits_s(D): m = k <= np.pi/D; return trapezoid(m*0.5*np.log2(1+sig2/theta)*dof, k)
if __name__ == '__main__':
    B0 = bits_unf(); print('total bits (noise level D/k=1e-4)', B0)
    ns = np.array([1, 2, 4, 8, 12, 16, 32, 64, 128]); 
    for n in ns: D = Lk/n; print('L/D', n, 'Delta/eta %.0f' % (D/eta), 'sharp retained %.4f gauss retained %.4f' % (bits_s(D)/B0, bits_g(D)/B0))
    Dr = np.logspace(-3, 0, 50)*Lk; bs = np.array([bits_s(D) for D in Dr])/B0; bg = np.array([bits_g(D) for D in Dr])/B0
    import fig14_more3_resolved as rs
    es = np.array([rs.fr(D, 'sharp') for D in Dr]); eg = np.array([rs.fr(D, 'gauss') for D in Dr])
    # a priori on Burgers
    u = dn.dns(); res = []
    for D in (0.02, 0.05, 0.1):
        ub = dn.fl(u, D); g = dn.dx_(ub); tau = dn.fl(u*u, D)-ub**2; F = -0.5*dn.dx_(tau)
        Fc = -0.5*dn.dx_((D**2/12)*g**2); Cs = np.mean(F*dn.dx_(dn.fl(u, D)*0+D**2*np.abs(g)*g))/np.mean(dn.dx_(D**2*np.abs(g)*g)**2)
        Fs = dn.dx_(Cs*D**2*np.abs(g)*g); corr = lambda a, b: np.corrcoef(a, b)[0, 1]
        rc, rs_ = corr(F, Fc), corr(F, Fs); I = lambda r: -0.5*np.log2(1-r**2)
        res.append((D, rc, rs_, I(rc), I(rs_), Cs)); print('D', D, 'corr clark %.3f smag %.3f' % (rc, rs_), 'I(bits) clark %.2f smag %.2f' % (I(rc), I(rs_)), 'Cs_fit %.3f' % Cs)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ax[0].semilogx(Dr/Lk, es, 'k-', label='energy retained, sharp'); ax[0].semilogx(Dr/Lk, bs, 'r--', label='information retained, sharp'); ax[0].semilogx(Dr/Lk, bg, 'b-.', label='information retained, Gaussian')
    ax[0].set_xlabel(r'$\Delta/L$'); ax[0].set_ylabel('retained fraction'); ax[0].set_ylim(0, 1.4); ax[0].legend(loc='upper right', fontsize=7)
    ax[1].plot(np.array([r[0] for r in res]), [r[3] for r in res], 'ko-', label='gradient (Clark) model'); ax[1].plot(np.array([r[0] for r in res]), [r[4] for r in res], 'rs--', label='Smagorinsky-type model')
    ax[1].set_xlabel(r'filter width $\Delta$'); ax[1].set_ylabel(r'$-\frac{1}{2}\log_2(1-\rho^2)$ (bits per point)'); ax[1].legend(loc='upper right', fontsize=7)
    fig.tight_layout(); save(fig, 'ch14_more3_info', params=dict(noise='D/k=1e-4 water level', burgers=dict(N=dn.N, nu=dn.nu, T=dn.T)))
