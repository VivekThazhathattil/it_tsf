"""Floquet growth of Kelvin modes in the linear elliptical flow u=(-(1+e)y,(1-e)x,0): Waleffe 9/16 e check."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
from scipy.integrate import solve_ivp
def sigma(th, e, nu=0.0, ph=0.0):
    A = np.array([[0, -(1+e), 0], [1-e, 0, 0], [0, 0, 0.]])
    T = 2*np.pi/np.sqrt(1-e**2)
    k0 = np.array([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)])
    a = np.cross(k0, [0, 0, 1.]); a = a/np.linalg.norm(a) if np.linalg.norm(a) > 1e-12 else np.array([1., 0, 0])
    b = np.cross(k0, a)
    def rhs(t, y):
        k = y[:3]; k2 = k@k; out = [-A.T@k]
        for i in range(2):
            u = y[3+3*i:6+3*i]; out.append(2*k*(k@(A@u))/k2 - A@u - nu*k2*u)
        return np.concatenate(out)
    y0 = np.concatenate([k0, a, b])
    s = solve_ivp(rhs, [0, T], y0, rtol=1e-10, atol=1e-12)
    yT = s.y[:, -1]
    # monodromy in basis (a,b) -> project final u onto (a,b) of the initial plane (k returns to k0)
    M = np.array([[yT[3:6]@a, yT[6:9]@a], [yT[3:6]@b, yT[6:9]@b]])
    return np.log(np.max(np.abs(np.linalg.eigvals(M))))/T
if __name__ == '__main__':
    th = np.unique(np.concatenate([np.linspace(0.05, np.pi/2-0.02, 70), np.linspace(0.8, 1.2, 120)])); es = [0.05, 0.1, 0.2]
    fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.3)); fig.subplots_adjust(wspace=0.32)
    for e, c, l in zip(es, 'rbk', LS):
        s = np.array([sigma(t, e) for t in th]); ax[0].plot(np.degrees(th), s/e, c, ls=l, label=r'$\varepsilon=%.2f$' % e)
        print('eps', e, 'max sigma/eps', s.max()/e, 'at theta', np.degrees(th[s.argmax()]))
    ax[0].axhline(9/16, color='g', ls=':', lw=1); ax[0].axvline(60, color='g', ls=':', lw=1)
    ax[0].set_xlabel(r'wave-vector angle $\theta$ to the axis (deg)'); ax[0].set_ylabel(r'$\sigma/\varepsilon$'); ax[0].set_xlim(40, 80); ax[0].legend(loc='upper left')
    ee = np.array([0.01,0.02,0.04,0.06,0.1,0.15,0.2,0.3,0.4]); sm = []
    for e in ee:
        r = [sigma(t, e) for t in np.linspace(np.pi/3-1.5*e, np.pi/3+0.5*e, 41)]; sm.append(max(r))
    ax[1].plot(ee, np.array(sm)/ee, 'ko-', ms=3, label='Floquet, maximum over $\\theta$'); ax[1].axhline(9/16, color='r', ls='--', label=r'Waleffe $9/16$ (small $\varepsilon$)')
    ax[1].set_xlabel(r'strain/rotation ratio $\varepsilon$'); ax[1].set_ylabel(r'$\sigma_{\max}/\varepsilon$'); ax[1].set_ylim(0.50, 0.58); ax[1].legend(loc='lower left')
    print('sm/eps', np.round(np.array(sm)/ee, 4))
    fs.save(fig, 'ch27_cy_elliptic', params=dict(eps=es))
