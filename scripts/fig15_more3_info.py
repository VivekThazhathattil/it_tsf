"""Information rate of inflow turbulence: Kolmogorov-Szego innovation and Gaussian rate-distortion (ch15 more3)."""
from figstyle import *
from scipy.integrate import trapezoid
from scipy.optimize import brentq
from scipy.special import gamma
dt = 2e-5; TI = 1e-3; n = TI/dt; J = np.sqrt(np.pi)/2*gamma(1/3)/gamma(5/6); f0 = 1/(4*TI*J)
nu = np.linspace(1e-6, 0.5, 200001); f = nu/dt
Sk = 4*TI/(1+(f/f0)**2)**(5/6); Sg = np.exp(-4*np.pi*n**2*nu**2)
def norm(S): return S/(2*trapezoid(S, nu))              # per-sample PSD on (-1/2,1/2) with unit variance: two-sided
def kszego(S): S = norm(S); return np.exp(2*trapezoid(np.log(S), nu)) # innovation variance (variance 1)
def rate(S, theta): S = norm(S); return 2*trapezoid(0.5*np.log2(np.maximum(S/theta, 1)), nu)
def dist(S, theta): S = norm(S); return 2*trapezoid(np.minimum(S, theta), nu)
if __name__ == '__main__':
    for nm, S in (('von Karman', Sk), ('Gaussian', Sg)):
        print(nm, 'innovation var %.3g' % kszego(S), 'entropy-rate gap bits/sample %.2f' % (-0.5*np.log2(kszego(S))))
        for D in (1e-2, 1e-3, 1e-4):
            th = np.exp(brentq(lambda lt: dist(S, np.exp(lt))-D, -80, 5)); print('  D=%g  bits/sample %.3f  theta %.3g' % (D, rate(S, th), th))
    Ds = np.logspace(-6, -1, 25); Rk = []; Rg = []
    for D in Ds:
        for S, L in ((Sk, Rk), (Sg, Rg)): th = np.exp(brentq(lambda lt: dist(S, np.exp(lt))-D, -90, 5)); L.append(rate(S, th))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ax[0].loglog(f[::400], Sk[::400]/Sk[0], 'k-', label='von Karman-type'); ax[0].loglog(f[::400], Sg[::400], 'r--', label='Gaussian filter'); ax[0].set_xlabel('frequency (Hz)'); ax[0].set_ylabel('PSD / PSD(0)'); ax[0].legend(loc='lower left'); ax[0].set_ylim(1e-14, 2)
    ax[1].loglog(Ds, Rk, 'k-', label='von Karman-type'); ax[1].loglog(Ds, Rg, 'r--', label='Gaussian filter'); ax[1].set_xlabel('relative distortion $D/\\sigma^2$'); ax[1].set_ylabel('bits per sample'); ax[1].legend(loc='upper right')
    save(fig, 'ch15_more3_info', params=dict(dt=dt, TI=TI))
