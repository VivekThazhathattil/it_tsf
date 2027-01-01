"""Hand-checkable SGS example: u = a sin x + b sin 8x, Gaussian filter of width Delta (ch14 more3)."""
from figstyle import *
a, b, m, D = 1.0, 0.5, 8, 0.6
x = np.linspace(0, 2*np.pi, 2000, endpoint=False); G = lambda kk: np.exp(-D**2*kk**2/24)
g1, gm, g2m, gmp, gmm = G(1), G(m), G(2*m), G(m+1), G(m-1)
ub = a*g1*np.sin(x)+b*gm*np.sin(m*x)
# u^2 = (a^2+b^2)/2 - a^2/2 cos2x - b^2/2 cos2mx + ab[cos((m-1)x)-cos((m+1)x)]
u2b = (a*a+b*b)/2 - a*a/2*G(2)*np.cos(2*x) - b*b/2*g2m*np.cos(2*m*x) + a*b*(gmm*np.cos((m-1)*x)-gmp*np.cos((m+1)*x))
tau = u2b-ub**2
gx = a*g1*np.cos(x)+m*b*gm*np.cos(m*x); S = gx
Pi = -0.5*0  # placeholder
# 1-D Burgers: u_t + (u^2/2)_x = ..., filtered: ub_t + ub ub_x = -(tau/2)_x ; kinetic-energy transfer to SGS: Pi = (tau/2)_x * ub ... use Pi = -tau * ub_x /2*(-1)
Pi = -0.5*tau*gx   # energy drained from resolved scales per unit mass (>0 forward) up to a flux divergence
if __name__ == '__main__':
    print('gains', g1, gm, g2m, gmp, gmm, 'G(2)', G(2))
    print('u var', (a*a+b*b)/2, 'resolved var', (a*g1)**2/2+(b*gm)**2/2, '<tau>', tau.mean(), 'check', (a*a+b*b)/2-((a*g1)**2/2+(b*gm)**2/2))
    print('analytic <tau>', (a*a*(1-g1**2)+b*b*(1-gm**2))/2, 'min tau', tau.min(), 'max tau', tau.max(), '<Pi>', Pi.mean(), 'frac Pi<0', np.mean(Pi < 0))
    # <Pi> analytic: -0.5<tau gx>: only cross terms
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ax[0].plot(x, a*np.sin(x)+b*np.sin(m*x), 'k-', label='$u$'); ax[0].plot(x, ub, 'r--', label=r'$\overline{u}$'); ax[0].plot(x, tau, 'b-.', label=r'$\tau$'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('velocity or velocity$^2$'); ax[0].legend(loc='upper right', ncol=3, fontsize=7); ax[0].set_ylim(-2, 2.6)
    ax[1].plot(x, Pi, 'k-', label=r'$-\tau\,\partial_x\overline{u}/2$'); ax[1].axhline(Pi.mean(), color='r', ls='--', label='mean'); ax[1].axhline(0, color='g', ls=':'); ax[1].set_xlabel('$x$'); ax[1].set_ylabel('local energy transfer'); ax[1].legend(loc='upper right', fontsize=7)
    save(fig, 'ch14_more3_twomode', params=dict(a=a, b=b, m=m, Delta=D))
