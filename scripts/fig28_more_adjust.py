"""Ch28 more: Rossby geostrophic adjustment of a step in surface height (linear shallow water): final state eta=-a sgn(x)(1-exp(-|x|/Ld)), v=a sqrt(g/H) exp(-|x|/Ld); and Ld vs latitude."""
from figstyle import *
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0)); x = np.linspace(-4, 4, 801)
ax[0].plot(x, -np.sign(x), 'k-', label=r'initial $\eta_0/a$'); ax[0].plot(x, -np.sign(x)*(1-np.exp(-abs(x))), 'r--', label=r'final $\eta/a$')
ax[0].plot(x, np.exp(-abs(x)), 'b-.', label=r'final $v/(a\sqrt{g/H})$'); ax[0].set_xlabel(r'$x/L_d$'); ax[0].set_ylabel('scaled height / velocity'); ax[0].legend(fontsize=7, loc='upper right'); ax[0].set_ylim(-1.2, 2.0)
g = 9.81; Om = 7.292e-5; lat = np.linspace(5, 80, 200); f = 2*Om*np.sin(np.radians(lat))
for H, ls, c in [(4000, '-', 'k'), (1000, '--', 'r'), (100, '-.', 'b')]: ax[1].semilogy(lat, np.sqrt(g*H)/f/1e3, ls, color=c, label=f'$H={H}$ m')
ax[1].set_xlabel(r'latitude $\varphi$ (degrees)'); ax[1].set_ylabel(r'$L_d=\sqrt{gH}/f$ (km)'); ax[1].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch28_more_adjust', params=dict(g=g, Omega=Om))
print(np.sqrt(g*100)/(2*Om*np.sin(np.radians(45)))/1e3, np.sqrt(g*4000)/(2*Om*np.sin(np.radians(45)))/1e3)
