"""Ch28 more: Pitot tube in compressible flow: (p0-p)/q vs Mach number (subsonic isentropic; supersonic Rayleigh Pitot formula) and stagnation-pressure ratio across a normal shock."""
from figstyle import *
g = 1.4; Ms = np.linspace(0.01, 0.999, 300); Mp = np.linspace(1.001, 4, 300)
sub = lambda M: ((1+(g-1)/2*M**2)**(g/(g-1))-1)/(0.5*g*M**2)
def rp(M):
    p02 = ((g+1)*M**2/2)**(g/(g-1))/((2*g*M**2-(g-1))/(g+1))**(1/(g-1)); p1_p01 = (1+(g-1)/2*M**2)**(-g/(g-1))
    return p02, p02*p1_p01   # p02/p1
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].plot(Ms, sub(Ms), 'k-', label='subsonic (isentropic)'); ax[0].plot(Ms, 1+Ms**2/4, 'r--', label=r'$1+M^2/4$')
p02p1 = np.array([rp(M)[0] for M in Mp]); ax[0].plot(Mp, (p02p1-1)/(0.5*g*Mp**2), 'b-.', label='supersonic (bow shock)')
ax[0].set_xlabel(r'Mach number $M$'); ax[0].set_ylabel(r'$(p_{\mathrm{pitot}}-p)/q$'); ax[0].legend(fontsize=7, loc='upper left'); ax[0].set_ylim(0.95, 2.1)
# note rp returns p02/p01 and p02/p1; recompute p02/p01 for ratio plot
ax[1].plot(Mp, [rp(M)[1] for M in Mp], 'k-'); ax[1].set_xlabel(r'upstream Mach number $M_1$'); ax[1].set_ylabel(r'$p_{02}/p_{01}$')
fig.tight_layout(); save(fig, 'ch28_more_pitot', params=dict(gamma=g))
for M in (0.3, 0.5, 1.5, 2.0): print(M, sub(M) if M<1 else (rp(M)[1]-1)/(0.5*g*M**2), rp(M) if M>1 else '')
