from figstyle import *
p = np.linspace(1e-6, 1, 800)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.9))
ax[0].plot(p, p*np.log2(p), 'k-'); ax[0].set_xlabel(r'$p$'); ax[0].set_ylabel(r'$\phi(p)=p\log_2p$')
kb = lambda p, q: p*np.log2(p/q)+(1-p)*np.log2((1-p)/(1-q))
pp = np.linspace(1e-6, 1-1e-6, 800); ax[1].plot(pp, kb(pp, .3), 'k-', label=r'$P_0=\mathrm{Bern}(0.3)$')
ax[1].plot([0],[0],'ro',ms=4); ax[1].plot([0.02,1],[2.7,2.7],'r--'); ax[1].text(.3,2.5,r'$P_0(1)=0$: $D=+\infty$ for every $p>0$',color='r',fontsize=8)
ax[1].set_ylim(0, 3); ax[1].set_xlabel(r'$p=P(1)$'); ax[1].set_ylabel(r'$D(\mathrm{Bern}(p)\,\|\,P_0)$ (bits)'); ax[1].legend(loc='upper center', fontsize=7)
fig.tight_layout(); save(fig, 'ch03_plogp')
