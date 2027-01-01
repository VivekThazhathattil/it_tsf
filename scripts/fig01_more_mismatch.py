from figstyle import *
P=0.1; q=np.linspace(0.005,0.6,500)
ce=-(P*np.log2(q)+(1-P)*np.log2(1-q)); H=-(P*np.log2(P)+(1-P)*np.log2(1-P))
for qq in (0.5,0.01,0.2): print(qq,-(P*np.log2(qq)+(1-P)*np.log2(1-qq)),-(P*np.log2(qq)+(1-P)*np.log2(1-qq))-H)
r=np.logspace(-1,1,400)
dg=np.log2(r)+(1/r**2-1)/(2*np.log(2))   # code built for sigma_Q = r sigma_P, true sigma_P
dg=np.log2(r)+(1/r**2-1)/(2*np.log(2))
for rr in (0.5,2,3): print(rr,np.log2(rr)+(1/rr**2-1)/(2*np.log(2)))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(q,ce,'k',label=r'$\mathrm{E}\,L=H(P)+D(P\|Q)$'); ax[0].axhline(H,color='r',ls='--',label=r'$H(P)=0.469$'); ax[0].axvline(P,color='b',ls=':',lw=1)
ax[0].set_xlabel(r'$q$ assumed in the code design'); ax[0].set_ylabel('bits per symbol'); ax[0].legend(fontsize=8); ax[0].set_ylim(0,3)
ax[1].semilogx(r,dg,'k'); ax[1].axhline(0,color='r',ls='--',lw=1); ax[1].set_xlabel(r'$\sigma_Q/\sigma_P$ (assumed / true width)'); ax[1].set_ylabel(r'extra bits per sample'); ax[1].set_ylim(-0.1,3)
fig.tight_layout(); save(fig,'ch01_more_mismatch',params=dict(P=P))
