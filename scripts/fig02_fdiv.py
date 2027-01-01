from figstyle import *
fig,ax=plt.subplots(1,2,figsize=(6.8,3.0)); t=np.linspace(0.02,3,400)
G={r'KL: $t\ln t$':(t*np.log(t),'r','-'),r'rev. KL: $-\ln t$':(-np.log(t),'k','--'),r'TV: $\frac{1}{2}|t-1|$':(0.5*abs(t-1),'b','-.'),r'$\chi^2$: $(t-1)^2$':((t-1)**2,'c',':'),r'$H^2$: $(\sqrt{t}-1)^2$':((np.sqrt(t)-1)**2,'m',(0,(5,1,1,1,1,1))),r'JS: $\frac{1}{2}[t\ln t-(1+t)\ln\frac{1+t}{2}]$':(0.5*(t*np.log(t)-(1+t)*np.log((1+t)/2)),'g',(0,(1,1)))}
for k,(y,c,l) in G.items(): ax[0].plot(t,y,color=c,ls=l,label=k)
ax[0].plot(1,0,'ko',ms=4); ax[0].set_ylim(0,2); ax[0].set_xlim(0,3); ax[0].set_xlabel('$t=p/q$'); ax[0].set_ylabel('$f(t)$'); ax[0].legend(fontsize=7,loc='upper center',bbox_to_anchor=(0.5,-0.3),ncol=2)
p=np.linspace(0.002,0.998,500); q=0.5; kl=p*np.log(p/q)+(1-p)*np.log((1-p)/(1-q)); rkl=q*np.log(q/p)+(1-q)*np.log((1-q)/(1-p))
tv=abs(p-q); chi=(p-q)**2/q+(p-q)**2/(1-q); hel=(np.sqrt(p)-np.sqrt(q))**2+(np.sqrt(1-p)-np.sqrt(1-q))**2
ax[1].plot(p,kl,'r-',label=r'$D(P\|Q)$'); ax[1].plot(p,rkl,'k--',label=r'$D(Q\|P)$'); ax[1].plot(p,chi,'c:',label=r'$\chi^2(P\|Q)$'); ax[1].plot(p,hel,'m-.',label=r'$H^2$'); ax[1].plot(p,2*tv**2,'b-.',lw=1,label=r'Pinsker: $2\,\mathrm{TV}^2$')
ax[1].set_ylim(0,1.5); ax[1].set_xlim(0,1); ax[1].set_xlabel(r'$p$ in $P=\mathrm{Bern}(p)$, $Q=\mathrm{Bern}(1/2)$'); ax[1].set_ylabel('divergence [nat]'); ax[1].legend(fontsize=7.5,loc='upper center')
fig.tight_layout(); save(fig,'ch02_fdiv',params=dict(q=q))
assert np.all(kl>=2*tv**2-1e-12)
