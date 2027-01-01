from figstyle import *
P=np.linspace(0,2.2,300);nu=1.5;lev=1/(2*nu)
fig,ax=plt.subplots(figsize=(5.2,3.2))
for s2,c,l in ((0.5,'r','-'),(1.0,'b','--'),(2.0,'g','-.')):
    ax.plot(P,1/(2*(s2+P)),color=c,ls=l,label=rf'$\sigma^2={s2}$')
    Ps=max(nu-s2,0);ax.plot([Ps],[1/(2*(s2+Ps))],'o',color=c)
ax.axhline(lev,color='k',ls=':');ax.text(1.65,lev+0.03,r'common marginal value $1/(2\nu)$',ha='center',fontsize=8)
ax.set_xlabel(r'power already given to the channel $P_j$');ax.set_ylabel(r'$\partial C_j/\partial P_j$ [nat/power]');ax.legend();ax.set_xlim(0,2.2);ax.set_ylim(0,1.05)
save(fig,'ch07_marginal',params=dict(nu=nu))
print([max(nu-s,0) for s in (0.5,1,2)])
