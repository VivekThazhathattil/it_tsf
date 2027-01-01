from figstyle import *
rng=np.random.default_rng(11); N=1000000; B=60
def mi(x,y):
    c,_,_=np.histogram2d(x,y,bins=B); p=c/c.sum(); px=p.sum(1);py=p.sum(0); m=p>0
    return (p[m]*np.log2(p[m]/np.outer(px,py)[m])).sum()
x=rng.standard_normal(N); sig=np.linspace(0.3,2.0,12); mq=[];ml=[];cq=[]
for s in sig:
    e=s*rng.standard_normal(N); yq=x**2+e; yl=x+e; mq.append(mi(x,yq)); ml.append(mi(x,yl)); cq.append(np.corrcoef(x,yq)[0,1])
print(np.round(sig,2),np.round(mq,3),np.round(ml,3),np.round(np.abs(cq),4),np.round(0.5*np.log2(1+1/sig**2),3))
i=np.argmin(abs(sig-0.3)); print(sig[i],mq[i],ml[i])
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(x[:3000],(x**2+0.3*rng.standard_normal(N))[:3000],'k.',ms=1.5); ax[0].set_xlabel(r'$X$'); ax[0].set_ylabel(r'$Y=X^2+0.3\,Z$'); ax[0].set_xlim(-3.5,3.5)
ax[1].plot(sig,mq,'r',ls='--',marker='s',ms=3,label=r'$Y=X^2+\sigma_nZ$ (zero correlation)'); ax[1].plot(sig,ml,'k',marker='o',ms=3,label=r'$Y=X+\sigma_nZ$')
ax[1].plot(sig,0.5*np.log2(1+1/sig**2),'b',ls=':',label=r'$\frac12\log_2(1+1/\sigma_n^2)$'.replace(r'\frac12','0.5')); ax[1].set_xlabel(r'noise level $\sigma_n$'); ax[1].set_ylabel(r'$I(X;Y)$ [bits]'); ax[1].legend(fontsize=7.5)
fig.tight_layout(); save(fig,'ch03_more_mi',params=dict(N=N,bins=B,seed=11))
