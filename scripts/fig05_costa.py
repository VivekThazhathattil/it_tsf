from figstyle import *
P,N=1.0,1.0
def R(a,Q): return .5*np.log2(P*(P+Q+N)/(P*Q*(1-a)**2+N*(P+a*a*Q)))
def Rcov(a,Q):
    # U=X+aS, Y=X+S+Z, S~N(0,Q); mutual infos from Gaussian covariances
    vU=P+a*a*Q; vY=P+Q+N; cUY=P+a*Q; cUS=a*Q
    IUY=-.5*np.log2(1-cUY**2/(vU*vY)); IUS=-.5*np.log2(1-cUS**2/(vU*Q)); return IUY-IUS
a=np.linspace(0,1.2,601); fig,ax=plt.subplots(figsize=(5.2,3.3))
for Q,ls,c in [(1,'-','r'),(10,'--','b'),(100,'-.','m')]:
    assert np.allclose(R(a,Q),Rcov(a,Q)); ax.plot(a,R(a,Q),color=c,ls=ls,label=f'$Q={Q}$')
    ax.plot(P/(P+N),R(P/(P+N),Q),'ko',ms=4)
ax.axhline(.5*np.log2(1+P/N),color='k',lw=.7,ls=':'); ax.text(.02,.5+.02,r'$\frac{1}{2}\log_2(1+P/N)=0.500$ (no interference)',fontsize=8)
ax.text(.02,.5*np.log2(1+P/(N+1))-.06,r'treat $S$ as noise ($Q=1$): $0.292$',fontsize=8)
ax.set(xlabel=r'$\alpha$',ylabel=r'$I(U;Y)-I(U;S)$ [bits/use]',xlim=(0,1.2),ylim=(-.1,.7)); ax.legend(loc='upper right')
ax.set_xticks(np.linspace(0,1.2,7)); ax.set_xticklabels([f'{t:.1f}' for t in np.linspace(0,1.2,7)]); ax.set_yticks(np.linspace(-.1,.7,9)); ax.set_yticklabels([f'{t:.1f}' for t in np.linspace(-.1,.7,9)])
save(fig,'ch05_costa_rate',params=dict(P=P,N=N,Q=[1,10,100]))
print(R(.5,1),R(.5,100),.5*np.log2(1+P/(N+1)))
