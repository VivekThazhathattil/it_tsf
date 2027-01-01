import numpy as np, figstyle as fs
P,N=10.,1.; a=np.linspace(0,1.2,400)
def R(a,Q): return 0.5*np.log2(P*(P+Q+N)/(P*Q*(1-a)**2+N*(P+a**2*Q)))
fig,ax=fs.plt.subplots(figsize=(5.2,3.3))
for Q,c,ls in [(1,'b','-'),(10,'r','--'),(100,'k','-.'),(1000,'m',':')]: ax.plot(a,R(a,Q),color=c,ls=ls,label=r'$Q=%d$'%Q)
ax.axhline(0.5*np.log2(1+P/N),color='g',lw=0.8,ls='-',label=r'$\frac{1}{2}\log_2(1+P/N)$'); ax.axvline(P/(P+N),color='0.5',lw=0.6)
ax.set_xlabel(r'$\alpha$'); ax.set_ylabel('achievable rate (bit/use)'); ax.legend(ncol=2,fontsize=8,loc='lower right'); ax.set_ylim(0,2)
fs.save(fig,'ch19_costa',params=dict(P=P,N=N,formula='R(alpha)=1/2 log P(P+Q+N)/(PQ(1-a)^2+N(P+a^2 Q))'))
print(R(0,100),R(P/(P+N),100),R(1,100),R(1,1000),R(0,1000))
