from figstyle import *
from scipy.stats import norm
mp,sp,mq,sq=0.0,1.0,0.6,1.5; L=8
def pm(m,s,N):
    e=np.linspace(-L,L,N+1); c=np.diff(norm.cdf(e,m,s)); return c/c.sum()
Ns=2**np.arange(0,8); D=[];TV=[]
for N in Ns:
    P=pm(mp,sp,N);Q=pm(mq,sq,N); D.append(np.sum(P*np.log2(P/Q))); TV.append(0.5*np.abs(P-Q).sum())
D=np.array(D);TV=np.array(TV); Dc=(np.log(sq/sp)+(sp**2+(mp-mq)**2)/(2*sq**2)-0.5)/np.log(2)
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.semilogx(Ns,D,'k-o',ms=4,label='$D(P\\|Q)$'); ax.semilogx(Ns,2*TV**2/np.log(2),'r--s',ms=4,label='Pinsker bound $2\\,TV^2\\log_2 e$'); ax.axhline(Dc,color='b',ls=':',label='continuous limit %.3f bit'%Dc)
ax.set_xlabel('number of bins $N$ (resolution)'); ax.set_ylabel('bit'); ax.legend(); ax.set_xticks(Ns); ax.set_xticklabels(Ns)
save(fig,'ch02_dpi_coarse',params=dict(mp=mp,sp=sp,mq=mq,sq=sq)); print(D,Dc,TV)
