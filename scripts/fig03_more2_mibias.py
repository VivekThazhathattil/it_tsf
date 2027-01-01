from figstyle import *
from scipy.stats import chi2
rng=np.random.default_rng(11)
def mi(x,y,K):
    C=np.zeros((K,K)); np.add.at(C,(x,y),1); P=C/C.sum(); Px=P.sum(1,keepdims=True); Py=P.sum(0,keepdims=True); m=P>0; return (P[m]*np.log(P[m]/(Px@Py)[m])).sum()
K=8;N=500;R=4000; v=np.array([mi(rng.integers(0,K,N),rng.integers(0,K,N),K) for _ in range(R)]); g=2*N*v
print('mean 2N I',g.mean(),'dof',(K-1)**2,'var',g.var(),2*(K-1)**2,'mean I',v.mean(),(K-1)**2/(2*N))
Ns=np.array([100,200,400,800,1600,3200,6400]); fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].hist(g,bins=40,density=True,color='0.75',label='simulation'); xg=np.linspace(20,90,300); ax[0].plot(xg,chi2.pdf(xg,(K-1)**2),'r--',label=r'$\chi^2_{49}$')
ax[0].set_xlabel(r'$2N\hat I$ ($N=500$, $K=8$ bins each)'); ax[0].set_ylabel('PDF'); ax[0].legend(fontsize=7.5)
for K,c,ls,mk in [(4,'k','-','o'),(8,'r','--','s'),(16,'b','-.','^')]:
    m=[np.mean([mi(rng.integers(0,K,n),rng.integers(0,K,n),K) for _ in range(60)]) for n in Ns]
    ax[1].loglog(Ns,m,color=c,ls=ls,marker=mk,ms=3,label=rf'$K={K}$'); ax[1].loglog(Ns,(K-1)**2/(2*Ns),color=c,ls=':',lw=1)
    print(K,m[0],(K-1)**2/(2*Ns[0]),m[-1],(K-1)**2/(2*Ns[-1]))
ax[1].set_xlabel(r'samples $N$'); ax[1].set_ylabel(r'mean $\hat I$ [nat]'); ax[1].legend(fontsize=7.5)
fig.tight_layout(); save(fig,'ch03_more2_mibias',params=dict(K=K,N=N))
