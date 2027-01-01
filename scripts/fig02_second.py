from figstyle import *
N=50; S=N+1; T=np.zeros((S,S))
for j in range(S):
    T[j,j]=0.5
    if j>0: T[j,j-1]+=0.5*j/N
    if j<N: T[j,j+1]+=0.5*(N-j)/N
from scipy.stats import binom
Pi=binom.pmf(np.arange(S),N,0.5); assert np.allclose(Pi@T,Pi)
def D(v,w): m=v>0; return np.sum(v[m]*np.log2(v[m]/w[m]))
H=lambda v: -np.sum(v[v>0]*np.log2(v[v>0]))
starts={'all in left half (state 0)':np.eye(S)[0],'uniform over states':np.ones(S)/S,'binomial-wide$\\to$narrow':binom.pmf(np.arange(S),N,0.5)*0+np.exp(-0.5*((np.arange(S)-25)/3)**2)}
starts['concentrated near equilibrium']=starts.pop('binomial-wide$\\to$narrow'); starts['concentrated near equilibrium']/=starts['concentrated near equilibrium'].sum()
K=np.arange(0,301)
fig,ax=plt.subplots(1,3,figsize=(7.4,2.6))
for (name,v),c,l in zip(starts.items(),['k','b','c'],['-','--','-.']):
    d=[];e=[]; x=v.copy()
    for k in K: d.append(D(x,Pi)); e.append(H(x)); x=x@T
    d=np.array(d); assert np.all(np.diff(d)<=1e-12); ax[0].semilogy(K,d,color=c,ls=l,label=name); ax[1].plot(K,e,color=c,ls=l)
ax[1].axhline(H(Pi),color='r'); ax[1].text(180,H(Pi)-0.5,r'$H(\Pi)$',color='r'); ax[0].set_xlabel('step $k$'); ax[1].set_xlabel('step $k$'); ax[0].set_ylabel(r'$D(\nu_k\|\Pi)$ [bit]'); ax[1].set_ylabel(r'$H(X_k)$ [bit]'); ax[0].set_ylim(1e-4,10)
h,l=ax[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=3,fontsize=7.5); ax[1].set_ylim(0,5.8)
M=20; C=np.zeros((M,M))
for j in range(M): C[j,j]=0.5; C[j,(j+1)%M]+=0.25; C[j,(j-1)%M]+=0.25
x=np.eye(M)[0]; e=[]
for k in range(201): e.append(H(x)); x=x@C
ax[2].plot(np.arange(201),e,'r-'); ax[2].axhline(np.log2(M),color='k',ls='--'); ax[2].text(60,np.log2(M)-0.45,r'$\log_2|\mathcal{A}|$'); ax[2].set_xlabel('step $k$'); ax[2].set_ylabel(r'$H(X_k)$ [bit]'); ax[2].set_ylim(0,4.6)
assert np.all(np.diff(e)>=-1e-12)
fig.tight_layout(rect=(0,0.08,1,1)); save(fig,'ch02_second',params=dict(N=N,M=M))
