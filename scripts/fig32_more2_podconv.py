"""ch32 more2: sampling error of POD eigenvalues and modes vs number of independent snapshots (Gaussian synthetic data)."""
from figstyle import *
rng=np.random.default_rng(5); M=60; lam=np.arange(1,M+1)**-1.5; lam/=lam.sum()   # true POD eigenvalues (decaying)
Phi=np.linalg.qr(rng.standard_normal((200,M)))[0]  # true orthonormal modes in R^200
Ns=[20,50,100,200,500,1000,3000]; nr=150; ks=[0,2,9]
errL=np.zeros((len(ks),len(Ns),2)); errM=np.zeros((len(ks),len(Ns)))
for i,N in enumerate(Ns):
    L=[];S=[]
    for r in range(nr):
        A=rng.standard_normal((M,N))*np.sqrt(lam)[:,None]; X=Phi@A
        U,s,_=np.linalg.svd(X,full_matrices=False); l=s**2/N
        L.append(l[ks]);S.append([1-(U[:,k]@Phi[:,k])**2 for k in ks])
    L=np.array(L);S=np.array(S)
    for j,k in enumerate(ks): errL[j,i]=[L[:,j].mean()/lam[k]-1,L[:,j].std()/lam[k]]; errM[j,i]=S[:,j].mean()
def theory(k,N): return lam[k]/N*sum(lam[j]/(lam[k]-lam[j])**2 for j in range(M) if j!=k)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); Nn=np.array(Ns)
for j,(k,c,ls) in enumerate(zip(ks,'krb',['-','--','-.'])):
    ax[0].loglog(Nn,errL[j,:,1],c+'o',label=r'$k=%d$ (simulation)'%(k+1))
    ax[1].loglog(Nn,errM[j],c+'o',label=r'$k=%d$ (simulation)'%(k+1)); ax[1].loglog(Nn,[theory(k,N) for N in Nn],c+ls)
ax[0].loglog(Nn,np.sqrt(2/Nn),'g-',label=r'$\sqrt{2/N}$');ax[0].set_xlabel('$N$ (independent snapshots)');ax[0].set_ylabel(r'std of $\hat\lambda_k/\lambda_k$');ax[0].legend(fontsize=7)
ax[1].set_xlabel('$N$ (independent snapshots)');ax[1].set_ylabel(r'$1-(\hat\phi_k\cdot\phi_k)^2$');ax[1].legend(fontsize=7)
fig.tight_layout();save(fig,'ch32_more2_podconv',params=dict(M=M,nr=nr,Ns=Ns,decay=-1.5))
print('std lam rel',errL[:,:,1].round(3));print('bias',errL[:,:,0].round(3));print('mode err',errM.round(4));print([[round(theory(k,N),4) for N in Ns] for k in ks]);print('lam',lam[[0,2,9]])
