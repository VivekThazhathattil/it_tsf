import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
rng=np.random.default_rng(4)
# ---- block entropies of the logistic map
def symbols(r,M,L,burn=500):
    x=rng.random(M)*0.9+0.05
    for _ in range(burn): x=r*x*(1-x)
    S=np.empty((L,M),np.uint8)
    for t in range(L): x=r*x*(1-x);S[t]=x>0.5
    return S
def block_entropy(S,nmax):
    L,M=S.shape;H=[0.0];code=np.zeros((L,M),np.int64)
    for n in range(1,nmax+1):
        code=(code[:L-n+1]*2 if n>1 else code)
        if n==1: c=S.astype(np.int64)
        else: c=code[:L-n+1]+S[n-1:L].astype(np.int64)
        code=c;cnt=np.bincount(c.ravel(),minlength=2**n).astype(float);p=cnt[cnt>0]/cnt.sum();H.append(-np.sum(p*np.log2(p)))
    return np.array(H)
nmax=16;res={}
for r in [3.5,3.8,4.0]:
    S=symbols(r,2000 if r!=3.5 else 200,5000 if r!=3.5 else 5000);res[r]=block_entropy(S,nmax)
    print(r,np.round(res[r][[1,2,3,4,6,8,10,12,14,16]],3),'h_n tail',np.round(np.diff(res[r])[-4:],4))
n=np.arange(1,nmax+1);fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
for r,c,l,m in [(3.5,'k','-','o'),(3.8,'r','--','s'),(4.0,'b','-.','^')]:
    ax[0].plot(n,res[r][1:],c+l+m,ms=3,label=f'$r={r}$');ax[1].plot(n,np.diff(res[r]),c+l+m,ms=3,label=f'$r={r}$')
ax[1].axhline(0.4316/np.log(2),color='g',ls=':',label='$\\lambda_1/\\ln2$ at $r=3.8$')
ax[0].set_xlabel('block length $n$');ax[0].set_ylabel('block entropy $H_n$ (bit)');ax[0].legend(fontsize=8)
ax[1].set_xlabel('block length $n$');ax[1].set_ylabel('$h_n$ (bit/symbol)');ax[1].legend(fontsize=8,loc='center right',bbox_to_anchor=(1,0.78));ax[1].set_ylim(-0.05,1.1)
fig.tight_layout()
fs.save(fig,'ch23_more_block_entropy',params=dict(nmax=nmax))
# excess entropy estimate for r=3.8
Hn=res[3.8];hh=np.diff(Hn)[-4:].mean();print('r=3.8 h est',hh,'E est',[Hn[k]-k*hh for k in [6,8,10,12]])
# ---- Kalman mismatch
a,q,R=0.95,0.05,0.2;N=200000
w=np.sqrt(q)*rng.standard_normal(N);v=np.sqrt(R)*rng.standard_normal(N);x=np.zeros(N)
for t in range(N-1): x[t+1]=a*x[t]+w[t]
z=x+v
fq=np.logspace(-3,3,25);qh=fq*q
Pm=np.ones_like(qh)
for _ in range(2000): S=Pm+R;K=Pm/S;P=(1-K)*Pm;Pm=a*a*P+qh
S=Pm+R;K=Pm/S
mm=np.zeros_like(qh);err=np.zeros(len(qh));nu=np.zeros((N,len(qh)));xh=np.zeros((N,len(qh)))
for t in range(N):
    n_=z[t]-mm;nu[t]=n_;m=mm+K*n_;xh[t]=m;mm=a*m
mse=np.mean((xh-x[:,None])**2,0);nis=np.mean(nu**2,0)/S
nuc=nu-nu.mean(0);ac1=np.sum(nuc[1:]*nuc[:-1],0)/np.sum(nuc**2,0)
# optimal
iopt=np.argmin(abs(fq-1));print('optimal mse',mse[iopt],'NIS',nis[iopt],'ac1',ac1[iopt])
Popt=Pm[iopt]*(1-K[iopt]);print('theory posterior var',Popt)
for f_ in [1e-3,1e-2,1e-1,10,100,1e3]:
    i=np.argmin(abs(fq-f_));print('fq',f_,'mse',mse[i],'ratio',mse[i]/mse[iopt],'NIS',nis[i],'ac1',ac1[i],'K',K[i])
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].loglog(fq,mse/mse[iopt],'k-o',ms=3);ax[0].set_xlabel('assumed $\\hat q/q$');ax[0].set_ylabel('MSE / optimal MSE')
ax[1].semilogx(fq,nis,'r--s',ms=3,label='mean $\\nu^2/\\hat S$ (should be $1$)');ax[1].semilogx(fq,ac1,'b-.^',ms=3,label='lag-1 autocorrelation of $\\nu$ (should be $0$)')
ax[1].axhline(1,color='0.6',lw=0.6);ax[1].axhline(0,color='0.6',lw=0.6);ax[1].set_xlabel('assumed $\\hat q/q$');ax[1].legend(fontsize=8,loc='center left')
fig.tight_layout()
fs.save(fig,'ch23_more_kalman_tuning',params=dict(a=a,q=q,R=R,N=N))
