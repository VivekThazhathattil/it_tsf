"""Exam problem: linear Rayleigh-Benard convection between rigid plates, growth rate sigma(k,Ra) for Pr=7 (time in d^2/kappa)."""
import numpy as np, scipy.linalg as sl, matplotlib.pyplot as plt, figstyle as fs
from scipy.optimize import minimize_scalar, brentq
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
N=40; D0,s=cheb(N); D=2*D0; D2=D@D; D4=D2@D2; I=np.eye(N+1); Z=np.zeros((N+1,N+1))
def sigma(k,Ra,Pr=7.):
    L=D2-k**2*I; A=np.block([[L@L,-Ra*k**2*I],[I,L]]); B=np.block([[L/Pr,Z],[Z,I]])
    for r,row in ((0,I[0]),(1,D[0]),(N-1,D[N]),(N,I[N])): A[r,:]=np.hstack([row,0*row]); B[r,:]=0
    for r,row in ((N+1,I[0]),(2*N+1,I[N])): A[r,:]=np.hstack([0*row,row]); B[r,:]=0
    w=sl.eig(A,B,right=False); w=w[np.isfinite(w)&(abs(w)<1e4)]; return w[np.argmax(w.real)].real
if __name__=='__main__':
    res=minimize_scalar(lambda k:-0 if False else brentq(lambda R:sigma(k,R),1000,4000),bounds=(2.5,3.8),method='bounded',options=dict(xatol=1e-4)); print('Rac',res.fun,'kc',res.x)
    kk=np.linspace(1,6,51); fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
    for Ra,ls,c in zip((1500,2500,5300,10000),('-','--','-.',':'),'krbc'):
        g=np.array([sigma(k,Ra) for k in kk]); ax[0].plot(kk,g,c+ls,label=r'$\mathrm{Ra}=%d$'%Ra); i=np.argmax(g); print(Ra,kk[i],g[i])
    ax[0].axhline(0,color='grey',lw=.6); ax[0].set_xlabel(r'wavenumber $kd$'); ax[0].set_ylabel(r'growth rate $\sigma d^2/\kappa$'); ax[0].legend(fontsize=8); ax[0].set_ylim(-60,60)
    Rs=np.linspace(1708,12000,25); gm=[]; km=[]
    for R in Rs:
        r=minimize_scalar(lambda k:-sigma(k,R),bounds=(2,5),method='bounded',options=dict(xatol=1e-3)); gm.append(-r.fun); km.append(r.x)
    ax[1].plot(Rs/1707.76,gm,'k-',label=r'exact'); mu=np.array([(R/1707.76-1) for R in Rs]); 
    ax[1].set_xlabel(r'$r=\mathrm{Ra}/\mathrm{Ra}_c$'); ax[1].set_ylabel(r'$\max_k\,\sigma\,d^2/\kappa$')
    ax2=ax[1].twinx(); ax2.plot(Rs/1707.76,km,'r--'); ax2.set_ylabel(r'most unstable $k_md$',color='r')
    print('slope near onset',(gm[1]-gm[0])/((Rs[1]-Rs[0])/1707.76), 'sigma at 5300 table', )
    fig.subplots_adjust(wspace=0.45); fs.save(fig,'ch27_more3_rb',params=dict(N=N,Pr=7))
