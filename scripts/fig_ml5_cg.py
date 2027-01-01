"""ML5: CG vs gradient descent on 2-D Poisson (32x32) and Jacobi-PCG on a badly scaled copy."""
import numpy as np, scipy.sparse as sps, figstyle as fs
import matplotlib.pyplot as plt
rng=np.random.default_rng(7)
def cg(A,b,M=None,tol=1e-10,maxit=20000):
    x=np.zeros_like(b);r=b.copy();z=r if M is None else M@r;p=z.copy();rz=r@z;h=[1.]
    for k in range(maxit):
        Ap=A@p;a=rz/(p@Ap);x+=a*p;r-=a*Ap;h.append(np.linalg.norm(r)/np.linalg.norm(b))
        if h[-1]<tol:break
        z=r if M is None else M@r;rzn=r@z;p=z+rzn/rz*p;rz=rzn
    return np.array(h)
m=32;T=sps.diags([-1,2,-1],[-1,0,1],shape=(m,m));I=sps.identity(m);A=(sps.kron(I,T)+sps.kron(T,I)).tocsr();n=m*m
b=rng.standard_normal(n);ev=np.linalg.eigvalsh(A.toarray());kap=ev[-1]/ev[0]
h=cg(A,b);eta=2/(ev[0]+ev[-1]);x=np.zeros(n);hg=[1.]
for k in range(6000):x+=eta*(b-A@x);hg.append(np.linalg.norm(b-A@x)/np.linalg.norm(b))
D=10**rng.uniform(-2,2,n);As=(sps.diags(np.sqrt(D))@A@sps.diags(np.sqrt(D))).tocsr()
h1=cg(As,b);h2=cg(As,b,M=sps.diags(1/As.diagonal()))
fig,ax=plt.subplots(1,2,figsize=(10,3.5))
q=(np.sqrt(kap)-1)/(np.sqrt(kap)+1);k=np.arange(0,300)
ax[0].semilogy(hg,'k-',label='gradient descent, optimal step');ax[0].semilogy(h,'r--',label='conjugate gradients');ax[0].semilogy(2*q**k,'b:',label=r'$2[(\sqrt{\kappa}-1)/(\sqrt{\kappa}+1)]^k$ (energy-norm bound)')
ax[0].set_xlim(0,1500);ax[0].set_ylim(1e-11,10);ax[0].set_xlabel('iteration $k$');ax[0].set_ylabel(r'$\|r_k\|/\|b\|$');ax[0].legend(loc='upper right',fontsize=8);ax[0].text(0.9,0.06,'(a)',transform=ax[0].transAxes)
ax[1].semilogy(h1,'k-',label='CG');ax[1].semilogy(h2,'r--',label='CG, Jacobi preconditioner');ax[1].set_xlim(0,3300);ax[1].set_ylim(1e-11,10)
ax[1].set_xlabel('iteration $k$');ax[1].set_ylabel(r'$\|r_k\|/\|b\|$');ax[1].legend(loc='upper right');ax[1].text(0.04,0.06,'(b)',transform=ax[1].transAxes)
fs.save(fig,'ch33_ml_cg',source_data=['simulated'],params=dict(m=m,kappa=kap))
