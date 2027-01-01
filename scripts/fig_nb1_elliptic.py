import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, matplotlib.pyplot as plt, figstyle as fs
fig,ax=plt.subplots(1,2,figsize=(8.6,3.4))
x=np.linspace(-1,1,801)
for t,c,l in [(0.01,'k','-'),(0.05,'r','--'),(0.25,'b','-.')]:
    u=np.exp(-x**2/(4*t))/np.sqrt(4*np.pi*t); ax[0].semilogy(x,u,c=c,ls=l,label=r'$\kappa t=%g$'%t)
ax[0].set_xlabel(r'$x/L$'); ax[0].set_ylabel(r'heat kernel $u(x,t)$'); ax[0].legend(); ax[0].set_ylim(1e-12,10)
N=129; h=1/(N-1); n=N-2
D=sp.diags([1,-2,1],[-1,0,1],shape=(n,n))/h**2; I=sp.identity(n); Lap=sp.kron(I,D)+sp.kron(D,I)
f=np.zeros((n,n)); i0=(N-1)//2-1; f[i0,i0]=1/h**2
p=sla.spsolve(Lap.tocsc(),-f.ravel()).reshape(n,n)
xs=np.arange(1,N-1)*h; d=xs-xs[i0]
ax[1].semilogy(np.abs(d[i0+1:]),p[i0,i0+1:],'k-',label='unit square, $p=0$ on edges')
r=np.abs(d[i0+1:]); ax[1].semilogy(r,-np.log(r)/(2*np.pi)+0*r,'r--',label=r'$-\ln r/2\pi$ (free space)')
ax[1].set_xlabel(r'distance $r$ from the source ($L=1$)'); ax[1].set_ylabel(r'response $p(r)$'); ax[1].legend(); ax[1].set_ylim(1e-4,1)
ax[1].set_xlim(0,0.5)
fig.tight_layout(); fs.save(fig,'ch24_note_nb1_elliptic',source_data=['analytic heat kernel','5-point finite-difference Poisson solve, 129x129'],params=dict(N=N))
print('p at r=0.25:',p[i0,i0+(N-1)//4],'r=0.45:',p[i0,i0+int(0.45*(N-1))], 'free',-np.log(0.25)/(2*np.pi))
