"""Taylor-Goldstein growth rates for U=tanh z, N^2=J sech^2 z (Ri_min=J); quadratic eigenproblem in c."""
import numpy as np, scipy.linalg as sl, figstyle as fs
from figstyle import plt, LS
Lz,n,sm=9.0,220,3.0
eta=np.linspace(-1,1,n);de=eta[1]-eta[0];z=Lz*np.sinh(sm*eta)/np.sinh(sm);zp=Lz*sm*np.cosh(sm*eta)/np.sinh(sm)
zph=Lz*sm*np.cosh(sm*(eta[:-1]+de/2))/np.sinh(sm)   # z' at half points
D2=np.zeros((n,n))
for i in range(1,n-1):
    D2[i,i-1]=1/(zp[i]*de**2*zph[i-1]);D2[i,i+1]=1/(zp[i]*de**2*zph[i]);D2[i,i]=-D2[i,i-1]-D2[i,i+1]
D2=D2[1:-1,1:-1];m=n-2;zi=z[1:-1];U=np.tanh(zi);Upp=-2*np.tanh(zi)/np.cosh(zi)**2;I=np.eye(m)
def sigma(k,J):
    L=D2-k**2*I;N2=J/np.cosh(zi)**2
    C2=L;C1=-2*np.diag(U)@L+np.diag(Upp);C0=np.diag(U**2)@L-np.diag(U*Upp)+np.diag(N2)
    A=np.block([[np.zeros((m,m)),I],[-C0,-C1]]);B=np.block([[I,np.zeros((m,m))],[np.zeros((m,m)),C2]])
    ev=sl.eig(A,B,right=False);ev=ev[np.isfinite(ev)]
    ev=ev[abs(ev.real)<1e-3]   # symmetric flow: genuine KH modes have c_r=0; drops discretisation artefacts of the continuous spectrum
    return k*ev.imag.max() if ev.size else 0.0
ks=np.linspace(0.05,1.0,20)
fig,ax=plt.subplots(figsize=(5.2,3.4));res={}
for J,c,ls in zip([0,0.05,0.1,0.15,0.2,0.25],'krbcmg',LS):
    s=np.array([max(sigma(k,J),0) for k in ks]);res[J]=s.max()
    ax.plot(ks,s,c=c,ls=ls,label=r'$J=%g$'%J)
ax.set_xlabel(r'wavenumber $k$ (units of $1/\delta$)');ax.set_ylabel(r'growth rate $\sigma\,\delta/\Delta U$ (half-jump units)');ax.legend()
fs.save(fig,'ch28_tg',params=dict(L=Lz,n=n,note='U=tanh z, N2=J sech^2 z'))
print(res)
