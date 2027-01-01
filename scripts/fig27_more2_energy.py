"""Energy budget of a Tollmien-Schlichting wave of plane Poiseuille flow (Orr-Sommerfeld, Chebyshev collocation)."""
import numpy as np, scipy.linalg as sl, matplotlib.pyplot as plt, figstyle as fs
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
def os_mode(Re,al,N=100):
    D,y=cheb(N); D2=D@D; D4=D2@D2; I=np.eye(N+1); U=1-y**2; Upp=-2*np.ones(N+1)
    L=D2-al**2*I; A=np.diag(U)@L-np.diag(Upp)-(D4-2*al**2*D2+al**4*I)/(1j*al*Re); B=L.astype(complex).copy()
    for r,row in ((0,I[0]),(N,I[N]),(1,D[0]),(N-1,D[N])): A[r]=row; B[r]=0
    w,v=sl.eig(A,B); ok=np.isfinite(w)&(np.abs(w)<10); w,v=w[ok],v[:,ok]; i=np.argmax(w.imag); return w[i],v[:,i],y,D
def budget(Re,al):
    c,phi,y,D=os_mode(Re,al); N=len(y)-1
    # Clenshaw-Curtis weights
    th=np.pi*np.arange(N+1)/N; wq=np.zeros(N+1); v=np.ones(N-1); 
    if N%2==0:
        wq[0]=wq[N]=1/(N**2-1)
        for k in range(1,N//2): v-=2*np.cos(2*k*th[1:-1])/(4*k**2-1)
        v-=np.cos(N*th[1:-1])/(N**2-1)
    wq[1:-1]=2*v/N
    u=D@phi; vv=-1j*al*phi; om=al**2*phi-D@D@phi
    E=0.5*np.sum(wq*0.5*(abs(u)**2+abs(vv)**2)); uv=0.5*np.real(u*np.conj(vv)); Up=-2*y
    P=np.sum(wq*(-uv)*Up)/E*0+np.sum(wq*(-uv)*Up); Dis=np.sum(wq*0.5*abs(om)**2)/Re
    Eq=np.sum(wq*0.5*(abs(u)**2+abs(vv)**2)*0.5)*2  # =integral of <(u^2+v^2)/2>
    Eq=np.sum(wq*0.25*(abs(u)**2+abs(vv)**2))
    return c,y,-uv*Up/Eq,P/Eq,Dis/Eq,al*c.imag*2
c,y,uv,P,Dd,g=budget(1e4,1.0)
print('Re=1e4 al=1 c=',c,' 2*al*ci=',g,' P-D=',P-Dd,' P=',P,' D=',Dd)
c3,y3,uv3,P3,D3,g3=budget(3000,1.0); print('Re=3000',c3,g3,P3-D3)
Res=np.array([2000,3000,4000,5000,6000,8000,1e4,1.5e4,2e4,4e4]); res=[budget(R,1.0) for R in Res]
for R,r in zip(Res,res): print(R,r[0],r[3],r[4],r[5],r[3]-r[4])
fig,ax=plt.subplots(1,2,figsize=(8.8,3.6))
nrm=lambda a: a/np.max(abs(a))
pk=np.max(abs(uv)); ax[0].plot(uv/pk,y,'k-',label=r'$\mathrm{Re}=10^4$ (unstable)'); ax[0].plot(uv3/pk,y3,'r--',label=r'$\mathrm{Re}=3000$ (damped)')
ax[0].axvline(0,color='grey',lw=0.6)
ax[0].set_xlabel(r'local production $-\langle u\prime v\prime\rangle U\prime$ per unit energy (scaled)'); ax[0].set_ylabel(r'$y/h$'); ax[0].legend(loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2)
ax[1].semilogx(Res,[r[3] for r in res],'k-o',ms=3,label=r'production $P/E$'); ax[1].semilogx(Res,[r[4] for r in res],'r--s',ms=3,label=r'dissipation $D/E$')
ax[1].semilogx(Res,[r[5] for r in res],'b-.^',ms=3,label=r'$2\alpha c_i=(P-D)/E$'); ax[1].axhline(0,color='grey',lw=0.6)
ax[1].set_xlabel(r'$\mathrm{Re}=U_{cl}h/\nu$'); ax[1].set_ylabel(r'rate (units $U_{cl}/h$)'); ax[1].legend()
fig.subplots_adjust(wspace=0.35)
fs.save(fig,'ch27_more2_energy',params=dict(alpha=1.0,N=100))
