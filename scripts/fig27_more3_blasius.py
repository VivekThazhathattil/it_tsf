"""Exam problem: temporal Orr-Sommerfeld stability of the Blasius boundary layer (lengths in delta*, speeds in U_inf)."""
import numpy as np, scipy.linalg as sl, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sol=solve_ivp(lambda t,f:[f[1],f[2],-0.5*f[0]*f[2]],[0,40],[0,0,0.332057],rtol=1e-11,atol=1e-12,dense_output=True)
dst=40; ds=np.trapezoid  # placeholder
etas=np.linspace(0,40,4001); fp=sol.sol(etas)[1]; dstar=np.trapezoid(1-fp,etas); print('delta*/eta',dstar,'f\'\'(0)',0.332057)
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
N=120; Ym=20.; D0,s=cheb(N); y=Ym*(1-s)/2; D=-2/Ym*D0; D2=D@D; D4=D2@D2; I=np.eye(N+1)
f=sol.sol(y*dstar); U=f[1]; Upp=-0.5*f[0]*f[2]*dstar**2
def omega(al,Re):
    L=D2-al**2*I; A=(np.diag(U)@L-np.diag(Upp)-(D4-2*al**2*D2+al**4*I)/(1j*al*Re)).astype(complex); B=L.astype(complex)
    for r,row in ((0,I[0]),(N,I[N]),(1,D[0]),(N-1,D[N])): A[r]=row; B[r]=0
    w,v=sl.eig(A,B); ok=np.isfinite(w)&(abs(w)<2)&(w.real>0.05); w=w[ok]; c=w[np.argmax(w.imag)]; return al*c
if __name__=='__main__':
    Rl=[450,520,600,800,1000,1500,2500,4000]; al=np.linspace(0.05,0.5,46); fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
    lo=[];hi=[];Rn=[]
    for R in Rl:
        g=np.array([omega(a,R).imag for a in al]); idx=np.where(g>0)[0]
        if len(idx): Rn.append(R); lo.append(brentq(lambda a:omega(a,R).imag,al[max(idx[0]-1,0)],al[idx[0]]) if idx[0]>0 else al[0]); hi.append(brentq(lambda a:omega(a,R).imag,al[idx[-1]],al[min(idx[-1]+1,len(al)-1)]))
    print(Rn,np.round(lo,3),np.round(hi,3))
    ax[0].plot(Rn,lo,'k-o',ms=3); ax[0].plot(Rn,hi,'k-o',ms=3); ax[0].set_xlabel(r'$\mathrm{Re}_{\delta^*}$'); ax[0].set_ylabel(r'$\alpha\delta^*$'); ax[0].text(1500,0.2,'unstable',ha='center')
    # critical Re: minimise over alpha the Re where growth vanishes
    def gmax(R): return max(omega(a,R).imag for a in np.linspace(0.22,0.38,17))
    Rc=brentq(gmax,450,700,xtol=0.5); print('Rc',Rc)
    R0=1000; a1=np.linspace(0.19,0.34,31); w=np.array([omega(a,R0) for a in a1])
    ax[1].plot(a1,w.imag*1e3,'k-',label=r'$\omega_i$ ($\times10^{3}$)'); ax[1].plot(a1,w.real*10,'r--',label=r'$10\,\omega_r$'); ax[1].axhline(0,color='grey',lw=.6)
    ax[1].set_xlabel(r'$\alpha\delta^*$'); ax[1].set_ylabel(r'$\omega\delta^*/U_\infty$ (scaled)'); ax[1].legend()
    i=np.argmax(w.imag); print('max',a1[i],w[i], 'cr',w[i].real/a1[i])
    cg=np.gradient(w.real,a1)[i]; print('cg',cg,'alpha_i Gaster',w[i].imag/cg)
    from scipy.optimize import minimize_scalar
    r=minimize_scalar(lambda a:-omega(a,R0).imag,bounds=(0.15,0.3),method='bounded',options=dict(xatol=1e-4)); print('opt',r.x,-r.fun,omega(r.x,R0))
    ax[0].annotate(r'$\mathrm{Re}_c=%.0f$'%Rc,(Rc,0.16),xytext=(900,0.10),arrowprops=dict(arrowstyle='->'))
    fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch27_more3_blasius',params=dict(N=N,Ymax=Ym,Rc=Rc))
