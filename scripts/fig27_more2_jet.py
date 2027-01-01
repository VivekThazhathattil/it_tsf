"""Inviscid (Rayleigh) instability of the Bickley jet U=sech^2 y: sinuous (even streamfunction) and varicose (odd) modes."""
import numpy as np, scipy.linalg as sl, matplotlib.pyplot as plt, figstyle as fs
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
N=320; Lb=30.; sm=3.; D0,xi=cheb(N); y=Lb*np.sinh(sm*xi)/np.sinh(sm); D=np.diag(1/(Lb*sm*np.cosh(sm*xi)/np.sinh(sm)))@D0; D2=D@D; I=np.eye(N+1)
U=1/np.cosh(y)**2; Upp=U*(4-6*U)   # (sech^2)'' = 4 sech^2 - 6 sech^4
def modes(al):
    L=D2-al**2*I; A=np.diag(U)@L-np.diag(Upp); B=L.astype(complex)
    for r in (0,N): A[r]=I[r]; B[r]=0
    w,v=sl.eig(A,B); ok=np.isfinite(w)&(abs(w)<5)&(w.imag>1e-6); out=[]
    for c,f in zip(w[ok],v[:,ok].T):
        f=f/f[np.argmax(abs(f))]; par=np.linalg.norm(f-f[::-1])<np.linalg.norm(f+f[::-1]); out.append((al*c.imag,c,par,f))
    return out
al=np.linspace(0.05,2.6,52); si=[];va=[]
for a in al:
    m=modes(a); s=[o[0] for o in m if o[2]]; v=[o[0] for o in m if not o[2]]
    si.append(max(s) if s else 0); va.append(max(v) if v else 0)
si=np.array(si); va=np.array(va); i=si.argmax(); j=va.argmax()
print('sinuous max',si[i],'at',al[i],' varicose max',va[j],'at',al[j]); print('last unstable sinuous',al[si>1e-4].max(),' varicose',al[va>1e-4].max())
m=modes(al[i]); best=max([o for o in m if o[2]],key=lambda o:o[0]); print('sinuous c',best[1])
m2=modes(al[j]); b2=max([o for o in m2 if not o[2]],key=lambda o:o[0]); print('varicose c',b2[1])
fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
ax[0].plot(al,si,'k-',label='sinuous (even $\\phi$)'); ax[0].plot(al,va,'r--',label='varicose (odd $\\phi$)'); ax[0].set_xlabel(r'wavenumber $\alpha b$'); ax[0].set_ylabel(r'growth rate $\omega_i b/U_0$'); ax[0].legend()
yy=slice(None); ax[1].plot(y,U,'g:',label=r'$U/U_0=\mathrm{sech}^2$')
f=best[3]; ax[1].plot(y,f.real/abs(f).max(),'k-',label=r'sinuous: Re$\,\hat v$ (normalised)')
f2=b2[3]; ax[1].plot(y,f2.real/abs(f2).max(),'r--',label=r'varicose: Re$\,\hat v$'); ax[1].plot(y,f2.imag/abs(f2).max(),'b-.',label=r'varicose: Im$\,\hat v$')
ax[1].set_xlim(-5,5); ax[1].set_xlabel(r'$y/b$'); ax[1].set_ylabel('profile'); ax[1].legend(fontsize=6.5,loc='lower right')
fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch27_more2_jet',params=dict(N=N,Lb=Lb))
