from figstyle import *
th=np.linspace(1e-3,np.pi,600)
def pade(a,b,al): return (a*np.sin(th)+0.5*b*np.sin(2*th))/(1+2*al*np.cos(th))
S={'2nd central':np.sin(th),'4th central':4/3*np.sin(th)-np.sin(2*th)/6,
 '6th central':1.5*np.sin(th)-0.3*np.sin(2*th)+np.sin(3*th)/30,
 '4th Pade':pade(1.5,0,.25),'6th Pade':pade(14/9,1/9,1/3)}
# 1 modified wavenumber
fig,ax=plt.subplots(1,2,figsize=(6.6,3.0))
ax[0].plot(th/np.pi,th/np.pi,'k',lw=2,label='exact')
for (n,v),l,c in zip(S.items(),LS[1:],['r','b','c','m','g']): ax[0].plot(th/np.pi,v/np.pi,color=c,ls=l,label=n)
ax[0].set(xlabel=r'$k h/\pi$',ylabel=r'$\tilde k h/\pi$',xlim=(0,1),ylim=(0,1)); ax[0].set_aspect('equal'); ax[0].legend(loc='upper left',fontsize=7)
kr=2*np.sin(th)-0.5*np.sin(2*th); ki=(3-4*np.cos(th)+np.cos(2*th))/2
# 3rd-order upwind-biased: (-2f_{i-1}-3f_i+6f_{i+1}-f_{i+2})/(6h) -> symbol
z=np.exp(1j*th); s3=(-2/z-3+6*z-z**2)/6/1j  # k~h
ax[1].plot(th/np.pi,th/np.pi,'k',lw=2,label='exact')
ax[1].plot(th/np.pi,kr/np.pi,'r--',label='2nd upwind: Re')
ax[1].plot(th/np.pi,ki/np.pi,'r:',label='2nd upwind: $-$Im')
ax[1].plot(th/np.pi,s3.real/np.pi,'b--',label='3rd upwind-biased: Re')
ax[1].plot(th/np.pi,-s3.imag/np.pi,'b:',label='3rd upwind-biased: $-$Im')
ax[1].set(xlabel=r'$k h/\pi$',ylabel=r'$\tilde k h/\pi$',xlim=(0,1),ylim=(0,1.0)); ax[1].legend(fontsize=7,loc='upper left')
fig.tight_layout(); save(fig,'ch15_modwave',params={'schemes':list(S)})
# 2 error slopes & PPW
fig,ax=plt.subplots(figsize=(5.2,3.3)); res={}
for (n,v),l,c in zip(S.items(),LS[1:],['r','b','c','m','g']):
    e=np.abs(v-th)/th; ax.loglog(th/np.pi,e,color=c,ls=l,label=n)
    for tol in (0.01,0.05):
        i=np.argmax(e>tol); res[(n,tol)]=2*np.pi/th[i]
ax.axhline(0.01,color='gray',lw=.6); ax.axhline(0.05,color='gray',lw=.6)
ax.set(xlabel=r'$kh/\pi$',ylabel=r'$|\tilde k-k|/k$',xlim=(0.01,1),ylim=(1e-8,1)); ax.legend(fontsize=7,loc='lower right')
fig.tight_layout(); save(fig,'ch15_modwave_err'); 
for k,v in res.items(): print(k,round(v,1))
# 3 convergence of derivative
f=lambda x:np.exp(np.sin(x)); df=lambda x:np.cos(x)*np.exp(np.sin(x))
def D(N,kind):
    x=2*np.pi*np.arange(N)/N; h=2*np.pi/N; u=f(x); r=lambda j:np.roll(u,-j)
    if kind=='2':return (r(1)-r(-1))/(2*h)
    if kind=='4':return (4/3*(r(1)-r(-1))/(2*h)-(r(2)-r(-2))/(12*h)*1+0*u)*1 if False else (8*(r(1)-r(-1))-(r(2)-r(-2)))/(12*h)
    if kind in('p4','p6'):
        al,a,b=(.25,1.5,0) if kind=='p4' else (1/3,14/9,1/9)
        rhs=a*(r(1)-r(-1))/(2*h)+b*(r(2)-r(-2))/(4*h)
        A=np.eye(N)+al*(np.roll(np.eye(N),1,0)+np.roll(np.eye(N),-1,0)); return np.linalg.solve(A,rhs)
    k=np.fft.fftfreq(N,1/N); return np.fft.ifft(1j*k*np.fft.fft(u)).real
Ns=[8,12,16,24,32,48,64,96,128]
fig,ax=plt.subplots(figsize=(5.2,3.3))
for kd,n,l,c in zip(['2','4','p4','p6','s'],['2nd central','4th central','4th Pade','6th Pade','Fourier spectral'],LS,['k','r','b','c','m']):
    e=[np.max(np.abs(D(N,kd)-df(2*np.pi*np.arange(N)/N))) for N in Ns]; ax.loglog(Ns,np.maximum(e,1e-16),color=c,ls=l,marker='o',ms=3,label=n)
ax.set(xlabel=r'$N$ (grid points per $2\pi$)',ylabel=r'$\max|f_x^{num}-f_x|$',ylim=(1e-16,10)); ax.legend(fontsize=7,loc='lower left')
fig.tight_layout(); save(fig,'ch15_conv')
# 4 ADM
k=np.linspace(0,np.pi,400); G=np.exp(-k**2/6)   # Gaussian filter width 2h-ish: Delta=2h -> exp(-k^2 D^2/24)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(k/np.pi,G,'k',lw=2,label=r'$\hat G$')
for M,l,c in zip([0,1,2,4,8],LS[1:],['r','b','c','m','g']): ax[0].plot(k/np.pi,(1-(1-G)**(M+1)),color=c,ls=l,label=r'$\hat Q_M\hat G$, $M=%d$'%M)
ax[0].set(xlabel=r'$kh/\pi$',ylabel='transfer function',xlim=(0,1),ylim=(0,1.05)); ax[0].legend(fontsize=7,loc='lower left')
ax[1].semilogy(k/np.pi,1/G,'k',lw=2,label=r'$1/\hat G$ (exact inverse)')
for M,l,c in zip([0,1,2,4,8],LS[1:],['r','b','c','m','g']): ax[1].plot(k/np.pi,sum((1-G)**m for m in range(M+1)),color=c,ls=l,label=r'$\hat Q_M$, $M=%d$'%M)
ax[1].set(xlabel=r'$kh/\pi$',ylabel=r'$\hat Q$',xlim=(0,1),ylim=(0.8,30)); ax[1].legend(fontsize=7,loc='upper left')
fig.tight_layout(); save(fig,'ch15_adm',params={'filter':'Gaussian, Delta=2h'})
# 5 deconvolution
N=256; x=2*np.pi*np.arange(N)/N; u=np.sin(x)+0.5*np.sin(3*x+1)+0.3*np.sign(np.sin(2*x))*0+0.25*np.exp(-((x-4)/0.08)**2)*3
kk=np.fft.fftfreq(N,1/N); Gk=np.exp(-(kk*6*(2*np.pi/N))**2/24)
rng=np.random.default_rng(1); ub=np.fft.ifft(Gk*np.fft.fft(u)).real; un=ub+1e-3*rng.standard_normal(N)
U=np.fft.fft(un); nv=np.fft.ifft(U/Gk).real
lam=1e-4; tk=np.fft.ifft(Gk/(Gk**2+lam)*U).real
Q=sum((1-Gk)**m for m in range(4)); adm=np.fft.ifft(Q*U).real
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(x,u,'k',label='true $u$'); ax[0].plot(x,un,'c:',label=r'filtered + noise $\bar u$')
ax[0].plot(x,tk,'r--',label='Tikhonov'); ax[0].plot(x,adm,'b-.',label='ADM, $M=3$'); ax[0].set(xlabel='$x$',ylabel='$u$',xlim=(0,2*np.pi),ylim=(-2,2)); ax[0].legend(fontsize=7,ncol=2,loc='lower left')
kp=kk[:N//2]; ax[1].semilogy(kp,1/Gk[:N//2],'k',label=r'$1/\hat G$'); ax[1].semilogy(kp,(Gk/(Gk**2+lam))[:N//2],'r--',label=r'Tikhonov $\hat G/(\hat G^2+\lambda)$'); ax[1].semilogy(kp,Q[:N//2],'b-.',label=r'ADM $\hat Q_3$')
ax[1].set(xlabel='$k$',ylabel='inverse filter',xlim=(0,N//2),ylim=(0.5,1e4)); ax[1].legend(fontsize=7,loc='upper left')
fig.tight_layout(); save(fig,'ch15_deconv',params={'noise':1e-3,'lambda':lam,'M':3}); print('naive max err',np.abs(nv-u).max(),'tikh',np.abs(tk-u).max(),'adm',np.abs(adm-u).max(),'rms tikh',np.sqrt(np.mean((tk-u)**2)),'rms adm',np.sqrt(np.mean((adm-u)**2)),'rms filtered',np.sqrt(np.mean((ub-u)**2)))
# 6 Pade filters
fig,ax=plt.subplots(figsize=(5.2,3.3)); t=np.linspace(0,np.pi,400)
for al,l,c in zip([0.3,0.4,0.45,0.49],LS,['k','r','b','m']):
    a=[(22+20*al)/32,(15+34*al)/32,(-6+12*al)/32,(1-2*al)/32]; T=(a[0]+a[1]*np.cos(t)+a[2]*np.cos(2*t)+a[3]*np.cos(3*t))/(1+2*al*np.cos(t)); ax.plot(t/np.pi,T,color=c,ls=l,label=r'$\alpha_f=%.2f$'%al)
    print(al,T[0],T[-1])
ax.set(xlabel=r'$kh/\pi$',ylabel=r'$\hat T(k)$',xlim=(0,1),ylim=(0,1.05)); ax.legend(fontsize=8,loc='lower left'); fig.tight_layout(); save(fig,'ch15_padefilter')
# 7 vortex sheet vs tanh
def rayl(al,Ny=600,L=14):
    y=np.linspace(-L,L,Ny); h=y[1]-y[0]; U=np.tanh(y); Upp=-2*np.tanh(y)/np.cosh(y)**2
    D2=(np.diag(-2*np.ones(Ny))+np.diag(np.ones(Ny-1),1)+np.diag(np.ones(Ny-1),-1))/h**2
    L2=D2-al**2*np.eye(Ny); A=np.diag(U)@L2-np.diag(Upp)
    w=np.linalg.eigvals(A[1:-1,1:-1]); return (al*w.imag).max() if False else (-al*w.imag).max()
# (U-c)(phi''-a^2 phi)-U'' phi=0 -> A phi = c L2 phi with generalized problem
import scipy.linalg as sl
def rayl(al,Ny=500,L=12):
    y=np.linspace(-L,L,Ny); h=y[1]-y[0]; U=np.tanh(y); Upp=-2*np.tanh(y)/np.cosh(y)**2
    D2=(np.diag(-2*np.ones(Ny))+np.diag(np.ones(Ny-1),1)+np.diag(np.ones(Ny-1),-1))/h**2; L2=(D2-al**2*np.eye(Ny))[1:-1,1:-1]
    A=(np.diag(U[1:-1])@L2-np.diag(Upp[1:-1])); w=sl.eigvals(A,L2); return al*w.imag.max()
a=np.linspace(0.02,1.4,45); sg=[rayl(x) for x in a]; print('max sigma',max(sg),a[np.argmax(sg)])
fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.plot(a,a,'k--',label=r'vortex sheet: $\sigma=k\Delta U/2$')
ax.plot(a,sg,'r',label=r'tanh layer ($U=U_0\tanh(y/\delta)$)'); ax.set(xlabel=r'$k\delta$',ylabel=r'$\sigma\,\delta/U_0$',xlim=(0,1.4),ylim=(0,0.7)); ax.legend(fontsize=8,loc='upper left')
fig.tight_layout(); save(fig,'ch15_vortexsheet')
# 8 time stepping
w=np.linspace(0,3,300); z=1j*w
Gs={'forward Euler':abs(1+z),'backward Euler':abs(1/(1-z)),'Crank--Nicolson':abs((1+z/2)/(1-z/2)),'RK4':abs(1+z+z**2/2+z**3/6+z**4/24),'exact':np.ones_like(w)}
fig,ax=plt.subplots(figsize=(5.2,3.3))
for (n,v),l,c in zip(Gs.items(),LS,['r','b','c','m','k']): ax.plot(w,v,color=c,ls=l,label=n)
ax.set(xlabel=r'$\omega\Delta t$',ylabel=r'$|g|$ (amplification per step)',xlim=(0,3),ylim=(0,2.5)); ax.legend(fontsize=8,loc='upper left'); fig.tight_layout(); save(fig,'ch15_timestep')
