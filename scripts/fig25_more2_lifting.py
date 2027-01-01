import numpy as np, matplotlib.pyplot as plt, figstyle
def LL(AR,taper,N=30,a0=2*np.pi,alpha=np.radians(5)):
    # Glauert Fourier series, b=1, odd harmonics, chord ~ 1-(1-taper)|cos th| with mean chord 1/AR
    n=2*np.arange(N)+1.; th=np.arange(1,N+1)*np.pi/(2*N)
    thf=np.linspace(0,np.pi,4001); mean=np.trapezoid((1-(1-taper)*np.abs(np.cos(thf)))*np.sin(thf),thf)/2
    mu=a0*(1-(1-taper)*np.abs(np.cos(th)))/mean/AR/4
    M=np.sin(np.outer(th,n))*(mu[:,None]*n[None,:]+np.sin(th)[:,None])
    return np.linalg.solve(M,mu*alpha*np.sin(th)),n
def stats(AR,tp):
    A,n=LL(AR,tp); CL=np.pi*AR*A[0]; CDi=np.pi*AR*np.sum(n*A**2); return A,n,CL,CDi,A[0]**2/np.sum(n*A**2)
for tp in [1.0,0.5,0.0]:
    A,n,CL,CDi,e=stats(7.56,tp); print(tp,'CL',CL,'CDi',CDi,'e',e)
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
thp=np.linspace(0,np.pi,300); y=-np.cos(thp)/2
for tp,ls,c,lab in [(1.0,'--','r','rectangular'),(0.5,'-.','b','taper ratio 0.5'),(0.0,':','m','pointed tip')]:
    A,n,CLw,CDw,e=stats(7.56,tp); G=np.sin(np.outer(thp,n))@A; ax[0].plot(2*y,G/G.max(),ls=ls,color=c,label=f'{lab}, $e={e:.3f}$')
ax[0].plot(2*y,np.sqrt(1-(2*y)**2),'k-',label='elliptic, $e=1$')
ax[0].set_xlabel('$2y/b$'); ax[0].set_ylabel('$\\Gamma(y)/\\Gamma_{\\max}$'); ax[0].legend(fontsize=7,loc='lower center')
AR=np.linspace(2,20,100); ax[1].plot(AR,1/(np.pi*AR),'k-',label='$C_{Di}/C_L^2$, elliptic')
ax[1].set_xlabel('aspect ratio $\\mathrm{AR}=b^2/S$'); ax[1].set_ylabel('$C_{Di}/C_L^2$'); ax[1].set_yscale('log'); ax[1].set_xscale('log')
for a,l,c in [(7.56,'Cessna-like (AR 7.6)','r'),(9.5,'airliner (AR 9.5)','b'),(30,'sailplane (AR 30)','m')]:
    ax[1].plot(a,1/(np.pi*a),'o',color=c,label=l)
ax[1].legend(fontsize=7)
fig.subplots_adjust(wspace=0.4); figstyle.save(fig,'ch25_more2_lifting')
# numbers
rho=1.225;U=60.;W=11000.;b=11.;S=16.
CL=2*W/(rho*U**2*S);ARr=b**2/S;CDi=CL**2/(np.pi*ARr);print('CL',CL,'AR',ARr,'CDi',CDi,'Di',0.5*rho*U**2*S*CDi,'G0',4*W/(rho*np.pi*U*b),'w',4*W/(rho*np.pi*U*b)/(2*b),'alpha_i deg',np.degrees(4*W/(rho*np.pi*U*b)/(2*b)/U))
W2=300e3*9.81;b2=60;U2=80.;G=4*W2/(rho*np.pi*U2*b2);print('G0 big',G,'descent',G/(2*np.pi*np.pi*b2/4))
