from figstyle import *
import time
T=30.; dt=5e-4; nst=int(T/dt); nu=2e-3; fa=0.5
rng=np.random.default_rng(3); noise=rng.standard_normal((nst,2,2))  # modes k=1,2 (re,im), shared by all grids
def run(N,Cs=None):
    k=np.fft.rfftfreq(N,1/N); kc=N//3; mask=(k<=kc).astype(float); D=np.pi/kc
    ik=1j*k; x=2*np.pi*np.arange(N)/N; uh=np.fft.rfft(np.sin(x)+0.5*np.sin(2*x+1))*mask
    E=np.exp(-nu*k**2*dt/2)
    def NL(uh):
        u=np.fft.irfft(uh,N); nlh=-0.5*ik*np.fft.rfft(u*u)
        if Cs is not None:
            ux=np.fft.irfft(ik*uh,N); nt=(Cs*D)**2*np.abs(ux); nlh=nlh+ik*np.fft.rfft(nt*ux)
        return nlh*mask
    G=[];acc=0;cnt=0;S=np.zeros(len(k));S3=np.zeros(len(k))
    kk=np.arange(len(k)); samp=[]
    for n in range(nst):
        a=NL(uh); b=NL(E*(uh+dt/2*a)); c=NL(E*uh+dt/2*b); d=NL(E*E*uh+dt*E*c)   # IF-RK4 (nu k^2 integrated exactly)
        uh=E*E*uh+dt/6*(E*E*a+2*E*(b+c)+d)
        uh[1:3]+=fa*np.sqrt(dt)*(noise[n,:,0]+1j*noise[n,:,1])*N/2
        uh*=mask
        if n*dt>6 and n%50==0: samp.append(uh.copy())
    samp=np.array(samp); return k,samp
def skew(k,samp,N):
    out=[]
    for kcut in range(2,N//3+1):
        g=np.fft.irfft(1j*k*samp*(k<=kcut),N,axis=1); out.append((kcut,np.mean(g**3)/np.mean(g**2)**1.5,np.sqrt(np.mean(g**2))))
    return np.array(out)
t0=time.time(); fig,ax=plt.subplots(1,2,figsize=(6.6,3.0)); R={}
for N,Cs,l,c in [(4096,None,'-','k'),(64,0.3,':','b'),(128,0.3,'--','m'),(256,0.3,'-.','r')]:
    k,s=run(N,Cs); R[N]=skew(k,s,N); lab=('DNS $N=%d$'%N if Cs is None else 'LES $N=%d$'%N)
    ax[0].semilogx(R[N][:,0],R[N][:,1],color=c,ls=l,label=lab)
    E=np.mean(np.abs(s)**2,axis=0)/N**2; kp=np.arange(len(E)); ax[1].loglog(kp[1:N//3],E[1:N//3]*2,color=c,ls=l)
    print(N,time.time()-t0,R[N][-1])
ax[0].set(xlabel=r'cutoff wavenumber $k_c$',ylabel=r'skewness of $\partial_x u$ ($k\leq k_c$)',xlim=(2,1400)); ax[0].legend(fontsize=7,loc='lower left')
kk=np.array([3,300]); ax[1].loglog(kk,0.02*kk**-2.,'k:',lw=.8); ax[1].text(20,3e-6,r'$k^{-2}$',fontsize=8)
ax[1].set(xlabel=r'$k$',ylabel=r'$E(k)$',xlim=(1,1400)); fig.tight_layout(); save(fig,'ch15_burgers_skew',params={'nu':nu,'T':T,'dt':dt,'Cs':0.3,'forcing':'white noise k=1,2, seed 3'})
