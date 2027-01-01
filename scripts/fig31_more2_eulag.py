"""ch31 more2: Eulerian vs Lagrangian velocity autocorrelation in a kinematic-simulation (random Fourier mode) 2-D flow."""
from figstyle import *
Nm=64; kmin,kmax=1.,8.
def make(rng,omfac):
    kk=np.exp(rng.uniform(np.log(kmin),np.log(kmax),Nm)); th=rng.uniform(0,2*np.pi,Nm)
    kv=np.stack([kk*np.cos(th),kk*np.sin(th)],1); amp=kk**(-1/3.)  # amplitude^2 ~ k^(-2/3) per log k => E(k)~k^(-5/3)
    amp=amp/np.sqrt((amp**2).sum()/2*1.0); ph=rng.uniform(0,2*np.pi,Nm); om=omfac*kk*rng.choice([-1,1],Nm)
    e=np.stack([-np.sin(th),np.cos(th)],1)            # unit vector perpendicular to k (solenoidal)
    return kv,amp,ph,om,e
def vel(x,t,F,U,addU=True):
    kv,amp,ph,om,e=F; xs=x-np.array(U)[None,:]*t; arg=xs@kv.T+ph[None,:]+om[None,:]*t
    return (amp[None,:]*np.cos(arg))@e+(np.array(U)[None,:] if addU else 0)
def run(omfac,U,nr=4,npart=600,T=4.,dt=0.02):
    nt=int(T/dt); RE=np.zeros(nt); RL=np.zeros(nt); sig=0
    for r in range(nr):
        rng=np.random.default_rng(100+r); F=make(rng,omfac); x0=rng.uniform(0,2*np.pi,(npart,2)); 
        x=x0.copy(); uL=np.zeros((nt,npart)); uE=np.zeros((nt,npart))
        for n in range(nt):
            t=n*dt; uL[n]=vel(x,t,F,U,False)[:,0]
            k1=vel(x,t,F,U); k2=vel(x+0.5*dt*k1,t+0.5*dt,F,U); k3=vel(x+0.5*dt*k2,t+0.5*dt,F,U); k4=vel(x+dt*k3,t+dt,F,U); x=x+dt*(k1+2*k2+2*k3+k4)/6
        for n in range(nt):
            uE[n]=vel(x0,n*dt,F,U,False)[:,0]
        s2=(uL[0]**2).mean(); RL+=np.array([(uL[0]*uL[n]).mean() for n in range(nt)])/s2/nr; RE+=np.array([(uE[0]*uE[n]).mean() for n in range(nt)])/s2/nr
    return np.arange(nt)*dt,RE,RL
def tint(t,R):
    i=np.argmax(R<0) if (R<0).any() else len(R)-1; return np.trapezoid(R[:i],t[:i])
cases=[('frozen, no mean flow',0.,(0,0),'k'),('unsteady, no mean flow',0.5,(0,0),'r'),('frozen, mean flow $U=3$',0.,(3.,0),'b')]
fig,ax=plt.subplots(1,3,figsize=(7.4,2.7),sharey=True)
for a,(n,om,U,c) in zip(ax,cases):
    t,RE,RL=run(om,U); a.plot(t,RE,'k-',label='Eulerian (fixed point)');a.plot(t,RL,'r--',label='Lagrangian');a.axhline(0,color='gray',lw=0.5)
    a.set_xlabel(r'$\tau$');a.set_xlim(0,4);print(n,'T_E',tint(t,RE),'T_L',tint(t,RL))
ax[0].set_ylabel(r'$R(\tau)$');ax[0].legend(fontsize=7)
fig.tight_layout();save(fig,'ch31_more2_eulag',params=dict(Nm=Nm,kmin=kmin,kmax=kmax,nr=4,npart=600))
