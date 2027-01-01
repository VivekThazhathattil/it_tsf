"""Shared helpers for the round-4 ch29 figures: Pope-model 1D spectrum (nu=eps=1 units) and a forced Burgers simulation."""
import numpy as np
from scipy.integrate import trapezoid as tz, cumulative_trapezoid as ct
from scipy.optimize import fsolve
C,p0,cL,beta,ceta=1.5,2.,6.78,5.2,0.40
kk=np.logspace(-5,1.4,200000)
def Em(k,Lm,em):
    fL=(k*Lm/np.sqrt((k*Lm)**2+cL))**(5/3+p0); fe=np.exp(-beta*(((k*em)**4+ceta**4)**.25-ceta)); return C*k**(-5/3)*fL*fe
def pope(Rl):  # units nu=eps=1 (eta=1)
    kt=np.sqrt(3*Rl**2/20)
    def eq(p): E=Em(kk,np.exp(p[0]),np.exp(p[1])); return [tz(E,kk)/kt-1,2*tz(kk**2*E,kk)-1]
    p=fsolve(eq,[np.log(kt**1.5),0.]); E=Em(kk,*np.exp(p)); return E,kt
def E11_of(E):
    A=ct((E/kk)[::-1],-kk[::-1],initial=0)[::-1]; B=ct((E/kk**3)[::-1],-kk[::-1],initial=0)[::-1]; return A-kk**2*B
def burgers(N=4096,nu=6e-3,T=30.,tstart=8.,dt=5e-4,seed=1,nsnap=60):
    """pseudo-spectral (2/3 dealiased) RK4 with integrating factor; random large-scale forcing on k=1,2 renewed every 0.5 time units."""
    rng=np.random.default_rng(seed); k=np.fft.rfftfreq(N,1./N); x=2*np.pi*np.arange(N)/N; E=np.exp(-nu*k**2*dt); E2=np.exp(-nu*k**2*dt/2); mask=(k<N/3)
    uh=np.fft.rfft(np.sin(x))*mask; force=np.zeros_like(uh); snaps=[]; epsl=[]
    def Nl(uh): u=np.fft.irfft(uh,N); return -0.5j*k*np.fft.rfft(u*u)*mask
    nst=int(T/dt); every=int((T-tstart)/dt/nsnap)
    for n in range(nst):
        if n%2500==0:
            force=np.zeros_like(uh)
            for kf in (1,2): force[kf]=(rng.standard_normal()+1j*rng.standard_normal())*0.3*N/2
        k1=Nl(uh)+force; k2=Nl(E2*(uh+0.5*dt*k1))+force; k3=Nl(E2*uh+0.5*dt*k2)+force; k4=Nl(E*uh+dt*E2*k3)+force
        uh=E*uh+dt/6*(E*k1+2*E2*(k2+k3)+k4)
        if n*dt>=tstart and (n%every==0): snaps.append(np.fft.irfft(uh,N))
    return x,np.array(snaps),nu

def burgers_cached():
    import os,tempfile; f=os.path.join(tempfile.gettempdir(),'ch29_more4_burgers.npz')
    if os.path.exists(f): d=np.load(f); return d['x'],d['S'],float(d['nu'])
    x,S,nu=burgers(); np.savez(f,x=x,S=S,nu=nu); return x,S,nu
