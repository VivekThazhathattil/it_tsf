"""Benjamin-Feir (sideband) instability of the complex Ginzburg-Landau equation: linear theory and a direct simulation."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
def lam(K,c1,c2):
    M=np.array([[-(2+K**2),c1*K**2],[-(c1*K**2+2*c2),-K**2]]); return np.max(np.linalg.eigvals(M).real)
K=np.linspace(0.001,1.5,300); fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
for (c1,c2),ls,c in (((0.5,-0.5),'-','k'),((1,-1),'--','r'),((2,-1),'-.','b'),((3,-1),':','c')):
    ax[0].plot(K,[lam(k,c1,c2) for k in K],c+ls,label=r'$c_1=%g,\ c_2=%g$ ($1+c_1c_2=%g$)'%(c1,c2,1+c1*c2))
ax[0].axhline(0,color='grey',lw=0.6); ax[0].set_xlabel(r'sideband wavenumber $K$'); ax[0].set_ylabel(r'growth rate $\lambda(K)$'); ax[0].set_ylim(-1,0.15); ax[0].set_xlim(0,3.2); ax[0].legend(fontsize=6,loc='upper right')
# direct simulation c1=2,c2=-1
c1,c2=2.,-1.; L=2*np.pi/0.4; n=256; x=np.arange(n)*L/n; kk=2*np.pi*np.fft.fftfreq(n,L/n); Kp=0.4
eps=1e-6; A=1+eps*np.cos(Kp*x); dt=0.005; E=np.exp((-(1+1j*c1)*kk**2)*dt/2)
def N(A): return A-(1+1j*c2)*abs(A)**2*A
t=0;ts=[];am=[]
for it in range(int(20/dt)):
    A=np.fft.ifft(E*np.fft.fft(A)); k1=N(A);k2=N(A+dt/2*k1);k3=N(A+dt/2*k2);k4=N(A+dt*k3); A=A+dt/6*(k1+2*k2+2*k3+k4); A=np.fft.ifft(E*np.fft.fft(A)); t+=dt
    if it%20==0: ts.append(t); am.append(abs(np.fft.fft(A)[1]+0)/n)
ts=np.array(ts); am=np.array(am); sel=(ts>4)&(ts<14); p=np.polyfit(ts[sel],np.log(am[sel]),1)
print('measured rate',p[0],'theory',lam(Kp,c1,c2))
ax[1].semilogy(ts,am,'k-',label='simulation, sideband amplitude'); ax[1].semilogy(ts,np.exp(np.polyval(p,ts)),'r--',label=r'fit $\mathrm{e}^{%.3f\,t}$'%p[0])
ax[1].semilogy(ts,np.exp(lam(Kp,c1,c2)*ts)*am[ts>4][0]/np.exp(lam(Kp,c1,c2)*ts[ts>4][0]),'b-.',label=r'theory $\lambda(0.4)=%.3f$'%lam(Kp,c1,c2))
ax[1].set_xlabel(r'time $t$'); ax[1].set_ylabel(r'$|\hat A_{K}|$ of the sideband'); ax[1].legend(fontsize=8)
fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch27_more2_bf',params=dict(c1=c1,c2=c2,K=Kp))
