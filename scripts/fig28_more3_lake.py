"""Exam problem: linear two-layer shallow-water lake (free surface + interface): surface and internal seiche periods after a wind setup is released."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
g=9.81; L=1e4; h1=10.; h2=30.; r1=998.0; r2=r1*(1+2e-3); gp=g*(r2-r1)/r2
nx=100; dx=L/nx; dt=2.0; T=40*3600.; n=int(T/dt)
c_int=np.sqrt(gp*h1*h2/(h1+h2)); c_bt=np.sqrt(g*(h1+h2)); print('gp',gp,'c_int',c_int,'T_int h',2*L/c_int/3600,'c_bt',c_bt,'T_bt min',2*L/c_bt/60)
xc=(np.arange(nx)+0.5)*dx; eta=2.5*(2*xc/L-1)  # interface tilted by 5 m end to end (up at the east end)
u1=np.zeros(nx+1); u2=np.zeros(nx+1); zeta=np.zeros(nx)  # free-surface elevation
rec_t=[];rec_i=[];rec_s=[]
for k in range(n):
    # momentum (forward) then continuity (backward); interior faces only
    dz=(zeta[1:]-zeta[:-1])/dx; de=(eta[1:]-eta[:-1])/dx
    u1[1:-1]+=-dt*g*dz; u2[1:-1]+=-dt*((r1/r2)*g*dz+gp*de)
    zeta_minus_eta=zeta-eta
    zeta_minus_eta+= -dt*h1*(u1[1:]-u1[:-1])/dx; eta+= -dt*h2*(u2[1:]-u2[:-1])/dx; zeta=zeta_minus_eta+eta
    if k%15==0: rec_t.append(k*dt/3600); rec_i.append(eta[-1]); rec_s.append(zeta[-1])
t=np.array(rec_t); i_=np.array(rec_i); s_=np.array(rec_s)
# internal period: successive maxima of eta at east end after low-pass (use zero crossings of 3 h moving mean)
w=int(0.5*3600/(15*dt)); sm=np.convolve(i_,np.ones(w)/w,mode='same'); zc=np.where((sm[:-1]>0)&(sm[1:]<=0))[0]; print('internal period from downward zero crossings (h):',np.diff(t[zc]))
# surface: detrended
d=s_-np.convolve(s_,np.ones(int(3*3600/(15*dt)))/int(3*3600/(15*dt)),mode='same'); m=(t>3)&(t<10); fr=np.fft.rfftfreq(m.sum(),(t[1]-t[0])*3600); sp=abs(np.fft.rfft(d[m]*np.hanning(m.sum()))); print('surface period (min)',1/fr[np.argmax(sp)]/60, 'surface amp m',abs(d[m]).max())
fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
ax[0].plot(t,i_,'k-',label='simulation'); ax[0].plot(t,2.5*np.cos(2*np.pi*c_int*t*3600/(2*L)),'r--',label=r'$2.5\cos(\pi c_it/L)$'); ax[0].set_xlabel('time (h)'); ax[0].set_ylabel('interface displacement (m)'); ax[0].legend(fontsize=8); ax[0].set_xlim(0,40)
mm=t<3; ax[1].plot(t[mm]*60,s_[mm]*1e3,'k-'); ax[1].set_xlabel('time (min)'); ax[1].set_ylabel('surface displacement (mm)')
fig.subplots_adjust(wspace=0.35); fs.save(fig,'ch28_more3_lake',params=dict(L=L,h1=h1,h2=h2,drho_rho=2e-3,nx=nx,dt=dt))
print('surface amp mm (first 3h)',abs(s_[mm]).max()*1e3,'eta amp',abs(i_).max())
