import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
# u=U0, v=V0 sin(k x - w t); steady in frame moving with c=w/k
U0=1.0; V0=0.5; k=2*np.pi; w=2*np.pi*0.5
def vel(x,y,t): return U0+0*x, V0*np.sin(k*x-w*t)
def traj(x0,y0,t0,t1,h=0.002):
    x,y,t=x0,y0,t0; xs=[x];ys=[y]
    while t<t1-1e-12:
        k1=vel(x,y,t);k2=vel(x+h/2*k1[0],y+h/2*k1[1],t+h/2);k3=vel(x+h/2*k2[0],y+h/2*k2[1],t+h/2);k4=vel(x+h*k3[0],y+h*k3[1],t+h)
        x+=h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); y+=h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); t+=h; xs.append(x);ys.append(y)
    return np.array(xs),np.array(ys)
T=3.0
fig,ax=plt.subplots(1,3,figsize=(10.5,2.6),sharey=True)
# streamlines at t=T: dy/dx=V/U
xx=np.linspace(0,3,400)
for y0 in np.linspace(-0.3,0.3,5):
    y=y0+ (V0/(U0*k))*(-np.cos(k*xx-w*T)+np.cos(-w*T)); ax[0].plot(xx,y,'b-',lw=0.8)
# pathlines: particles released at x=0 at t=0 and tracked to T ; plus few releases at different times
for y0 in np.linspace(-0.3,0.3,5):
    xs,ys=traj(0.0,y0,0.0,T); ax[1].plot(xs,ys,'r-',lw=0.8)
# streakline: all particles released at x=0 (y=0) at times s in [0,T], positions at T
sx=[];sy=[]
for s in np.linspace(0,T,300):
    xs,ys=traj(0.0,0.0,s,T,h=0.01); sx.append(xs[-1]);sy.append(ys[-1])
ax[2].plot(sx,sy,'k-',lw=1.0)
for a in ax: a.set_xlim(0,3); a.set_ylim(-0.8,0.8); a.set_xlabel('$x$')
ax[0].set_ylabel('$y$'); ax[0].text(0.05,0.62,'streamlines',fontsize=9);ax[1].text(0.05,0.62,'pathlines',fontsize=9);ax[2].text(0.05,0.62,'streakline',fontsize=9)
ax[2].plot(0,0,'ko',ms=3)
fs.save(fig,'ch25_streaklines',params=dict(U0=U0,V0=V0,k=k,omega=w,T=T))
