import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
N=200; dl=0.25; L=2*np.pi
al=L*np.arange(N)/N
x=al+0.01*np.sin(al)*0+0.0; y=-0.05*np.sin(al); Gam=np.full(N,L/N)   # jump dU=1
x=al.copy()
def vel(x,y):
    dx=x[:,None]-x[None,:]; dy=y[:,None]-y[None,:]
    D=np.cosh(dy)-np.cos(dx)+dl**2
    u=-(Gam[None,:]*np.sinh(dy)/D).sum(1)/(2*L)
    v=(Gam[None,:]*np.sin(dx)/D).sum(1)/(2*L)
    return u,v
def step(x,y,h):
    k1=vel(x,y); k2=vel(x+h/2*k1[0],y+h/2*k1[1]); k3=vel(x+h/2*k2[0],y+h/2*k2[1]); k4=vel(x+h*k3[0],y+h*k3[1])
    return x+h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]), y+h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
# check: flat sheet speed
u0,_=vel(al,np.zeros(N)+1e-9); print('flat sheet |u| (should be ~0.5 away from sheet):',u0[:3])
ts=[0,4,7,10]; xs={}; t=0; h=0.02
for T in ts:
    while t<T-1e-9: x,y=step(x,y,h); t+=h
    xs[T]=(x.copy(),y.copy())
fig,ax=plt.subplots(1,4,figsize=(11,2.6),sharey=True)
for k,T in enumerate(ts):
    X,Y=xs[T]; xp=np.append(X,X[0]+L) if False else X
    # draw periodic copies
    for s in (-1,0,1):
        ax[k].plot(X+s*L,Y,'k-',lw=0.8)
    ax[k].set_xlim(0,L); ax[k].set_ylim(-1.6,1.6); ax[k].set_aspect('equal'); ax[k].set_xlabel('$x$'); ax[k].text(0.1,1.35,'$t=%d$'%T,fontsize=9)
ax[0].set_ylabel('$y$')
fs.save(fig,'ch25_rollup',params=dict(N=N,delta=dl,dt=h))
