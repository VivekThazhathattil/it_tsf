import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
N=100;d2=0.25**2
def vel(x,y):
    dx=x[:,None]-x[None,:];dy=y[:,None]-y[None,:];D=np.cosh(2*np.pi*dy)-np.cos(2*np.pi*dx)+d2
    return -0.5/N*np.sum(np.sinh(2*np.pi*dy)/D,1),0.5/N*np.sum(np.sin(2*np.pi*dx)/D,1)
def rhs(s):
    u,v=vel(s[:N],s[N:]);return np.concatenate([u,v])
def run(s,tend,dt,rec):
    out={};t=0
    for n in range(int(round(tend/dt))):
        k1=rhs(s);k2=rhs(s+dt/2*k1);k3=rhs(s+dt/2*k2);k4=rhs(s+dt*k3);s=s+dt/6*(k1+2*k2+2*k3+k4);t+=dt
        for r in rec:
            if abs(t-r)<dt/2: out[r]=s.copy()
    return s,out
x0=np.arange(N)/N;s0=np.concatenate([x0,-0.01*np.sin(2*np.pi*x0)])
dt=0.01;tend=3.0;rec=[0.5,1.0,1.5,2.0,2.5,3.0]
# divergence: two runs, record distance each step
s1=s0.copy();s2=s0.copy();s2[N//3]+=1e-10;ts=[];ds=[];snap={}
for n in range(int(round(tend/dt))):
    for s in (s1,s2): pass
    def step(s):
        k1=rhs(s);k2=rhs(s+dt/2*k1);k3=rhs(s+dt/2*k2);k4=rhs(s+dt*k3);return s+dt/6*(k1+2*k2+2*k3+k4)
    s1=step(s1);s2=step(s2);t=(n+1)*dt;ts.append(t);ds.append(np.linalg.norm(s1-s2)/np.sqrt(N))
    for r in (1.0,2.0,3.0):
        if abs(t-r)<dt/2: snap[r]=s1.copy()
ts=np.array(ts);ds=np.array(ds);bits=np.log2(ds/(1e-10/np.sqrt(N)))
for t in (0.5,1,1.5,2,2.5,3): i=int(round(t/dt))-1;print(t,'d',ds[i],'bits lost',bits[i])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for (r,s),c,ls in zip(snap.items(),'krb',['-','--','-.']):
    xx=s[:N];yy=s[N:];ax[0].plot(xx-np.floor(xx+0.5)*0+0,yy,c=c,ls=ls,lw=1,label='$t=%.0f$'%r)
ax[0].set_xlabel('$x$');ax[0].set_ylabel('$y$');ax[0].legend(fontsize=7)
ax[1].plot(ts,bits,'k-');ax[1].set_xlabel('time $t$');ax[1].set_ylabel('bits lost $\\log_2(d/d_0)$')
fig.tight_layout()
fs.save(fig,'ch25_more3_sheet',params=dict(N=N,delta=0.25,dt=dt))
