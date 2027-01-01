"""Lorenz system: Lyapunov spectrum, Kolmogorov-Sinai entropy rate (Pesin), Kaplan-Yorke dimension, predictability horizon."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
Pr,r,b=10.,28.,8/3
def F(s): x,y,z=s; return np.array([Pr*(y-x),r*x-y-x*z,x*y-b*z])
def J(s): x,y,z=s; return np.array([[-Pr,Pr,0],[r-z,-1,-x],[y,x,-b]])
def rk(s,dt):
    k1=F(s);k2=F(s+dt/2*k1);k3=F(s+dt/2*k2);k4=F(s+dt*k3); return s+dt/6*(k1+2*k2+2*k3+k4)
def step(s,Q,dt):
    f=lambda u,Q:(F(u),J(u)@Q)
    a=f(s,Q);b_=f(s+dt/2*a[0],Q+dt/2*a[1]);c=f(s+dt/2*b_[0],Q+dt/2*b_[1]);d=f(s+dt*c[0],Q+dt*c[1])
    return s+dt/6*(a[0]+2*b_[0]+2*c[0]+d[0]),Q+dt/6*(a[1]+2*b_[1]+2*c[1]+d[1])
dt=0.005; s=np.array([1.,1.,20.])
for _ in range(int(20/dt)): s=rk(s,dt)
Q=np.eye(3); acc=np.zeros(3); T=200.; n=int(T/dt); run=[]
for i in range(n):
    s,Q=step(s,Q,dt)
    if i%10==9: Q,R=np.linalg.qr(Q); acc+=np.log(np.abs(np.diag(R))); run.append(acc[0]/((i+1)*dt))
lam=acc/T; print('spectrum',lam,'sum',lam.sum(),'expected',-(Pr+1+b)); j=2 if False else 0
kyd=2+(lam[0]+lam[1])/abs(lam[2]); print('KY dim',kyd,'h bits/time',lam[0]/np.log(2))
# separation growth of twin trajectories
d0=1e-9; rng=np.random.default_rng(1); fig,ax=plt.subplots(1,2,figsize=(8.8,3.4)); tt=np.arange(0,40,dt); 
s0=s.copy(); 
for k,c in zip(range(4),'krbc'):
    a=s0+0*k; bb=a+d0*np.array([1,0,0])*(1 if k==0 else 0)+d0*rng.normal(size=3)*(k>0)/np.sqrt(3)*1.0
    a=rk(a,0) ; sep=[]; 
    for t in tt:
        sep.append(np.linalg.norm(a-bb)); a=rk(a,dt); bb=rk(bb,dt)
    sep=np.array(sep); ax[0].semilogy(tt,sep,c+'-' if k==0 else c+'--',lw=1,label='twin %d'%(k+1)); 
    s0=rk(s0,dt)
    if k==0: i1=np.argmax(sep>1e-6); print('t(1e-6)',tt[i1])
    print('sat time',tt[np.argmax(sep>10)])
ax[0].semilogy(tt,d0*np.exp(lam[0]*tt),'m:',lw=1.6,label=r'$\delta_0\mathrm{e}^{\lambda_1t}$')
ax[0].set_ylim(1e-10,1e2); ax[0].set_xlabel(r'time $t$ (Lorenz time units)'); ax[0].set_ylabel(r'separation $|\delta\mathbf{x}|$'); ax[0].legend(fontsize=7,loc='lower right')
ax[1].plot(np.arange(1,len(run)+1)*10*dt,run,'k-'); ax[1].axhline(lam[0],color='r',ls='--'); ax[1].set_ylim(0.5,1.5)
ax[1].set_xlabel(r'averaging time $T$'); ax[1].set_ylabel(r'finite-time exponent $\lambda_1(T)$')
fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch27_more3_lorenz',params=dict(Pr=Pr,r=r,b=b,dt=dt,T=T))
