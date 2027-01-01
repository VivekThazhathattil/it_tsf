import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
rng=np.random.default_rng(8)
sg,rho,be=10.0,28.0,8/3
def F(s):
    x,y,z=s[...,0],s[...,1],s[...,2];return np.stack([sg*(y-x),x*(rho-z)-y,x*y-be*z],-1)
def J(s,v):
    x,y,z=s[...,0],s[...,1],s[...,2];vx,vy,vz=v[...,0],v[...,1],v[...,2]
    return np.stack([sg*(vy-vx),(rho-z)*vx-vy-x*vz,y*vx+x*vy-be*vz],-1)
def rk4(s,v,dt):
    k1=F(s);l1=J(s,v);k2=F(s+.5*dt*k1);l2=J(s+.5*dt*k1,v+.5*dt*l1);k3=F(s+.5*dt*k2);l3=J(s+.5*dt*k2,v+.5*dt*l2);k4=F(s+dt*k3);l4=J(s+dt*k3,v+dt*l3)
    return s+dt/6*(k1+2*k2+2*k3+k4),v+dt/6*(l1+2*l2+2*l3+l4)
M=4000;dt=0.01
s=np.array([1,1,20.])+rng.standard_normal((M,3))*5;v=rng.standard_normal((M,3));v/=np.linalg.norm(v,axis=1,keepdims=True)
for _ in range(2000): s,v=rk4(s,v,dt);v/=np.linalg.norm(v,axis=1,keepdims=True)
# FTLE: accumulate log growth; record at checkpoints; also sample x for AMI at dt_s=0.02
Tmax=30.0;nst=int(Tmax/dt);logg=np.zeros(M);chk={1:None,2:None,5:None,10:None,20:None,30:None};xs=[s[:,0].copy()]
for n in range(1,nst+1):
    s,v=rk4(s,v,dt);nr=np.linalg.norm(v,axis=1);logg+=np.log(nr);v/=nr[:,None]
    if n%2==0: xs.append(s[:,0].copy())
    T=n*dt
    for Tc in chk:
        if abs(T-Tc)<1e-9: chk[Tc]=logg/T
print('fracneg',{T:float(np.mean(c<0)) for T,c in chk.items()},'frac>1.5*lam',{T:float(np.mean(c>1.5*0.9056)) for T,c in chk.items()});print({T:(round(float(np.mean(c)),3),round(float(np.std(c)),3)) for T,c in chk.items()})
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
bins=np.linspace(-6,8,150)
for T,c,l in [(1,'k','-'),(5,'r','--'),(20,'b','-.')]:
    ax[0].hist(chk[T],bins=bins,density=True,histtype='step',color=c,ls=l,label=f'$T={T}$')
ax[0].axvline(0.9056,color='g',ls=':',label='$\\lambda_1=0.906$');ax[0].set_xlabel('finite-time exponent $\\lambda_T$');ax[0].set_ylabel('PDF');ax[0].legend(fontsize=8);ax[0].set_xlim(-4,6)
Ts=np.array(list(chk.keys()),float);sd=np.array([np.std(chk[T]) for T in chk]);mn=np.array([np.mean(chk[T]) for T in chk])
ax[1].loglog(Ts,sd,'ko-',label='standard deviation of $\\lambda_T$');ax[1].loglog(Ts,sd[0]*Ts**-0.5,'r--',label='$\\propto T^{-1/2}$');ax[1].loglog(Ts,sd[0]/Ts,'b-.',label='$\\propto T^{-1}$')
ax[1].set_xlabel('averaging time $T$ (time units)');ax[1].set_ylabel('std of $\\lambda_T$');ax[1].legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch23_more_ftle',params=dict(M=M,dt=dt))
# ---- AMI vs autocorrelation
X=np.array(xs);dts=0.02;lags=np.arange(0,151,3)
def ami(a,b,B=64):
    r=(-22,22);c,_,_=np.histogram2d(a,b,bins=B,range=[r,r]);p=c/c.sum();pa=p.sum(1,keepdims=True);pb=p.sum(0,keepdims=True);m=p>0
    return np.sum(p[m]*np.log2(p[m]/(pa@pb)[m]))
A=[];Cr=[]
for L in lags:
    a=X[:len(X)-L].ravel();b=X[L:].ravel();A.append(ami(a,b));Cr.append(np.corrcoef(a,b)[0,1])
A=np.array(A);Cr=np.array(Cr)
fig,ax=plt.subplots(figsize=(5.2,3.4));tl=lags*dts
ax.plot(tl,Cr,'k-',label='autocorrelation $\\rho(\\tau)$');ax2=ax.twinx();ax2.plot(tl,A,'r--',label='mutual information $I(\\tau)$ (bit)');ax2.set_ylabel('$I(x(t);x(t+\\tau))$ (bit)')
ax.set_xlabel('lag $\\tau$ (time units)');ax.set_ylabel('autocorrelation');h1,l1=ax.get_legend_handles_labels();h2,l2=ax2.get_legend_handles_labels();ax.legend(h1+h2,l1+l2,fontsize=8,loc='upper right')
ax2.tick_params(direction='in')
fig.tight_layout()
fs.save(fig,'ch23_more_ami_delay')
imin=[i for i in range(1,len(A)-1) if A[i]<A[i-1] and A[i]<=A[i+1]];print('AMI min lags',[ (tl[i],A[i]) for i in imin[:3]],'first rho zero',tl[np.argmax(Cr<=0)],'rho(0.1)',np.interp(0.1,tl,Cr),'A0',A[0],'rho@e-1',tl[np.argmax(Cr<=np.exp(-1))])
print('x std',X.std())
print('AMI',[(round(float(a),2),round(float(b),2),round(float(c),3)) for a,b,c in zip(tl[:20],A[:20],Cr[:20])])
