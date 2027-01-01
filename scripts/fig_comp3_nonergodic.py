import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,figstyle as fs,matplotlib.pyplot as plt
rng=np.random.default_rng(3)
# (a) X_t=A cos(w t+phi): stationary, not ergodic
N=600;T=4000;w=0.3;t=np.arange(T)
A=rng.choice([1.,2.],N);ph=rng.uniform(0,2*np.pi,N)
X=A[:,None]*np.cos(w*t[None,:]+ph[:,None]);tavg=(X**2).mean(1)
print('time avg of X^2: A=1 ->',tavg[A==1].mean().round(3),' A=2 ->',tavg[A==2].mean().round(3),' ensemble E[X^2]=',(0.5*(1+4)/2))
print('ensemble avg at t=0..: ',(X[:,0]**2).mean().round(3),(X[:,1234]**2).mean().round(3))
# (b) bistable double-well
D=0.05;dt=0.01;Tr=200;M=400;n=int(Tr/dt);x=np.full(M,1.0);sgn=np.zeros(M);tr=np.zeros((4,n//20));
for i in range(n):
    x+=(x-x**3)*dt+np.sqrt(2*D*dt)*rng.standard_normal(M);sgn+=np.sign(x)
    if i%20==0: tr[:,i//20]=x[:4]
ta=sgn/n
print('bistable: frac of runs with time-mean sign >0.9:',(ta>0.9).mean(),' (started all at +1); mean over runs',ta.mean().round(3))
# switching rate estimate
D2=0.15;n2=int(2000/dt);x=np.full(2000,1.0);sw=0;prev=np.ones(2000)
for i in range(n2):
    x+=(x-x**3)*dt+np.sqrt(2*D2*dt)*rng.standard_normal(2000)
print('D=0.15 stationary mean sign after 2000 time units (start +1, 2000 runs):',np.sign(x).mean().round(3))
fig,ax=plt.subplots(figsize=(4.8,3.1))
ax.hist(tavg,bins=40,color='0.6',edgecolor='k');ax.axvline(1.25,color='r',ls='--',label='ensemble mean 1.25')
ax.set_xlabel(r'time average $\overline{X^2}$ of one record');ax.set_ylabel('number of records');ax.legend(loc='upper center')
fig.tight_layout();fs.save(fig,'ch20_comp_nonergodic',params=dict(N=N,T=T,w=w))
fig,ax=plt.subplots(figsize=(5.2,3.0))
tt=np.arange(tr.shape[1])*20*dt
for j,(c,l) in enumerate(zip('krbm',fs.LS)): ax.plot(tt,tr[j],color=c,ls=l,lw=0.9)
ax.set_xlabel('$t$ (time units of the model)');ax.set_ylabel('$x(t)$, four runs');ax.set_ylim(-1.8,1.8)
fig.tight_layout();fs.save(fig,'ch13_comp_bistable',params=dict(D=D,dt=dt,Tr=Tr))
