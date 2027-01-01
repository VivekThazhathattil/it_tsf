import numpy as np, math
rng=np.random.default_rng(4)
N=24;G=np.tile([1.0,-1.0],N//2)*0.3;z=rng.random(N)+1j*rng.random(N);core=0.03
def vel(z):
    d=z[:,None]-z[None]; np.fill_diagonal(d,1)
    k=1/(d)*(1-np.exp(-np.abs(d)**2/core**2)); np.fill_diagonal(k,0)
    return np.conj(-1j/(2*np.pi)*(k@G))
def f(z): return vel(z)
dt=0.01;T=20;steps=int(T/dt);r=0.12;snaps=[]
for s in range(steps):
    k1=f(z);k2=f(z+dt/2*k1);k3=f(z+dt/2*k2);k4=f(z+dt*k3);z=z+dt/6*(k1+2*k2+2*k3+k4)
    if s%10==0:
        d=np.abs(z[:,None]-z[None]);A=(d<r)&(d>0);snaps.append(A.copy())
S=np.array(snaps);print(S.shape,'inst density',S.mean(0).mean(), 'mean links', S.sum((1,2)).mean()/2)
agg=S.any(0);print('aggregated links',agg.sum()//2,'of',N*(N-1)//2,'aggregated density',agg.sum()/(N*(N-1)))
# durations
dur=[]
for i in range(N):
    for j in range(i):
        x=S[:,i,j];run=0
        for v in x:
            if v: run+=1
            elif run: dur.append(run);run=0
        if run:dur.append(run)
dur=np.array(dur)*0.1;print('contacts',len(dur),'median duration',np.median(dur),'mean',dur.mean(),'max',dur.max())
print('speed rms',np.sqrt(np.mean(np.abs(f(z))**2)),'extent',z.real.min(),z.real.max())
# burstiness of gaps
