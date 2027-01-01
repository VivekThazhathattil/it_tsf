import numpy as np
n=40; F=8.; dt=0.05
def f(x): return (np.roll(x,-1,-1)-np.roll(x,2,-1))*np.roll(x,1,-1)-x+F
def rk4(x,h=0.05):
    k1=f(x);k2=f(x+h/2*k1);k3=f(x+h/2*k2);k4=f(x+h*k3); return x+h/6*(k1+2*k2+2*k3+k4)
rng=np.random.default_rng(0)
xt=F*np.ones(n); xt[0]+=0.01
for i in range(2000): xt=rk4(xt)
ncyc=1200; truth=[]; 
for i in range(ncyc): xt=rk4(xt); truth.append(xt.copy())
truth=np.array(truth); sig=1.0; obs=truth+sig*rng.normal(size=truth.shape)
print('std of truth %.2f; obs error %.1f'%(truth.std(),sig))
def gc(d,c):  # Gaspari-Cohn
    z=np.abs(d)/c; r=np.zeros_like(z)
    a=z<=1; b=(z>1)&(z<=2)
    r[a]=-0.25*z[a]**5+0.5*z[a]**4+5/8*z[a]**3-5/3*z[a]**2+1
    r[b]=z[b]**5/12-0.5*z[b]**4+5/8*z[b]**3+5/3*z[b]**2-5*z[b]+4-2/(3*z[b]); return r
idx=np.arange(n); D=np.abs(idx[:,None]-idx[None,:]); D=np.minimum(D,n-D)
def enkf(N,infl,loc,seed=1,H_every=1):
    r=np.random.default_rng(seed); X=truth[0]+2*r.normal(size=(N,n)); err=[]
    obs_idx=np.arange(0,n,H_every); Hm=np.eye(n)[obs_idx]; R=sig**2*np.eye(len(obs_idx)); rho=gc(D,loc) if loc else np.ones((n,n))
    for t in range(1,ncyc):
        X=rk4(X); m=X.mean(0); A=X-m; A=m+infl*A-m+0*m; Xa=m+A; 
        P=(A.T@A)/(N-1); Pl=rho*P; S=Hm@Pl@Hm.T+R; K=Pl@Hm.T@np.linalg.inv(S)
        yo=obs[t][obs_idx]+sig*r.normal(size=(N,len(obs_idx)))
        X=Xa+(yo-Xa@Hm.T)@K.T
        if t>200: err.append(np.sqrt(np.mean((X.mean(0)-truth[t])**2)))
        if not np.all(np.isfinite(X)) or np.abs(X).max()>1e3: return np.inf
    return np.mean(err)
print('L96 n=40 F=8, all variables observed with error 1 every 0.05 time units; analysis RMSE (time mean after 200 cycles)')
print('N=40 members, no inflation, no localisation: %.2f'%enkf(40,1.0,0))
for N in (10,20,40):
    for infl in (1.0,1.05,1.15):
        print('N=%2d  inflation %.2f  no localisation: %.2f   localisation radius 4: %.2f'%(N,infl,enkf(N,infl,0),enkf(N,infl,4)))
