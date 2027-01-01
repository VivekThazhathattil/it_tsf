"""Echo-state network (reservoir computing) forecast of Lorenz-63; notes/onenote/r2e.tex ch23. Validity: normalised error < 0.4 of attractor rms."""
import numpy as np, math, time
sg,rh,bt=10.,28.,8/3
def F(u): x,y,z=u; return np.array([sg*(y-x),x*(rh-z)-y,x*y-bt*z])
dtl=0.02; lam1=0.9056
def series(n,burn=2000):
    u=np.array([1.,1.,20.]); out=np.empty((n,3))
    for i in range(n+burn):
        k1=F(u);k2=F(u+dtl/2*k1);k3=F(u+dtl/2*k2);k4=F(u+dtl*k3); u=u+dtl/6*(k1+2*k2+2*k3+k4)
        if i>=burn: out[i-burn]=u
    return out
data=series(50000); mu=data.mean(0); sd=data.std(0); dn=(data-mu)/sd
natt=np.sqrt(np.mean(np.sum(dn**2,1)))
def run(Nr,rho,sig,beta,dens,noise,seed=1,ntrain=30000,nst=20):
    r_=np.random.default_rng(seed)
    Wm=r_.normal(size=(Nr,Nr))*(r_.random((Nr,Nr))<dens); Wm*=rho/max(abs(np.linalg.eigvals(Wm)))
    Win=(r_.random((Nr,3))*2-1)*sig; bias=(r_.random(Nr)*2-1)*0.1
    r=np.zeros(Nr); R=np.empty((ntrain,Nr))
    for t in range(ntrain):
        u=dn[t]+noise*r_.normal(size=3); r=np.tanh(Wm@r+Win@u+bias); R[t]=r
    X=R[200:]; Y=dn[201:ntrain+1]
    Wout=np.linalg.solve(X.T@X+beta*np.eye(Nr),X.T@Y).T
    hor=[]
    for s in range(nst):
        t0=ntrain+300+s*700; rr=np.zeros(Nr)
        for t in range(t0-300,t0+1): rr=np.tanh(Wm@rr+Win@dn[t]+bias)
        h=0
        for k in range(1,1200):
            u=Wout@rr; rr=np.tanh(Wm@rr+Win@u+bias)
            if np.linalg.norm(u-dn[t0+k])>0.4*natt: break
            h=k
        hor.append(h*dtl*lam1)
    return np.array(hor)
if __name__=='__main__':
    t0=time.time()
    for cfg in [(1000,0.9,0.1,1e-6,0.02,0.0),(1000,0.9,0.1,1e-4,0.02,1e-3),(1000,0.9,0.1,1e-6,0.02,1e-2),(1000,1.0,0.3,1e-6,0.01,1e-3),(1000,0.6,0.2,1e-8,0.02,1e-3)]:
        h=run(*cfg); print(cfg,'median',np.median(h),'mean',h.mean(),'q25',np.percentile(h,25),'q75',np.percentile(h,75),'t',round(time.time()-t0))
