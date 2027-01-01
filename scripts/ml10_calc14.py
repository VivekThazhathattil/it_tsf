import numpy as np, itertools
from scipy.integrate import solve_ivp
s_,r_,b_=10.,28.,8/3
lor=lambda t,u:[s_*(u[1]-u[0]),u[0]*(r_-u[2])-u[1],u[0]*u[1]-b_*u[2]]
dt=0.01; T=20; t=np.arange(0,T+dt/2,dt)
u0=solve_ivp(lor,[0,30],[1,1,1],rtol=1e-10,atol=1e-12).y[:,-1]
X=solve_ivp(lor,[0,T],u0,t_eval=t,rtol=1e-11,atol=1e-12).y.T
names=['1','x','y','z','xx','xy','xz','yy','yz','zz']
def lib(X): x,y,z=X.T; return np.stack([np.ones_like(x),x,y,z,x*x,x*y,x*z,y*y,y*z,z*z],1)
true=np.zeros((10,3)); true[1,0]=-s_; true[2,0]=s_; true[1,1]=r_; true[2,1]=-1; true[6,1]=-1; true[3,2]=-b_; true[5,2]=1
def stlsq(A,Y,lam,it=10):
    W=np.linalg.lstsq(A,Y,rcond=None)[0]
    for _ in range(it):
        small=np.abs(W)<lam; W[small]=0
        for j in range(Y.shape[1]):
            big=~small[:,j]
            if big.any(): W[big,j]=np.linalg.lstsq(A[:,big],Y[:,j],rcond=None)[0]
    return W
def deriv_fd(Xn): return (Xn[2:]-Xn[:-2])/(2*dt), Xn[1:-1]
def weak(Xn,wl=60,stride=10,p=4):
    # integrate against phi(t)=(s(1-s))^p on windows [t0,t0+wl*dt]: int phi x' dt = -int phi' x dt ; int phi Theta(x) dt
    s=np.linspace(0,1,wl+1); phi=(s*(1-s))**p; dphi=p*(s*(1-s))**(p-1)*(1-2*s)/(wl*dt)   # dphi/dt
    w=np.ones(wl+1); w[0]=w[-1]=0.5; w*=dt
    A=[];Y=[]; Th=lib(Xn)
    for i in range(0,len(Xn)-wl,stride):
        sl=slice(i,i+wl+1); A.append((phi*w)@Th[sl]); Y.append(-(dphi*w)@Xn[sl])
    return np.array(A),np.array(Y)

def stl(A,Y,lam,it=10):
    W=np.linalg.lstsq(A,Y,rcond=None)[0]
    for _ in range(it):
        small=np.abs(W)<lam; W[small]=0
        for j in range(Y.shape[1]):
            big=~small[:,j]
            if big.any(): W[big,j]=np.linalg.lstsq(A[:,big],Y[:,j],rcond=None)[0]
    return W
SIGS=(0,0.01,0.1,0.5)
def report(lam,verbose=False):
    rng=np.random.default_rng(0)
    for sig in SIGS:
        res={}
        for name in ('finite-difference','weak form'):
            ok=0; err=[]; nterm=[]
            for rep in range(10 if sig>0 else 1):
                Xn=X+sig*rng.normal(size=X.shape)
                if name=='finite-difference': dX,Xc=deriv_fd(Xn); A=lib(Xc); Y=dX
                else: A,Y=weak(Xn)
                W=stl(A,Y,lam); ok+=np.array_equal(W!=0,true!=0); err.append(np.linalg.norm(W-true)/np.linalg.norm(true)); nterm.append(int((W!=0).sum()))
                if verbose and sig==0: print(name,np.round(W,3).T)
            res[name]=(ok,len(err),np.median(err),np.median(nterm))
        print(' noise %.2f: '%sig+'; '.join('%s: exact support %d/%d, median coeff err %.1e, median #terms %d'%(k,*v) for k,v in res.items()))
print('Lorenz-63 dt=0.01, T=20, degree-2 library (true model has 7 nonzero terms)')
report(0.5,False)
SIGS=(0.1,1.0,2.0); print('noise 1 and 2 (state std 8), threshold 0.5:'); report(0.5)
SIGS=(0.1,); print('threshold 0.01 (too small), noise 0.1:'); report(0.01)
print('threshold 3 (too big), noise 0.1:'); report(3.0)
