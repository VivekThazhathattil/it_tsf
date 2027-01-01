import numpy as np, time
from scipy.stats import qmc
from scipy.linalg import solve_banded
# slab 0<x<1 (symmetric, half domain), rho c u_t = (k(u) u_x)_x, k=1+beta*u, initial u=1, outer surface cooled: -k u_x = Bi*u at x=1, symmetry at x=0
def sim(beta,Bi,N=80,tend=0.3,dt=2e-3):
    dx=1/N; u=np.ones(N); nt=int(tend/dt)
    for _ in range(nt):
        for it in range(2):  # linearised implicit Euler with lagged conductivity, 2 Picard sweeps
            uk=u if it==0 else un
            kf=1+beta*0.5*(uk[1:]+uk[:-1]); r=dt/dx**2
            ab=np.zeros((3,N)); diag=np.ones(N); lo=np.zeros(N-1); up=np.zeros(N-1)
            diag[:-1]+=r*kf; diag[1:]+=r*kf; up[:]=-r*kf; lo[:]=-r*kf
            diag[0]-=r*kf[0]*0+r*kf[0]*0; # symmetry: ghost cell => flux zero at x=0
            diag[0]=1+r*kf[0]; diag[-1]=1+r*kf[-1]+dt/dx*Bi   # convective loss at x=1 (lagged), flux Bi*u_{N-1}
            ab[0,1:]=up; ab[1]=diag; ab[2,:-1]=lo; un=solve_banded((1,1),ab,u)
        u=un
    return u[0]
t0=time.perf_counter(); y0=sim(0.5,2.0); tsim=time.perf_counter()-t0
print('one simulation: %.3f s; centre temperature %.4f for beta=0.5, Bi=2'%(tsim,y0))
sam=lambda n,seed: qmc.scale(qmc.Sobol(2,seed=seed).random(n),[0,0.1],[2,10])
rng=np.random.default_rng(0)
te=sam(200,99); t0=time.perf_counter(); yte=np.array([sim(*p) for p in te]); print('200 test sims %.1f s; range of output %.3f..%.3f'%(time.perf_counter()-t0,yte.min(),yte.max()))
def gp(Xtr,ytr,ell,lam=1e-8):
    sc=np.array([2,10.]); A=Xtr/sc; k=lambda P,Q:np.exp(-0.5*((P[:,None,:]-Q[None,:,:])**2/ell**2).sum(-1))
    m=ytr.mean(); al=np.linalg.solve(k(A,A)+lam*np.eye(len(A)),ytr-m); return lambda X:m+k(X/sc,A)@al
for n in (8,16,32,64,128):
    Xtr=sam(n,1); ytr=np.array([sim(*p) for p in Xtr]); best=None
    for ell in (0.2,0.4,0.8,1.6):   # choose length scale by 5-fold CV
        e=0
        for f in range(5):
            idx=np.arange(n)%5==f; g=gp(Xtr[~idx],ytr[~idx],ell,1e-6); e+=np.sum((g(Xtr[idx])-ytr[idx])**2)
        if best is None or e<best[0]: best=(e,ell)
    t0=time.perf_counter(); g=gp(Xtr,ytr,best[1],1e-6); fit=time.perf_counter()-t0; t0=time.perf_counter(); p=g(te); tp=(time.perf_counter()-t0)/len(te)
    print(' n_train=%3d  ell=%.1f  test rmse %.2e (%.2f%% of output range)  break-even number of queries Q* = %.0f'%(n,best[1],np.sqrt(np.mean((p-yte)**2)),100*np.sqrt(np.mean((p-yte)**2))/(yte.max()-yte.min()),(n*tsim+fit)/(tsim-tp)))
