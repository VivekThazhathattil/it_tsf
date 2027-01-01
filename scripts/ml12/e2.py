import numpy as np, time, timeit
from scipy import optimize, integrate, stats, sparse
from scipy.sparse.linalg import spsolve
# scipy optimize
def rosen(x): return sum(100*(x[1:]-x[:-1]**2)**2+(1-x[:-1])**2)
def grad(x):
    g=np.zeros_like(x); g[:-1]=-400*x[:-1]*(x[1:]-x[:-1]**2)-2*(1-x[:-1]); g[1:]+=200*(x[1:]-x[:-1]**2); return g
x0=np.full(10,-1.0)
for m,jac in [('Nelder-Mead',None),('BFGS',None),('BFGS',grad),('L-BFGS-B',grad),('CG',grad),('Newton-CG',grad)]:
    r=optimize.minimize(rosen,x0,jac=jac,method=m,options=({'maxiter':20000,'maxfev':40000} if m=='Nelder-Mead' else {}))
    print(m,'jac' if jac else 'fd',r.success,'nfev',r.nfev,'f %.2e'%r.fun,'err',np.abs(r.x-1).max())
print('check_grad',optimize.check_grad(rosen,grad,x0))
# ivp Lorenz stiff? simple decay with RK45 vs error
f=lambda t,y:[-1000*(y[0]-np.cos(t))]
for m in ('RK45','Radau'):
    s=integrate.solve_ivp(f,[0,10],[0],method=m,rtol=1e-6,atol=1e-9); print(m,'nfev',s.nfev,'nsteps',len(s.t))
print('quad',integrate.quad(lambda x:np.exp(-x**2),-np.inf,np.inf)[0],np.sqrt(np.pi))
# stats
rng=np.random.default_rng(0); a=rng.normal(0,1,50); b=rng.normal(0.5,1,50)
print(stats.ttest_ind(a,b), stats.ks_2samp(a,b), stats.mannwhitneyu(a,b))
# sparse Poisson
def poisson2d(n):
    I=sparse.identity(n); T=sparse.diags([-1,2,-1],[-1,0,1],shape=(n,n)); return (sparse.kron(I,T)+sparse.kron(T,I)).tocsc()
for n in (30,60,100):
    A=poisson2d(n); b=np.ones(n*n)
    t0=time.perf_counter(); x=spsolve(A,b); ts=time.perf_counter()-t0
    Ad=A.toarray(); t0=time.perf_counter(); xd=np.linalg.solve(Ad,b); td=time.perf_counter()-t0
    print(n,'N',n*n,'nnz',A.nnz,'sparse MB %.2f'%((A.data.nbytes+A.indices.nbytes+A.indptr.nbytes)/1e6),'dense MB %.1f'%(Ad.nbytes/1e6),'t sparse %.4f dense %.3f'%(ts,td),'diff',abs(x-xd).max())
A=poisson2d(300); print('n=300 nnz',A.nnz,'dense would be GB',(90000**2*8)/1e9)
t0=time.perf_counter(); spsolve(A,np.ones(90000)); print('spsolve 90000 unknowns',time.perf_counter()-t0)
from scipy.sparse.linalg import cg
t0=time.perf_counter(); x,info=cg(A,np.ones(90000),rtol=1e-8,maxiter=5000); print('cg',info,time.perf_counter()-t0, np.linalg.norm(A@x-1))
