import numpy as np, itertools, math
f=lambda X:2*X[...,0]+X[...,1]*X[...,2]
x=np.array([1.,1.,1.]); base=np.zeros(3); d=3
def v(S,bg):  # interventional value function: features in S fixed to x, others drawn from the background rows
    Z=bg.copy(); 
    for j in S: Z[:,j]=x[j]
    return f(Z).mean()
def shap(bg):
    phi=np.zeros(d)
    for i in range(d):
        for r in range(d):
            for S in itertools.combinations([j for j in range(d) if j!=i],r):
                w=math.factorial(r)*math.factorial(d-r-1)/math.factorial(d)
                phi[i]+=w*(v(S+(i,),bg)-v(S,bg))
    return phi
phi=shap(base[None,:]); print('f=2x1+x2x3, x=(1,1,1), baseline 0: Shapley',phi,'sum',phi.sum(),'f(x)-f(base)=',f(x)-f(base))
# permutation view
perms=list(itertools.permutations(range(3))); ph=np.zeros(3)
for p in perms:
    cur=[]; prev=v((),base[None,:])
    for i in p: cur.append(i); nv=v(tuple(cur),base[None,:]); ph[i]+=(nv-prev); prev=nv
print('  average over the 6 orderings:',ph/6)
print('  marginal contribution of feature 2 in each ordering:',[ (lambda p:[v(tuple(p[:p.index(1)+1]),base[None,:])-v(tuple(p[:p.index(1)]),base[None,:])][0])(p) for p in perms])
# background of 200 random points, independent N(0,1)
rng=np.random.default_rng(0); bg=rng.normal(size=(20000,3)); phib=shap(bg); print('background N(0,1)^3 (20000 draws): Shapley',np.round(phib,3),'sum',round(phib.sum(),3),' f(x)-E f=',round(float(f(x)-f(bg).mean()),3),'; exact: phi1=2*(1-0)=2, phi2=phi3 = (x2x3-E[x2x3])/2 ... =0.5')
# correlated features: x2 = x1 copy; model uses x1 only: f=x1. instance x=(1,1)
print('correlated copy x2=x1, model f=x1 only:')
bg=rng.normal(size=(20000,2)); bg[:,1]=bg[:,0]; g=lambda Z:Z[...,0]; xx=np.array([1.,1.])
def v2(S,bg):
    Z=bg.copy()
    for j in S: Z[:,j]=xx[j]
    return g(Z).mean()
phi2=[0.5*(v2((i,),bg)-v2((),bg))+0.5*(v2((0,1),bg)-v2((1-i,),bg)) for i in (0,1)]; print('  interventional Shapley',np.round(phi2,3),'(model ignores x2 -> phi2=0)')
# conditional (observational) value function: E[f | x_S]; for the copy, conditioning on x2=1 fixes x1=1
vc={(): 0.0,(0,):1.0,(1,):1.0,(0,1):1.0}; phic=[0.5*(vc[(i,)]-vc[()])+0.5*(vc[(0,1)]-vc[(1-i,)]) for i in (0,1)]; print('  conditional Shapley',phic,'(credit shared although model never reads x2)')
# cost
print('exact Shapley needs 2^d evaluations per instance (with background size B: B*2^d model calls): d=10 ->',2**10,'; d=30 ->',2**30)
