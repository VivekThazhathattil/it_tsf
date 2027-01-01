import numpy as np
from scipy.integrate import solve_ivp
mu_,om=0.2,1.0; dt=0.2
f=lambda t,s:[mu_*s[0]-om*s[1]-(s[0]**2+s[1]**2)*s[0], om*s[0]+mu_*s[1]-(s[0]**2+s[1]**2)*s[1]]
rng=np.random.default_rng(0)
def pairs(n):
    r=rng.uniform(0.05,1.3,n); a=rng.uniform(0,2*np.pi,n); S=np.c_[r*np.cos(a),r*np.sin(a)]
    return S,np.array([solve_ivp(f,[0,dt],s,rtol=1e-11,atol=1e-13).y[:,-1] for s in S])
Xtr,Ytr=pairs(1500); Xte,Yte=pairs(1500)
def dic(S,d): x,y=S.T; return np.stack([x**p*y**q for p in range(d+1) for q in range(d+1-p)],1)
theory=sorted([(n*om*1j-2*mu_*m) for n in range(-4,5) for m in range(0,4)],key=lambda z:(-z.real,abs(z.imag)))
def run(d,Dfun=dic):
    A,B=Dfun(Xtr,d),Dfun(Ytr,d); K=np.linalg.lstsq(A,B,rcond=None)[0]; w,V=np.linalg.eig(K); lam=np.log(w.astype(complex))/dt
    At,Bt=Dfun(Xte,d),Dfun(Yte,d); out=[]
    for i in range(len(w)):
        phi=lambda D:D@V[:,i]; res=np.linalg.norm(phi(Bt)-w[i]*phi(At))/np.linalg.norm(phi(At)); out.append((lam[i],res))
    return out
th=np.array(theory)
print('theory: eigenvalues i*n*omega - 2*mu*m, mu=0.2: m=0: 0, +-i, +-2i ...; m=1: -0.4, -0.4+-i; m=2: -0.8 ...')
for d in (2,4,6,8):
    out=run(d); good=[(l,r) for l,r in out if r<1e-2]
    print('degree %d: %d dictionary functions; %d eigenpairs with held-out residual <1e-2; median residual of rest %.2f'%(d,len(out),len(good),np.median([r for l,r in out if r>=1e-2]) if len(good)<len(out) else 0))
    print('   accepted eigenvalues (Re, Im), distance to nearest theoretical: ',[ (round(l.real,3),round(l.imag,3),round(float(np.min(abs(th-l))),3)) for l,r in sorted(good,key=lambda a:(-a[0].real,abs(a[0].imag)))][:12])
    bad=[(l,r) for l,r in out if r>=1e-2]; print('   rejected: ',len(bad),' e.g. ',[(round(l.real,2),round(l.imag,2),round(r,2)) for l,r in bad[:4]])
