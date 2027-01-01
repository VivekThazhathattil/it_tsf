import numpy as np
rng=np.random.default_rng(2)
def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u)-1; ind=np.arange(1,len(v)+1); rho=np.nonzero(u-css/ind>0)[0][-1]; th=css[rho]/(rho+1); return np.maximum(v-th,0)
def randrot():
    q,r=np.linalg.qr(rng.normal(size=(3,3))); q*=np.sign(np.diag(r)); 
    if np.linalg.det(q)<0: q[:,0]*=-1
    return q
n=20000; I=np.eye(3)/3
for alpha in (3.0,0.7):
    print('true states: eigenvalues of R_ij/2k ~ Dirichlet(%.1f,%.1f,%.1f) (alpha small = near the edges of the realizable triangle)'%(alpha,alpha,alpha))
    lam=rng.dirichlet([alpha]*3,size=n); Q=[randrot() for _ in range(n)]
    for sig in (0.02,0.05,0.10):
        viol=0; e0=0; e1=0; sh=0
        for i in range(n):
            R=Q[i]@np.diag(lam[i])@Q[i].T; E=rng.normal(size=(3,3))*sig; E=(E+E.T)/2; E-=np.trace(E)/3*np.eye(3); Rh=R+E
            w,V=np.linalg.eigh(Rh)
            if w.min()<0: viol+=1
            Rp=V@np.diag(proj_simplex(w))@V.T
            e0+=np.sum((Rh-R)**2); e1+=np.sum((Rp-R)**2)
        print('  noise %.2f: unrealizable %.1f%%   rms Frobenius error before %.4f after projection %.4f'%(sig,100*viol/n,np.sqrt(e0/n),np.sqrt(e1/n)))
