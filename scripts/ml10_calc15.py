import numpy as np
rng=np.random.default_rng(0); dt=0.1; t=np.arange(0,60,dt)
s1,w1,s2,w2=-0.05,2.0,-0.10,3.3
x0=np.exp(s1*t)*np.cos(w1*t)+0.5*np.exp(s2*t)*np.cos(w2*t+1)
def dmd_eigs(X,Y,r):
    U,S,Vt=np.linalg.svd(X,full_matrices=False); U,S,Vt=U[:,:r],S[:r],Vt[:r]; At=U.T@Y@Vt.T/S; mu=np.linalg.eigvals(At); return np.log(mu.astype(complex))/dt
def hankel(x,d): return np.array([x[i:len(x)-d+1+i] for i in range(d)])
print('true continuous eigenvalues: %.2f%+.2fi, %.2f%+.2fi (and conjugates)'%(s1,w1,s2,w2))
print('standard DMD on the scalar probe (state dimension 1):',dmd_eigs(x0[None,:-1],x0[None,1:],1))
for noise in (0,0.01,0.05):
    x=x0+noise*rng.normal(size=len(x0))
    for d in (4,10,40):
        H=hankel(x,d); X,Y=H[:,:-1],H[:,1:]
        for r in (4,):
            lam=dmd_eigs(X,Y,r); lam=lam[lam.imag>0]; lam=lam[np.argsort(lam.imag)]
            print(' noise %.2f  delays %2d rank %d: '%(noise,d,r)+'  '.join('%.3f%+.3fi'%(l.real,l.imag) for l in lam))
# DMDc: x_{k+1}=A x_k + B u_k, 2D damped oscillator driven by random forcing
th=0.6; A=0.97*np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]]); B=np.array([[1.],[0.5]]); n=400
X=np.zeros((2,n+1)); U=np.cos(0.25*np.arange(n))[None,:]
for k in range(n): X[:,k+1]=A@X[:,k]+(B@U[:,k])
Xp,Xm=X[:,1:],X[:,:-1]
Ad=Xp@np.linalg.pinv(Xm); G=Xp@np.linalg.pinv(np.vstack([Xm,U])); Ac=G[:,:2]
f=lambda M:(np.round(np.abs(np.linalg.eigvals(M)),4),np.round(np.angle(np.linalg.eigvals(M)),4))
print('forced system: true |mu|,angle',f(A),' plain DMD',f(Ad),' DMDc',f(Ac),'; B_hat',np.round(G[:,2],3))
