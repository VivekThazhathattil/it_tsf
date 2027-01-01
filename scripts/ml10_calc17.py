import numpy as np
N=128; L=2*np.pi; x=np.arange(N)*L/N; k=np.fft.fftfreq(N,1/N); nu=0.1; dtd=0.01; sub=10
msk=np.abs(k)<N/3
def rhs(u):
    uh=np.fft.fft(u)*msk; return -u*np.fft.ifft(1j*k*uh).real+nu*np.fft.ifft(-k**2*uh).real
def adv(u):
    h=dtd/sub
    for _ in range(sub):
        k1=rhs(u);k2=rhs(u+h/2*k1);k3=rhs(u+h/2*k2);k4=rhs(u+h*k3);u=u+h/6*(k1+2*k2+2*k3+k4)
    return u
u=np.sin(x)+0.5*np.sin(2*x+1)+0.3*np.cos(3*x)
U=[u]
for i in range(300): u=adv(u); U.append(u)
U=np.array(U); t=np.arange(len(U))*dtd
rng=np.random.default_rng(0)
def derivs(Un,K):
    f=lambda q: np.fft.ifft((1j*k)**q*np.fft.fft(Un,axis=1)*(np.abs(k)<=K),axis=1).real
    return [Un]+[f(q) for q in (1,2,3)]
names=['1']+['u','uu']; 
def library(Un,K):
    D=derivs(Un,K); cols=[];nm=[]
    for p,pn in ((0,''),(1,'u'),(2,'u^2')):
        for q in range(4):
            if p==0 and q==0: cols.append(np.ones_like(Un)); nm.append('1'); continue
            if q==0 and p==0: continue
            base=Un**p if p>0 else 1
            d=D[q] if q>0 else 1
            if q==0: cols.append(Un**p); nm.append(pn)
            else: cols.append(base*d); nm.append((pn+' ' if pn else '')+'u_'+'x'*q)
    return np.stack([c.reshape(-1) for c in cols],1),nm
def fit(Un,K,lam):
    ut=(Un[2:]-Un[:-2])/(2*dtd); A,nm=library(Un[1:-1],K); y=ut.reshape(-1)
    sc=np.linalg.norm(A,axis=0); As=A/sc; w=np.linalg.lstsq(As,y,rcond=None)[0]
    for _ in range(10):
        small=np.abs(w)<lam; w[small]=0; big=~small
        if big.any(): w[big]=np.linalg.lstsq(As[:,big],y,rcond=None)[0]
    return w/sc,nm,np.linalg.cond(As)
print('Burgers u_t=-u u_x+0.1 u_xx; library u^p d^q u/dx^q (p<=2,q<=3), 12 candidate terms (names: u_x = du/dx ...)')
for sig in (0,1e-4,1e-3,1e-2):
    Un=U+sig*rng.normal(size=U.shape)*np.std(U)
    for K in (6,20):
        for lam in (0.02,):
            w,nm,c=fit(Un,K,lam); terms=['%s:%.3f'%(n,v) for n,v in zip(nm,w) if v!=0]
            print(' noise %.0e (rel. to std), spectral cutoff K=%2d: '%(sig,K)+', '.join(terms))
print('cond of the (column-normalised) library matrix:',round(c))
