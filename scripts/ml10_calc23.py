import numpy as np
from sklearn.neighbors import KNeighborsRegressor
from sklearn.model_selection import KFold
rng=np.random.default_rng(0)
def ou(n,phi): x=np.zeros(n); e=rng.normal(size=n)*np.sqrt(1-phi**2)
def ou(n,phi):
    x=np.zeros(n); e=rng.normal(size=n)*np.sqrt(1-phi**2)
    for i in range(1,n): x[i]=phi*x[i-1]+e[i]
    return x
def r2(y,p): return 1-np.sum((y-p)**2)/np.sum((y-y.mean())**2)
n=6000; phi=0.995; tau=1/(1-phi)
res={}
from scipy.ndimage import binary_dilation
for s_ in range(10):
    z=np.c_[ou(n,phi),ou(n,phi),ou(n,phi)]; y=ou(n,phi)
    def cv(split):
        P=np.zeros(n)
        for tr,te in split: P[te]=KNeighborsRegressor(5).fit(z[tr],y[tr]).predict(z[te])
        return r2(y,P)
    res.setdefault('shuffled 5-fold',[]).append(cv(KFold(5,shuffle=True,random_state=s_).split(z)))
    bl=np.arange(n)//300; fold=np.random.default_rng(s_).permutation(20)%5
    for gap in (0,50,200,400):
        sp=[]
        for k in range(5):
            tm=np.isin(bl,np.where(fold==k)[0]); trm=~binary_dilation(tm,iterations=gap) if gap>0 else ~tm; sp.append((np.where(trm)[0],np.where(tm)[0]))
        res.setdefault('20 blocks of 300 samples, gap %d'%gap,[]).append(cv(sp))
print('three independent slow features and an independent slow target (AR(1) phi=0.995, correlation time %d samples); kNN regression R^2 (true value: <= 0)'%tau)
for k,v in res.items(): print(' %-30s R2 = %+.3f +- %.3f'%(k,np.mean(v),np.std(v)))
# spatial
M=64; kx=np.fft.fftfreq(M)*M; KX,KY=np.meshgrid(kx,kx); ell=0.08
def grf():
    a=np.fft.fft2(rng.normal(size=(M,M)))*np.exp(-(KX**2+KY**2)*(2*np.pi*ell)**2/4); f=np.fft.ifft2(a).real; return (f-f.mean())/f.std()
ii,jj=np.meshgrid(np.arange(M),np.arange(M),indexing='ij'); ii=ii.ravel(); jj=jj.ravel()
out={}
for rep in range(10):
    F=[grf().ravel() for _ in range(4)]; Z=np.c_[F[0],F[1],F[2]]; y=F[3]
    def cvp(tr_te):
        P=np.zeros(M*M)
        for tr,te in tr_te: P[te]=KNeighborsRegressor(5).fit(Z[tr],y[tr]).predict(Z[te])
        return r2(y,P)
    out.setdefault('random pixels 5-fold',[]).append(cvp(KFold(5,shuffle=True,random_state=rep).split(Z)))
    bid=(ii//16)*4+(jj//16); fold=np.random.default_rng(rep).permutation(16)%5
    for bw in (0,3,6,10):
        sp=[]
        for k in range(5):
            tm=np.isin(bid,np.where(fold==k)[0]).reshape(M,M); trm=~binary_dilation(tm,structure=np.ones((3,3)),iterations=bw) if bw>0 else ~tm; sp.append((np.where(trm.ravel())[0],np.where(tm.ravel())[0]))
        out.setdefault('16x16-cell blocks, buffer %d cells'%bw,[]).append(cvp(sp))
print('spatial: 64x64 grid, Gaussian random fields with length %.2f of the domain (%.1f cells); three independent nuisance fields as features, independent target field'%(ell,ell*M))
for k,v in out.items(): print(' %-28s R2 = %+.3f +- %.3f'%(k,np.mean(v),np.std(v)))
