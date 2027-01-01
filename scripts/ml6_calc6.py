import numpy as np
from scipy.stats import beta
rng=np.random.default_rng(7)
print('linear AE vs PCA')
D,r,N=10,2,500;Z=rng.normal(size=(N,D))*np.array([3,2,1,.5,.4,.3,.2,.2,.1,.1]);Q,_=np.linalg.qr(rng.normal(size=(D,D)));X=Z@Q.T;X-=X.mean(0)
We=rng.normal(size=(r,D))*.1;Wd=rng.normal(size=(D,r))*.1;lr=0.01
for it in range(20000):
    H=X@We.T;E=H@Wd.T-X;gd=E.T@H/N;ge=(Wd.T@E.T)@X/N;Wd-=lr*gd;We-=lr*ge
U=np.linalg.svd(X,full_matrices=False)[2][:r].T;P=U@U.T
Qd=np.linalg.qr(Wd)[0];print('subspace dist ||P_AE-P_PCA||_F',np.linalg.norm(Qd@Qd.T-P),' AE MSE',np.mean(E**2)*D,' PCA MSE',np.sum(np.linalg.svd(X,compute_uv=False)[r:]**2)/N)
print('AE decoder not orthonormal: Wd^T Wd =',np.round(Wd.T@Wd,2).tolist())
print('Wilson CI 60/100')
k,n=60,100;lo=beta.ppf(.025,k,n-k+1);hi=beta.ppf(.975,k+1,n-k);print('Clopper-Pearson',lo,hi,' n for +-3%: ',(1.96**2*.25)/.03**2)
print('MAP shrink: pretrained N(0,1) prior on mean, 5 samples mean 2, noise var 1:',[(lam,5*2/(5+lam)) for lam in (0,1,5,20)])
print('bias amplification T',[(T,.7**(1/T)/(.7**(1/T)+.3**(1/T))) for T in (1,.5,.25)])
# receptive field calc sanity, ViT/dense
print('dense layer 224x224x3 -> 1000:',224*224*3*1000)
print('3x3 conv 3->64 params',3*3*3*64+64)
