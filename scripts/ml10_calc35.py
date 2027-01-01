import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.datasets import load_digits
from sklearn.neural_network import MLPClassifier
from sklearn.metrics import roc_auc_score
from sklearn.neighbors import NearestNeighbors
from sklearn.model_selection import train_test_split
from scipy.special import logsumexp
rng=np.random.default_rng(0)
X,y=load_digits(return_X_y=True); X=X/16.; idm=y<=6
Xid,yid=X[idm],y[idm]; Xtr,Xte,ytr,yte=train_test_split(Xid,yid,test_size=0.4,random_state=0)
Xnear=X[~idm]; Xfar=rng.uniform(0,1,size=(500,64)); Xfar2=np.clip(Xte[:500]+0.0,0,1)[:, ::-1]*0+rng.normal(0.5,0.3,size=(500,64)).clip(0,1)
net=MLPClassifier((64,),activation='relu',max_iter=2000,random_state=0).fit(Xtr,ytr)
def feats(Z): return np.maximum(Z@net.coefs_[0]+net.intercepts_[0],0)
def logits(Z): return feats(Z)@net.coefs_[1]+net.intercepts_[1]
print('ID: digits 0-6 (MLP test accuracy %.3f); near-OOD: digits 7,8,9 (%d images); far-OOD: uniform noise images, Gaussian-noise images'%(net.score(Xte,yte),len(Xnear)))
# Mahalanobis on penultimate features, class means + shared covariance
F=feats(Xtr); mu=np.array([F[ytr==c].mean(0) for c in range(7)]); S=sum(np.cov(F[ytr==c].T)*(np.sum(ytr==c)-1) for c in range(7))/(len(F)-7); P=np.linalg.inv(S+1e-2*np.eye(S.shape[0]))
def maha(Z): f=feats(Z); return -np.min([np.einsum('ij,jk,ik->i',f-m,P,f-m) for m in mu],0)
nn=NearestNeighbors(n_neighbors=5).fit(Xtr)
scores={'max softmax probability (MSP)':lambda Z:np.max(np.exp(logits(Z)-logsumexp(logits(Z),1,keepdims=True)),1),
 'max logit':lambda Z:logits(Z).max(1),'energy  T*logsumexp(logits/T), T=1':lambda Z:logsumexp(logits(Z),1),
 'Mahalanobis (penultimate features)':maha,'kNN distance in pixel space (k=5)':lambda Z:-nn.kneighbors(Z)[0][:,-1]}
for name,sc in scores.items():
    a=[roc_auc_score(np.r_[np.ones(len(Xte)),np.zeros(len(Xo))],np.r_[sc(Xte),sc(Xo)]) for Xo in (Xnear,Xfar,Xfar2)]
    print(' %-40s AUROC near-OOD %.3f  uniform noise %.3f  gaussian noise %.3f'%(name,*a))
p=np.exp(logits(Xfar)-logsumexp(logits(Xfar),1,keepdims=True)).max(1); print('mean max-softmax of uniform-noise images %.3f (ID test %.3f): a confident prediction on garbage'%(p.mean(),np.exp(logits(Xte)-logsumexp(logits(Xte),1,keepdims=True)).max(1).mean()))
