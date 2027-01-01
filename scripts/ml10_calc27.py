import numpy as np, warnings; warnings.filterwarnings('ignore')
from scipy.optimize import minimize_scalar
from scipy import stats
from sklearn.datasets import load_digits
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split
rng=np.random.default_rng(0)
X,y=load_digits(return_X_y=True); X=X/16.
Xtr,Xr,ytr,yr=train_test_split(X,y,train_size=300,random_state=0); Xv,Xte,yv,yte=train_test_split(Xr,yr,train_size=400,random_state=0)
clf=LogisticRegression(C=1e4,max_iter=5000).fit(Xtr,ytr)
sm=lambda z:(np.exp(z-z.max(1,keepdims=True))/np.exp(z-z.max(1,keepdims=True)).sum(1,keepdims=True))
nll=lambda p,y:-np.mean(np.log(p[np.arange(len(y)),y]+1e-12))
def ece(p,y,bins=15,mass=False):
    conf=p.max(1); ok=(p.argmax(1)==y); 
    edges=np.quantile(conf,np.linspace(0,1,bins+1)) if mass else np.linspace(0,1,bins+1); edges[0]=0; edges[-1]=1+1e-9
    e=0
    for i in range(bins):
        m=(conf>=edges[i])&(conf<edges[i+1])
        if m.any(): e+=m.mean()*abs(ok[m].mean()-conf[m].mean())
    return e
zv,zt=clf.decision_function(Xv),clf.decision_function(Xte)
T=minimize_scalar(lambda T:nll(sm(zv/T),yv),bounds=(0.1,20),method='bounded').x
print('digits, multinomial LR trained on 300 images with weak regularisation (C=1e4); validation 400, test %d'%len(yte))
for name,z in (('uncalibrated',zt),('temperature scaled, T=%.2f'%T,zt/T)):
    p=sm(z); print(' %-28s accuracy %.3f  NLL %.3f  mean confidence %.3f  ECE(15 equal-width) %.3f  ECE(5) %.3f  ECE(50) %.3f  ECE(15 equal-mass) %.3f'%(name,np.mean(p.argmax(1)==yte),nll(p,yte),p.max(1).mean(),ece(p,yte),ece(p,yte,5),ece(p,yte,50),ece(p,yte,15,True)))
print(' argmax unchanged by T:',np.array_equal(zt.argmax(1),(zt/T).argmax(1)))
# ECE of a perfectly calibrated model estimated from n samples (bias of binned ECE)
for n in (100,1000,10000):
    es=[]
    for _ in range(200):
        conf=rng.uniform(0.5,1,n); ok=rng.uniform(size=n)<conf; p=np.c_[conf,1-conf]; yy=np.where(ok,0,1); es.append(ece(p,yy,15))
    print(' perfectly calibrated model, n=%5d samples: estimated ECE(15 bins) = %.3f'%(n,np.mean(es)))
# split conformal coverage
n=100; al=0.1; l=int(np.floor((n+1)*al)); cov=[]
for _ in range(4000):
    s_cal=np.abs(rng.standard_t(5,size=n)); q=np.sort(s_cal)[int(np.ceil((n+1)*(1-al)))-1]; cov.append(np.mean(np.abs(rng.standard_t(5,size=2000))<=q))
cov=np.array(cov); print('split conformal, n_cal=100, alpha=0.1, t5 residuals: mean coverage %.4f (guarantee >= 0.9; exact expectation %.4f); sd %.3f; Beta(n+1-l,l) sd %.3f; 5%% quantile of coverage %.3f'%(cov.mean(),np.ceil((n+1)*(1-al))/(n+1),cov.std(),stats.beta(n+1-l,l).std(),np.quantile(cov,0.05)))
