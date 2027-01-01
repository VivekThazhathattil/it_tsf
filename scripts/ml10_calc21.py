import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import KFold, cross_val_score, LeaveOneOut
rng=np.random.default_rng(0)
print('(a) holdout accuracy standard error sqrt(p(1-p)/n), p=0.8:',{n:round(float(np.sqrt(.8*.2/n)),3) for n in (20,50,100,500,2000)})
# (b) winner's curse: M candidate models that are really coin flips, validation set of n_val
for M in (1,10,100,1000):
    best=[];test=[]
    for _ in range(2000):
        v=rng.binomial(100,0.5,size=M)/100; best.append(v.max()); test.append(rng.binomial(100,0.5)/100)
    print(' M=%4d guessers, n_val=100: selected validation accuracy mean %.3f ; its fresh-test accuracy %.3f'%(M,np.mean(best),np.mean(test)))
# (c) K-fold bias and variance of the error estimate, logistic regression, n=60, d=20 weak signal
d=20; beta=np.r_[np.ones(5)*0.8,np.zeros(d-5)]
def gen(n): X=rng.normal(size=(n,d)); y=(rng.uniform(size=n)<1/(1+np.exp(-X@beta))).astype(int); return X,y
Xbig,ybig=gen(40000)
res={K:[] for K in (2,5,10,'LOO')}; true=[]
for rep in range(150):
    X,y=gen(60); clf=LogisticRegression(C=1.0,max_iter=300); m=clf.fit(X,y); true.append(1-m.score(Xbig,ybig))
    for K in res:
        cv=LeaveOneOut() if K=='LOO' else KFold(K,shuffle=True,random_state=rep)
        res[K].append(1-cross_val_score(LogisticRegression(C=1.0,max_iter=300),X,y,cv=cv).mean())
true=np.array(true); print(' true error of the model trained on n=60: mean %.3f (sd over datasets %.3f)'%(true.mean(),true.std()))
for K,v in res.items():
    v=np.array(v); print('  K=%-4s mean estimate %.3f  bias %+.3f  sd of estimate %.3f  rmse vs the true error of that fit %.3f'%(K,v.mean(),v.mean()-true.mean(),v.std(),np.sqrt(np.mean((v-true)**2))))
