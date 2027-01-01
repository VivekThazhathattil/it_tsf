import numpy as np, warnings; warnings.filterwarnings('ignore')
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.model_selection import KFold, train_test_split
rng=np.random.default_rng(0); d=10; mu=np.ones(d)*0.25
def gen(n): y=rng.integers(0,2,n); X=rng.normal(size=(n,d))+np.outer(2*y-1,mu); return X,y
nrep=400; rej={'uncorrected t, 5x repeated 10-fold (50 differences)':0,'corrected t, 5x repeated 10-fold':0,'McNemar exact (50% holdout)':0,'uncorrelated paired t, 10-fold CV':0,'Nadeau-Bengio corrected t, 10-fold CV':0}; accdiff=[]
for r in range(nrep):
    X,y=gen(200)
    Xa,Xb,ya,yb=train_test_split(X,y,test_size=0.5,random_state=r)
    a=LogisticRegression().fit(Xa[:,:5],ya).predict(Xb[:,:5])==yb; b=LogisticRegression().fit(Xa[:,5:],ya).predict(Xb[:,5:])==yb
    n01=np.sum(a&~b); n10=np.sum(~a&b)
    if n01+n10>0 and stats.binomtest(int(min(n01,n10)),int(n01+n10),0.5).pvalue<0.05: rej['McNemar exact (50% holdout)']+=1
    diffs=[]
    for tr,te in KFold(10,shuffle=True,random_state=r).split(X):
        pa=LogisticRegression().fit(X[tr][:,:5],y[tr]).predict(X[te][:,:5])==y[te]; pb=LogisticRegression().fit(X[tr][:,5:],y[tr]).predict(X[te][:,5:])==y[te]; diffs.append(pa.mean()-pb.mean())
    dd=[]
    for rr in range(5):
        for tr,te in KFold(10,shuffle=True,random_state=1000*r+rr).split(X):
            pa=LogisticRegression().fit(X[tr][:,:5],y[tr]).predict(X[te][:,:5])==y[te]; pb=LogisticRegression().fit(X[tr][:,5:],y[tr]).predict(X[te][:,5:])==y[te]; dd.append(pa.mean()-pb.mean())
    dd=np.array(dd); kk=len(dd); v2=dd.var(ddof=1)
    if v2>0:
        if abs(dd.mean()/np.sqrt(v2/kk))>stats.t.ppf(0.975,kk-1): rej['uncorrected t, 5x repeated 10-fold (50 differences)']+=1
        if abs(dd.mean()/np.sqrt((1/kk+1/9)*v2))>stats.t.ppf(0.975,kk-1): rej['corrected t, 5x repeated 10-fold']+=1
    diffs=np.array(diffs); k=10; m=diffs.mean(); v=diffs.var(ddof=1); accdiff.append(m)
    if v>0:
        t=m/np.sqrt(v/k); tc=m/np.sqrt((1/k+1/9)*v)
        if abs(t)>stats.t.ppf(0.975,k-1): rej['uncorrelated paired t, 10-fold CV']+=1
        if abs(tc)>stats.t.ppf(0.975,k-1): rej['Nadeau-Bengio corrected t, 10-fold CV']+=1
print('Two logistic regressions on disjoint, exchangeable feature halves (exactly equal true accuracy), n=200; nominal 5%% level, %d datasets; mean CV accuracy difference %.4f'%(nrep,np.mean(accdiff)))
for k_,v_ in rej.items(): print(' %-40s rejection rate %.3f'%(k_,v_/nrep))
