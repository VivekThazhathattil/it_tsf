import numpy as np
from sklearn.linear_model import Ridge
rng=np.random.default_rng(0)
sig=lambda z:1/(1+np.exp(-z)); g=lambda X:sig(2*np.sin(2*X[:,0])+X[:,1]**2-1.0)
x0=np.array([0.4,0.8]); p0=g(x0[None])[0]; grad=p0*(1-p0)*np.array([4*np.cos(2*x0[0]),2*x0[1]])
print('black box p=sigmoid(2 sin 2x1 + x2^2 - 1) at x0=(0.4,0.8): p=%.3f, true gradient (dp/dx1,dp/dx2)=(%.3f,%.3f)'%(p0,*grad))
def lime(n,s,kw,rng):
    Z=x0+s*rng.normal(size=(n,2)); w=np.exp(-np.sum((Z-x0)**2,1)/kw**2); m=Ridge(alpha=1e-6).fit(Z-x0,g(Z),sample_weight=w); return m.coef_
print('LIME-style local linear surrogate (sampling sd s = kernel width), 100 repetitions each: mean coefficients, sd, and fraction of runs with the wrong sign of coefficient 1 or 2')
for s in (0.05,0.3,1.5):
    for n in (20,200,2000):
        C=np.array([lime(n,s,s,np.random.default_rng(r)) for r in range(100)]); flip=np.mean((np.sign(C)!=np.sign(grad)).any(1))
        print(' width %.2f, n=%4d: coef mean (%.3f, %.3f) sd (%.3f, %.3f)  runs with a wrong sign %.2f'%(s,n,*C.mean(0),*C.std(0),flip))
# global linear fit on the data distribution for comparison
X=rng.normal(size=(20000,2))*1.5; m=Ridge(alpha=1e-6).fit(X,g(X)); print('global linear fit over N(0,1.5^2): coefficients (%.3f, %.3f)'%tuple(m.coef_))
from sklearn.ensemble import RandomForestClassifier
from sklearn.datasets import make_moons
Xm,ym=make_moons(500,noise=0.25,random_state=0); rf=RandomForestClassifier(200,random_state=0).fit(Xm,ym); x0=np.array([0.5,0.25]); 
print('random forest on moons, x0=(0.5,0.25), p(class1)=%.2f'%rf.predict_proba(x0[None])[0,1])
for s in (0.05,0.15,0.5):
    for n in (200,2000):
        C=[]
        for r in range(100):
            rr=np.random.default_rng(r); Z=x0+s*rr.normal(size=(n,2)); w=np.exp(-np.sum((Z-x0)**2,1)/s**2); C.append(Ridge(alpha=1e-6).fit(Z-x0,rf.predict_proba(Z)[:,1],sample_weight=w).coef_)
        C=np.array(C); print(' width %.2f n=%4d: coef mean (%.2f,%.2f) sd (%.2f,%.2f); sign of coef 1 differs from the majority in %.0f%% of runs'%(s,n,*C.mean(0),*C.std(0),100*min(np.mean(C[:,0]>0),np.mean(C[:,0]<0))))
