import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.linear_model import LogisticRegression
from scipy.optimize import minimize
rng=np.random.default_rng(0); n=1500
inc=rng.normal(50,15,n); dr=np.clip(rng.normal(0.35,0.12,n),0,1); age=rng.uniform(20,65,n)
z=0.12*(inc-50)-9*(dr-0.35)+0.03*(age-40)+rng.logistic(size=n)*0.6; y=(z>0).astype(int); X=np.c_[inc,dr,age]
names=['income (k)','debt ratio','age']; clf=LogisticRegression(C=100,max_iter=2000).fit(X,y); w=clf.coef_[0]; b=clf.intercept_[0]
x=np.array([38.,0.45,30.]); s=x@w+b; print('applicant x=%s: logit %.2f, P(approve)=%.2f'%(x,s,1/(1+np.exp(-s))))
print('weights',np.round(w,3))
target=0.5+1e-3; m=np.log(target/(1-target))
xc=x+(m-s)/(w@w)*w; print('closed-form minimal L2 counterfactual (to p=0.5): Delta =',np.round(xc-x,3),' L2 distance %.3f'%np.linalg.norm(xc-x))
# numerical Wachter objective with large lambda
obj=lambda xp,lam:lam*(1/(1+np.exp(-(xp@w+b)))-target)**2+np.sum((xp-x)**2)
r=minimize(lambda xp:obj(xp,1e4),x,method='BFGS'); print('numerical (lambda=1e4):',np.round(r.x-x,3),' p=%.3f'%(1/(1+np.exp(-(r.x@w+b)))))
# the "minimal" change depends on the scaling: measure distance in units of feature standard deviation
sd=X.std(0); ws=w*sd; Delta_s=(m-s)/(ws@ws)*ws; print('minimal change in standardised units -> in original units:',np.round(Delta_s*sd,3),' (different from above)')
# immutable age: only income and debt ratio may move
wm=w.copy(); wm[2]=0; Dm=(m-s)/(wm@wm)*wm; print('age immutable: Delta =',np.round(Dm,3))
# single-feature changes needed
for j in range(3): print(' change only %s by %+.3f (L1 cost, in sd units %.2f)'%(names[j],(m-s)/w[j],abs((m-s)/w[j])/sd[j]))
# validity under retraining: bootstrap retrain 200 models, how many still approve xc (counterfactual of the original model at p=0.5+)
valid=[];valid2=[]
xc2=x+(np.log(0.7/0.3)-s)/(w@w)*w   # target 0.7 margin
for r_ in range(200):
    i=rng.integers(0,n,n); c=LogisticRegression(C=100,max_iter=2000).fit(X[i],y[i]); valid.append(c.predict(xc[None])[0]==1); valid2.append(c.predict(xc2[None])[0]==1)
print('counterfactual at the boundary (p=0.5): still approved by %.0f%% of 200 bootstrap-retrained models; with margin p=0.7: %.0f%% (cost %.3f vs %.3f)'%(100*np.mean(valid),100*np.mean(valid2),np.linalg.norm(xc2-x),np.linalg.norm(xc-x)))
