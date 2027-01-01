import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.inspection import permutation_importance, partial_dependence
from sklearn.model_selection import train_test_split
rng=np.random.default_rng(0); n=2000
z=rng.normal(size=n); x1=z+0.15*rng.normal(size=n); x2=z+0.15*rng.normal(size=n); x3=rng.normal(size=n); x4=rng.normal(size=n)
y=x1+x2+0.3*rng.normal(size=n); X=np.c_[x1,x2,x3,x4]; print('corr(x1,x2)=%.3f'%np.corrcoef(x1,x2)[0,1])
Xa,Xb,ya,yb=train_test_split(X,y,test_size=0.5,random_state=0); rf=RandomForestRegressor(200,min_samples_leaf=1,random_state=0).fit(Xa,ya)
print('y=x1+x2+noise; x3,x4 irrelevant; RF test R2 %.3f'%rf.score(Xb,yb))
pt=permutation_importance(rf,Xb,yb,n_repeats=20,random_state=0).importances_mean; ptr=permutation_importance(rf,Xa,ya,n_repeats=20,random_state=0).importances_mean
print(' permutation importance (R2 drop), test set :',np.round(pt,3)); print(' permutation importance, TRAIN set        :',np.round(ptr,3)); print(' impurity importance (MDI)               :',np.round(rf.feature_importances_,3))
# drop-column
dc=[]
for j in range(4):
    m=[i for i in range(4) if i!=j]; r=RandomForestRegressor(200,random_state=0).fit(Xa[:,m],ya); dc.append(rf.score(Xb,yb)-r.score(Xb[:,m],yb))
print(' drop-column importance (refit)           :',np.round(dc,3))
# conditional-style: permute x1 within bins of x2
def cond_perm(j,k,bins=20):
    Xp=Xb.copy(); q=np.quantile(Xb[:,k],np.linspace(0,1,bins+1)); b=np.clip(np.digitize(Xb[:,k],q[1:-1]),0,bins-1)
    for t in range(bins):
        m=np.where(b==t)[0]; Xp[m,j]=Xb[rng.permutation(m),j]
    return rf.score(Xb,yb)-rf.score(Xp,yb)
print(' conditional permutation of x1 given x2 bins:  %.3f ; of x2 given x1: %.3f'%(cond_perm(0,1),cond_perm(1,0)))
# PDP/ICE: y = x1*x2
n=3000; u=rng.uniform(-1,1,size=(n,2)); y=u[:,0]*u[:,1]+0.05*rng.normal(size=n); gb=GradientBoostingRegressor(n_estimators=300,max_depth=3,random_state=0).fit(u,y)
pd=partial_dependence(gb,u[:500],[0],kind='both',grid_resolution=21); ice=pd['individual'][0]; pdp=pd['average'][0]; grid=pd['grid_values'][0]
print('y=x1*x2: PDP of x1 ranges %.3f..%.3f (amplitude of curve %.3f) while ICE curves have slopes in [%.2f,%.2f]; std of ICE slope across instances %.2f'%(pdp.min(),pdp.max(),np.ptp(pdp),(ice[:,-1]-ice[:,0]).min()/2,(ice[:,-1]-ice[:,0]).max()/2,((ice[:,-1]-ice[:,0])/2).std()))
# centered ICE spread; H-statistic-like fraction of variance of ICE not explained by PDP
res=ice-pdp[None,:]; print(' fraction of ICE variance not captured by the PDP: %.2f'%(res.var()/ice.var()))
# correlated features: x2 = x1 + small noise, y = x1 + x2 ; PDP of x1 evaluates (x1, x2) pairs off the data manifold
z=rng.normal(size=4000); a=z; b=z+0.1*rng.normal(size=4000); y=np.sin(a)+np.sin(b)*0+ (np.abs(a-b)>0.5)*3.0*np.sign(a-b)  # response to an implausible gap
Xc=np.c_[a,b]; gb2=GradientBoostingRegressor(n_estimators=200,max_depth=3,random_state=0).fit(Xc,y+0.05*rng.normal(size=4000))
pd2=partial_dependence(gb2,Xc[:1000],[0],grid_resolution=15); print('correlated pair (gap |x1-x2|>0.5 never occurs in the data): PDP of x1 range %.2f..%.2f whereas the data-supported response (gap ~0) is sin(x1): range %.2f..%.2f'%(pd2['average'][0].min(),pd2['average'][0].max(),np.sin(-2),np.sin(2)))
