import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.linear_model import LinearRegression
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
rng=np.random.default_rng(0)
Nu=lambda Re,Pr:0.023*Re**0.8*Pr**0.4
def data(n,lo,hi):
    Re=10**rng.uniform(np.log10(lo),np.log10(hi),n); Pr=10**rng.uniform(np.log10(0.7),np.log10(7),n); return Re,Pr,Nu(Re,Pr)*np.exp(0.03*rng.normal(size=n))
Re,Pr,y=data(2000,1e4,1e5)
raw=lambda Re,Pr:np.c_[Re,Pr]; lg=lambda Re,Pr:np.c_[np.log(Re),np.log(Pr)]
models={'random forest, raw (Re,Pr) -> Nu':(raw,lambda:RandomForestRegressor(200,random_state=0),False),
 'gradient boosting, raw -> Nu':(raw,lambda:GradientBoostingRegressor(random_state=0),False),
 'MLP 2x32 tanh, standardised raw -> Nu':(raw,lambda:make_pipeline(StandardScaler(),MLPRegressor((32,32),activation='tanh',max_iter=3000,random_state=0)),False),
 'MLP 2x32 tanh, (ln Re, ln Pr) -> ln Nu':(lg,lambda:make_pipeline(StandardScaler(),MLPRegressor((32,32),activation='tanh',max_iter=3000,random_state=0)),True),
 'linear regression, (ln Re, ln Pr) -> ln Nu':(lg,lambda:LinearRegression(),True)}
bands=[(1e4,1e5),(1e5,3e5),(3e5,1e6)]
print('Nu=0.023 Re^0.8 Pr^0.4 with 3% noise; trained on 1e4<=Re<=1e5, 0.7<=Pr<=7; mean |relative error| on test bands')
for name,(fe,mk,logy) in models.items():
    m=mk(); m.fit(fe(Re,Pr),np.log(y) if logy else y); row=[]
    for lo,hi in bands:
        r2,p2,y2=data(1000,lo,hi); p=m.predict(fe(r2,p2)); p=np.exp(p) if logy else p; row.append(np.mean(np.abs(p/Nu(r2,p2)-1)))
    print(' %-45s '%name+'  '.join('Re %.0e-%.0e: %.3f'%(lo,hi,e) for (lo,hi),e in zip(bands,row)))
m=LinearRegression().fit(lg(Re,Pr),np.log(y)); print('fitted exponents of Re, Pr:',np.round(m.coef_,3))
# regime change: laminar developed pipe flow Nu=3.66 for Re<2300 (constant wall temperature)
for R in (500,1500,5000):
    print('Re=%d: log-linear model predicts Nu=%.1f; laminar fully developed value (textbook) 3.66'%(R,np.exp(m.predict(lg(np.array([R]),np.array([1.0])))[0])))
# leave-one-decade-out CV vs random CV
from sklearn.model_selection import KFold, cross_val_predict
Xf=lg(Re,Pr); ly=np.log(y); dec=np.floor(np.log10(Re)).astype(int)
for name,mk in (('random forest',lambda:RandomForestRegressor(100,random_state=0)),('linear (log)',lambda:LinearRegression())):
    p=cross_val_predict(mk(),Xf,ly,cv=KFold(5,shuffle=True,random_state=0)); 
    pe=np.zeros_like(ly)
    for lo in (np.log(1e4),np.log(5e4)):
        pass
    # hold out the upper third in ln Re
    cut=np.quantile(Xf[:,0],0.67); tr=Xf[:,0]<=cut; mm=mk().fit(Xf[tr],ly[tr]); pt=mm.predict(Xf[~tr])
    print(' %-14s random 5-fold CV rmse(ln Nu) %.3f ; train on lower 2/3 of ln Re, test on upper third: %.3f'%(name,np.sqrt(np.mean((p-ly)**2)),np.sqrt(np.mean((pt-ly[~tr])**2))))
