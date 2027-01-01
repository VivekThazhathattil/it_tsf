import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, numpy as np, matplotlib.pyplot as plt, warnings; warnings.filterwarnings('ignore')
from sklearn.tree import DecisionTreeRegressor
from sklearn.ensemble import BaggingRegressor, GradientBoostingRegressor
xt=np.linspace(0,1,100)[:,None];ft=np.sin(2*np.pi*xt[:,0]);sig=0.3
def sim(make,R=100,n=100):
    P=[]
    for r in range(R):
        rs=np.random.default_rng(r);xs=rs.random((n,1));ys=np.sin(2*np.pi*xs[:,0])+sig*rs.normal(size=n);P.append(make().fit(xs,ys).predict(xt))
    P=np.array(P);return np.mean((P.mean(0)-ft)**2),np.mean(P.var(0))
models=[('stump',lambda:DecisionTreeRegressor(max_depth=1)),('deep tree',lambda:DecisionTreeRegressor()),('bagged\ndeep',lambda:BaggingRegressor(DecisionTreeRegressor(),n_estimators=50,random_state=0)),('bagged\nstump',lambda:BaggingRegressor(DecisionTreeRegressor(max_depth=1),n_estimators=50,random_state=0)),('boosted\nstumps',lambda:GradientBoostingRegressor(max_depth=1,n_estimators=400,learning_rate=0.1,random_state=0)),('boosted\ndepth 3',lambda:GradientBoostingRegressor(max_depth=3,n_estimators=400,learning_rate=0.1,random_state=0))]
res=[sim(m,R=60 if 'agg' in n else 100) for n,m in models]
fig,ax=plt.subplots(figsize=(5.6,3.1));i=np.arange(len(models))
ax.bar(i,[r[0] for r in res],0.6,color='b',label='bias$^2$');ax.bar(i,[r[1] for r in res],0.6,bottom=[r[0] for r in res],color='r',label='variance')
ax.set_xticks(i);ax.set_xticklabels([m[0] for m in models],fontsize=8);ax.set_ylabel('error above noise floor $\\sigma^2$');ax.legend()
fig.tight_layout();fs.save(fig,'ch33_ml_ensemble',params={'sigma':sig,'n':100})
