import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.datasets import make_classification
from sklearn.linear_model import LogisticRegression
from sklearn.svm import SVC
from sklearn.ensemble import RandomForestClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from scipy.stats import loguniform, randint
def data(seed): return make_classification(6000,30,n_informative=8,n_redundant=4,n_clusters_per_class=3,flip_y=0.05,class_sep=0.8,random_state=seed)
res={}
for seed in range(5):
    X,y=data(seed); Xtr,ytr,Xte,yte=X[:300],y[:300],X[300:],y[300:]
    specs={'logistic regression':(make_pipeline(StandardScaler(),LogisticRegression(max_iter=3000)),{'logisticregression__C':loguniform(1e-3,1e3)}),
     'RBF SVM':(make_pipeline(StandardScaler(),SVC()),{'svc__C':loguniform(1e-2,1e3),'svc__gamma':loguniform(1e-4,1)}),
     'random forest':(RandomForestClassifier(200,random_state=0),{'max_depth':randint(2,20),'min_samples_leaf':randint(1,10),'max_features':[0.1,0.3,0.5,1.0]}),
     '5-NN':(make_pipeline(StandardScaler(),KNeighborsClassifier()),{'kneighborsclassifier__n_neighbors':randint(1,40)})}
    for name,(m,sp) in specs.items():
        d=m.fit(Xtr,ytr).score(Xte,yte)
        gs=RandomizedSearchCV(m,sp,n_iter=25,cv=StratifiedKFold(5,shuffle=True,random_state=0),random_state=0).fit(Xtr,ytr); t=gs.score(Xte,yte)
        res.setdefault(name,[]).append((d,t))
print('30-feature synthetic classification, 300 training samples, 5700 test samples, 5 data sets; accuracy default hyperparameters vs after 25-iteration random search with 5-fold CV')
for name,v in res.items():
    v=np.array(v); print(' %-20s default %.3f +- %.3f   tuned %.3f +- %.3f'%(name,*v[:,0].mean(0).repeat(1),v[:,0].std(),v[:,1].mean(),v[:,1].std()))
d=sorted(res,key=lambda k:-np.mean([a for a,b in res[k]])); t=sorted(res,key=lambda k:-np.mean([b for a,b in res[k]])); print(' ranking by default settings:',d); print(' ranking after equal tuning budget:',t)
