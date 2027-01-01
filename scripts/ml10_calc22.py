import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import KFold, GroupKFold, StratifiedKFold, cross_val_score, GridSearchCV
from sklearn.svm import SVC
from sklearn.neighbors import KNeighborsClassifier
rng=np.random.default_rng(0)
# grouped: 40 cases x 25 snapshots; features = 10-dim case "fingerprint" + noise; case label random (no real dependence)
G=40; m=25; fp=rng.normal(size=(G,10)); lab=rng.integers(0,2,G)
X=np.repeat(fp,m,0)+0.3*rng.normal(size=(G*m,10)); y=np.repeat(lab,m); g=np.repeat(np.arange(G),m)
rf=lambda:RandomForestClassifier(100,random_state=0)
print('grouped data, labels independent of everything (chance = 0.5, %d groups x %d snapshots)'%(G,m))
print(' shuffled 5-fold accuracy %.3f ; GroupKFold(5) accuracy %.3f'%(cross_val_score(rf(),X,y,cv=KFold(5,shuffle=True,random_state=0)).mean(),cross_val_score(rf(),X,y,cv=GroupKFold(5),groups=g).mean()))
# stratification: n=200, 3% positives, 5 folds
cnt0=0;sd_plain=[];sd_str=[]
for s in range(500):
    yy=np.zeros(200,int); yy[rng.choice(200,6,replace=False)]=1
    pl=[yy[te].sum() for _,te in KFold(5,shuffle=True,random_state=s).split(yy)]; st=[yy[te].sum() for _,te in StratifiedKFold(5,shuffle=True,random_state=s).split(yy,yy)]
    cnt0+=sum(p==0 for p in pl); sd_plain.append(np.std(pl)); sd_str.append(np.std(st))
print('stratification: 6 positives among 200, 5 folds: plain folds with no positive %.1f%% (of all folds); sd of positives per fold plain %.2f vs stratified %.2f'%(100*cnt0/2500,np.mean(sd_plain),np.mean(sd_str)))
# nested CV on pure noise: n=50, 20 features, SVM grid 6x6
grid={'C':10.**np.arange(-2,4),'gamma':10.**np.arange(-4,2)}
non=[];nest=[]
for r in range(60):
    Xn=rng.normal(size=(50,20)); yn=rng.integers(0,2,50)
    gs=GridSearchCV(SVC(),grid,cv=StratifiedKFold(5,shuffle=True,random_state=r)).fit(Xn,yn); non.append(gs.best_score_)
    nest.append(cross_val_score(GridSearchCV(SVC(),grid,cv=StratifiedKFold(5,shuffle=True,random_state=r)),Xn,yn,cv=StratifiedKFold(5,shuffle=True,random_state=100+r)).mean())
print('pure-noise labels, n=50, SVM grid of 36 settings: non-nested "best CV accuracy" %.3f +- %.3f ; nested CV accuracy %.3f +- %.3f (truth 0.5)'%(np.mean(non),np.std(non),np.mean(nest),np.std(nest)))
