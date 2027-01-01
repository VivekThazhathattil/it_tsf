import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.datasets import make_moons
from sklearn.tree import DecisionTreeClassifier
from sklearn.neighbors import KNeighborsClassifier
rng=np.random.default_rng(0)
# test points with known Bayes-optimal label: moons with noise 0.3 -> approximate optimal label by 1000-NN on a huge sample
Xh,yh=make_moons(40000,noise=0.3,random_state=123); opt=KNeighborsClassifier(300).fit(Xh,yh)
Xt,yt=make_moons(3000,noise=0.3,random_state=7); popt=opt.predict_proba(Xt)[:,1]; yopt=(popt>0.5).astype(int); noise=np.mean(np.minimum(popt,1-popt))
models={'stump (depth 1)':lambda:DecisionTreeClassifier(max_depth=1),'tree depth 6':lambda:DecisionTreeClassifier(max_depth=6),'1-NN':lambda:KNeighborsClassifier(1),'25-NN':lambda:KNeighborsClassifier(25)}
R=200; print('moons, noise 0.3, n_train=100, %d training sets; Bayes error (noise) %.3f'%(R,noise))
for name,mk in models.items():
    P=np.zeros((R,len(Xt)),int)
    for r in range(R):
        Xa,ya=make_moons(100,noise=0.3,random_state=1000+r); P[r]=mk().fit(Xa,ya).predict(Xt)
    main=(P.mean(0)>0.5).astype(int); B=(main!=yopt); V=np.mean(P!=main,axis=0)
    err=np.mean(P!=yt[None,:]); 
    # expected error against Bayes-optimal labels (excl. irreducible noise): 
    e_opt=np.mean(P!=yopt[None,:]); Vu=np.mean(V[~B]); Vb=np.mean(V[B]); 
    print(' %-15s error vs optimal labels %.3f = bias %.3f + var on unbiased pts %.3f - var on biased pts %.3f  (check %.3f); total variance %.3f; test error on noisy labels %.3f'%(name,e_opt,B.mean(),(V*(~B)).mean(),(V*B).mean(),B.mean()+(V*(~B)).mean()-(V*B).mean(),V.mean(),err))
