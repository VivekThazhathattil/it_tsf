import numpy as np, timeit, time
from scratch import *
from sklearn.linear_model import LinearRegression, LogisticRegression
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.tree import DecisionTreeClassifier
from sklearn.datasets import make_blobs, make_moons, load_iris, make_classification
rng=np.random.default_rng(0)
X=rng.standard_normal((500,5)); beta=np.array([1,-2,0.5,0,3.]); y=X@beta+2+0.3*rng.standard_normal(500)
Xa=np.c_[np.ones(500),X]
sk=LinearRegression().fit(X,y); print('sk',sk.intercept_,sk.coef_)
for m in ('qr','normal','svd'): print(m,np.abs(ols(Xa,y,m)-np.r_[sk.intercept_,sk.coef_]).max())
# ill-conditioned: columns nearly collinear
Z=rng.standard_normal((200,2)); Xc=np.c_[np.ones(200),Z[:,0],Z[:,0]+1e-7*Z[:,1]]; yc=Xc@np.array([1,1,1.])
for m in ('qr','normal','svd'):
    try: b=ols(Xc,yc,m); print(m,'cond',np.linalg.cond(Xc),'err',np.abs(b-1).max())
    except Exception as e: print(m,'fail',e)
print('cond X',np.linalg.cond(Xc),'cond XtX',np.linalg.cond(Xc.T@Xc))
# logistic
Xl,yl=make_classification(500,4,n_informative=4,n_redundant=0,random_state=1); Xla=np.c_[np.ones(500),Xl]
w,k=logreg_newton(Xla,yl); s=LogisticRegression(C=1e10,tol=1e-12,max_iter=1000).fit(Xl,yl)
print('newton iters',k,np.abs(w-np.r_[s.intercept_,s.coef_[0]]).max())
for lr,it in ((0.1,200),(0.5,1000),(0.5,10000)):
    wg=logreg_gd(Xla,yl,lr,it); print('gd',lr,it,np.abs(wg-w).max(), logloss(wg,Xla,yl)-logloss(w,Xla,yl))
# separable
Xs=np.r_[rng.normal(-3,.5,(50,1)),rng.normal(3,.5,(50,1))]; ys=np.r_[np.zeros(50),np.ones(50)]; Xsa=np.c_[np.ones(100),Xs]
for it in (10,100,1000,10000): print('separable gd iters',it,np.linalg.norm(logreg_gd(Xsa,ys,0.5,it)))
try: print(logreg_newton(Xsa,ys,iters=30))
except Exception as e: print('newton sep',type(e).__name__)
w2,k2=logreg_newton(Xsa,ys,lam=1.0); print('ridge newton',w2,k2)
# gradient check logistic
w0=rng.standard_normal(5); g=Xla.T@(sigmoid(Xla@w0)-yl)/500; eps=1e-6
gn=np.array([(logloss(w0+eps*e,Xla,yl)-logloss(w0-eps*e,Xla,yl))/(2*eps) for e in np.eye(5)]); print('gradcheck',np.abs(g-gn).max()/np.abs(g).max())
print('naive overflow', np.exp(800.0) if False else 'skip', sigmoid(np.array([-800.,800.])))
# kmeans
Xb,_=make_blobs(2000,centers=5,cluster_std=1.2,random_state=3)
res=[kmeans(Xb,5,np.random.default_rng(s),'++')[2] for s in range(20)]; res_r=[kmeans(Xb,5,np.random.default_rng(s),'rand')[2] for s in range(20)]
skr=[KMeans(5,init='random',n_init=1,random_state=s).fit(Xb).inertia_ for s in range(20)]
print('mine ++ min/max/mean',min(res),max(res),np.mean(res)); print('mine rand',min(res_r),max(res_r),np.mean(res_r)); print('sk rand',min(skr),max(skr))
print('sk best n_init10',KMeans(5,n_init=10,random_state=0).fit(Xb).inertia_)
C,lab,inn,it=kmeans(Xb,5,np.random.default_rng(0)); print('iters',it)
# monotone inertia
# empty cluster demo: k=3 with duplicated init
# PCA
Xp=load_iris().data; comp,ev,sc=pca(Xp,2); p=PCA(2).fit(Xp); print('pca ev',ev[:2],p.explained_variance_, 'comp align',np.abs(np.abs(comp)-np.abs(p.components_)).max(), 'eigh',np.linalg.eigvalsh(np.cov(Xp.T))[::-1][:2])
print('sign mine',comp[0],'sk',p.components_[0])
# MLP gradcheck
Xm,ym=make_moons(100,noise=0.2,random_state=0); m=MLP([2,8,8,2],np.random.default_rng(0)); gW,gb=m.grads(Xm,ym)
def num(m,X,y,arr,idx,eps):
    old=arr[idx]; arr[idx]=old+eps; lp=m.loss(X,y); arr[idx]=old-eps; lm=m.loss(X,y); arr[idx]=old; return (lp-lm)/(2*eps)
for eps in (1e-1,1e-3,1e-5,1e-7,1e-9,1e-11):
    mx=0
    for i in range(len(m.W)):
        for idx in [(0,0),(1,2)]:
            if idx[0]<m.W[i].shape[0] and idx[1]<m.W[i].shape[1]:
                a=gW[i][idx]; n=num(m,Xm,ym,m.W[i],idx,eps); mx=max(mx,abs(a-n)/(abs(a)+abs(n)+1e-12))
    print('eps',eps,'rel err',mx)
# train
m=MLP([2,16,2],np.random.default_rng(1)); 
for ep in range(2000):
    gW,gb=m.grads(Xm,ym)
    for i in range(len(m.W)): m.W[i]-=0.5*gW[i]; m.b[i]-=0.5*gb[i]
print('mlp loss',m.loss(Xm,ym),'acc',(m.forward(Xm).argmax(1)==ym).mean())
# tree
Xt,yt=make_moons(300,noise=0.25,random_state=2)
for d in (1,2,3,5,8):
    t=Tree(d).fit(Xt,yt); s=DecisionTreeClassifier(max_depth=d,random_state=0).fit(Xt,yt)
    print(d,'agree',(t.predict(Xt)==s.predict(Xt)).mean(),'acc',(t.predict(Xt)==yt).mean(), s.score(Xt,yt))
Xi,yi=load_iris(return_X_y=True); t=Tree(3).fit(Xi,yi); s=DecisionTreeClassifier(max_depth=3,random_state=0).fit(Xi,yi); print('iris agree',(t.predict(Xi)==s.predict(Xi)).mean(),'root',t.t[1],t.t[2],s.tree_.feature[0],s.tree_.threshold[0])
# naive vs cumulative split search
x=rng.standard_normal(1500); yy=(x+0.5*rng.standard_normal(1500)>0).astype(int)
def naive(x,y):
    best=np.inf
    for thr in np.sort(x)[:-1]:
        l=y[x<=thr]; r=y[x>thr]; g=lambda v:1-((np.bincount(v,minlength=2)/len(v))**2).sum()
        best=min(best,(len(l)*g(l)+len(r)*g(r))/len(y))
    return best
for n in (500,1000,2000,4000):
    x=rng.standard_normal(n); yy=(x+0.5*rng.standard_normal(n)>0).astype(int)
    t0=time.perf_counter(); a=naive(x,yy); t1=time.perf_counter(); b=best_split(x,yy,2)[0]; t2=time.perf_counter(); print(n,'naive',t1-t0,'cum',t2-t1,abs(a-b))
