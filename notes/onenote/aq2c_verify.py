import numpy as np, scipy.stats as st, itertools, functools
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(0)
print("== 1 odd kernel")
x=np.zeros(31);x[15]=1
def conv_even(x,k,padl,padr):
    xp=np.pad(x,(padl,padr));return np.array([xp[i:i+k].sum()/k for i in range(len(x))])
def cen(y):return (np.arange(len(y))*y).sum()/y.sum()
y3=conv_even(x,3,1,1);y4=conv_even(x,4,1,2);print(cen(y3),cen(y4))
y=x.copy()
for _ in range(4):y=conv_even(y,4,1,2)
print("4 layers even k=4:",cen(y))
y=x.copy()
for i in range(4):y=conv_even(y,4,1,2) if i%2==0 else conv_even(y,4,2,1)
print("alternating:",cen(y))
print("params 5x5:",25,"two 3x3:",18, "ratio",18/25)
print("== 2 dying relu")
def run(lr,seed=1,H=64,steps=400):
    r=np.random.default_rng(seed);X=r.normal(size=(512,5));Y=np.sin(X[:,:1]*2)+0.1*r.normal(size=(512,1))
    W1=r.normal(size=(5,H))*np.sqrt(2/5);b1=np.zeros(H);W2=r.normal(size=(H,1))/np.sqrt(H);b2=np.zeros(1)
    for t in range(steps):
        Z=X@W1+b1;A=np.maximum(Z,0);P=A@W2+b2;G=2*(P-Y)/len(X)
        gW2=A.T@G;gb2=G.sum(0);dA=G@W2.T;dZ=dA*(Z>0);gW1=X.T@dZ;gb1=dZ.sum(0)
        W1-=lr*gW1;b1-=lr*gb1;W2-=lr*gW2;b2-=lr*gb2
    Z=X@W1+b1;dead=((Z>0).sum(0)==0).mean();loss=((np.maximum(Z,0)@W2+b2-Y)**2).mean();return dead,loss
for lr in [0.01,0.1,1,3,6]:print(lr,[round(v,3) for v in run(lr)])
print("== 3 power")
from scipy.stats import nct,t as tdist
def power(d,n,a=0.05):
    df=2*n-2;nc=d*np.sqrt(n/2);tc=tdist.ppf(1-a/2,df);return 1-nct.cdf(tc,df,nc)+nct.cdf(-tc,df,nc)
for n in [10,20,30,64,100]:print(n,round(power(0.5,n),3))
print("n normal approx d=.5:",2*((1.96+0.8416)/0.5)**2, "d=0.2:",2*((1.96+0.8416)/0.2)**2,"d=0.8",2*((1.96+0.8416)/0.8)**2)
n=next(n for n in range(2,2000) if power(0.5,n)>=0.8);print("exact n",n)
# simulation
n=64;rej=np.mean([st.ttest_ind(rng.normal(0.5,1,n),rng.normal(0,1,n)).pvalue<0.05 for _ in range(4000)]);print("sim power",rej)
print("== 4 viterbi")
tags=['D','N','V'];obs=['the','dog','barks']
pi=np.array([0.8,0.15,0.05])
A=np.array([[0.05,0.90,0.05],[0.10,0.20,0.70],[0.40,0.30,0.30]])
E={'D':{'the':0.6,'dog':0.0,'barks':0.0},'N':{'the':0.0,'dog':0.30,'barks':0.05},'V':{'the':0.0,'dog':0.02,'barks':0.20}}
B=np.array([[E[t][o] for o in obs] for t in tags])
d=pi*B[:,0];print("d0",d);bp=[]
for t in range(1,3):
    s=d[:,None]*A;bp.append(s.argmax(0));d=s.max(0)*B[:,t];print("d",t,d)
print("best",d.max(),[tags[i] for i in (lambda: [d.argmax(),bp[1][d.argmax()],bp[0][bp[1][d.argmax()]]])()][::-1])
# total prob forward
al=pi*B[:,0]
for t in range(1,3):al=(al@A)*B[:,t]
print("forward total",al.sum(),"posterior of best",d.max()/al.sum())
print("== 5 CKY")
rules={'S':[(('NP','VP'),1.0)],'VP':[(('V','NP'),0.6),(('VP','PP'),0.4)],'NP':[(('NP','PP'),0.2),(('N',),0.8)],'PP':[(('P','NP'),1.0)]}
# hand-calc: sentence N V N P N : "she saw stars with telescopes" with lexical probs set 1 for simplicity
pN=0.8;pNP_PP=0.2
# parse A (PP attaches to VP): S->NP VP(0.6? no VP->VP PP 0.4) 
# NP(she)=0.8 ; VP1=V NP(stars)=0.6*0.8 ; PP=1*NP(tel)=0.8 ; VP=0.4*VP1*PP
npp=0.8;vp1=0.6*0.8;pp=0.8;pA=1.0*0.8*(0.4*vp1*pp)
# parse B: NP(stars with telescopes)=0.2*0.8*pp ; VP=0.6*NP
npB=0.2*0.8*pp;pB=1.0*0.8*(0.6*npB)
print(pA,pB,pA/(pA+pB))
print("== 6 lesk")
gl={'bank_fin':"financial institution that accepts deposits and lends money",'bank_riv':"sloping land beside a body of water river"}
ctx="she deposits money at the bank on friday".split();stop={'the','a','at','on','of','that','and','she','beside'}
for k,g in gl.items():print(k,set(g.split())&set(ctx)-stop)
ctx2="the fisherman sat on the bank of the river fishing".split()
for k,g in gl.items():print(k,set(g.split())&set(ctx2)-stop)
print("== 7 NE")
N=200000;p=np.clip(rng.beta(0.4,19.6,N),1e-4,0.5);y=rng.random(N)<p
def ll(y,q):q=np.clip(q,1e-9,1-1e-9);return -np.mean(y*np.log(q)+(1-y)*np.log(1-q))
ctr=y.mean();H=ll(y,np.full(N,ctr));print("ctr",ctr,"bg",H)
for name,q in [("perfect p",p),("p*1.5",np.clip(p*1.5,0,1)),("p*0.5",p*0.5),("const",np.full(N,ctr))]:print(name,round(ll(y,q),5),round(ll(y,q)/H,4))
print("sub-sampling negatives w=0.1 uncorrected NE:", ll(y,np.clip(p/(p+(1-p)*0.1),0,1))/H)
print("== 8 NMF")
R=np.array([[5,4,0,1,0],[4,5,1,0,0],[0,1,5,4,4],[1,0,4,5,5],[5,5,0,0,1],[0,0,5,4,5]],float)
Wm=rng.random((6,2))+.1;Hm=rng.random((2,5))+.1
for _ in range(500):
    Hm*=(Wm.T@R)/(Wm.T@Wm@Hm+1e-12);Wm*=(R@Hm.T)/(Wm@Hm@Hm.T+1e-12)
print(np.round(Wm,2),np.round(Hm,2),"NMF err",np.linalg.norm(R-Wm@Hm))
U,S,Vt=np.linalg.svd(R);Rk=(U[:,:2]*S[:2])@Vt[:2];print("SVD err",np.linalg.norm(R-Rk),"min entry svd",Rk.min(),"nmf",(Wm@Hm).min())
print("U cols",np.round(U[:,:2],2))
print("== 9 GS")
n=12;Hb=1/(np.arange(1,n+1)[:,None]+np.arange(n)[None,:]);
def cgs(A):
    Q=np.zeros_like(A)
    for j in range(A.shape[1]):
        v=A[:,j].copy();v-=Q[:,:j]@(Q[:,:j].T@A[:,j]);Q[:,j]=v/np.linalg.norm(v)
    return Q
def mgs(A):
    Q=A.copy()
    for j in range(A.shape[1]):
        Q[:,j]/=np.linalg.norm(Q[:,j])
        for k in range(j+1,A.shape[1]):Q[:,k]-=Q[:,j]@Q[:,k]*Q[:,j]
    return Q
for nm,Q in [("CGS",cgs(Hb)),("MGS",mgs(Hb)),("Householder",np.linalg.qr(Hb)[0])]:print(nm,np.linalg.norm(Q.T@Q-np.eye(n)))
print("cond",np.linalg.cond(Hb))
print("== 10 similar")
A=np.array([[4,1],[2,3]],float);P=np.array([[1,1],[1,-1]],float);Bm=np.linalg.inv(P)@A@P;print(Bm,np.linalg.eigvals(A),np.linalg.eigvals(Bm),np.trace(A),np.trace(Bm),np.linalg.det(A),np.linalg.det(Bm))
w,V=np.linalg.eig(A);print(V,np.linalg.cond(V));print(np.round(np.linalg.inv(V)@A@V,6))
print("== 11 delivery")
mu,s=np.log(30),0.5;y=rng.lognormal(mu,s,400000)
print("mean",y.mean(),"theory",np.exp(mu+s*s/2),"median",np.median(y),"q90",np.quantile(y,0.9))
f=lambda c:np.mean(np.abs(c-y)/y);r=minimize_scalar(f,bounds=(5,80),method='bounded');print("MAPE-opt",r.x,"theory exp(mu-s^2)",np.exp(mu-s*s))
for c in [np.exp(mu-s*s),np.median(y),y.mean(),np.quantile(y,.9)]:print(round(c,2),"MAE",round(np.mean(np.abs(c-y)),2),"MSE",round(np.mean((c-y)**2),1),"late frac",round(np.mean(y>c),3))
print("== 12 position bias")
ex=np.array([1,0.6,0.4,0.3,0.25]);rel=np.array([0.3,0.3,0.3,0.3,0.3]);ctr=ex*rel;print(ctr)
Nimp=100000;pos=rng.integers(0,5,Nimp);rel_i=rng.choice([0.1,0.3],size=Nimp);cl=rng.random(Nimp)<ex[pos]*rel_i
for k in range(5):print(k,cl[pos==k].mean(), (cl[pos==k]/ex[k]).mean())
print("== 13 kmeans")
def kpp(X,k,r):
    C=[X[r.integers(len(X))]]
    for _ in range(k-1):
        d=np.min(((X[:,None]-np.array(C)[None])**2).sum(-1),1);C.append(X[r.choice(len(X),p=d/d.sum())])
    return np.array(C)
def lloyd(X,C):
    for _ in range(50):
        a=((X[:,None]-C[None])**2).sum(-1).argmin(1);C=np.array([X[a==j].mean(0) if (a==j).any() else C[j] for j in range(len(C))])
    return ((X-C[a])**2).sum()
cen_=np.array([[0,0],[6,0],[0,6],[6,6],[3,3*1.7]]);X=np.vstack([c+rng.normal(size=(100,2))*0.5 for c in cen_])
cr=np.random.default_rng(5);cs=[];cp=[]
for _ in range(300):
    cs.append(lloyd(X,X[cr.choice(len(X),5,replace=False)]));cp.append(lloyd(X,kpp(X,5,cr)))
cs=np.array(cs);cp=np.array(cp);best=min(cs.min(),cp.min());print("best",best,"rand ok",np.mean(cs<best*1.05),"pp ok",np.mean(cp<best*1.05),"mean",cs.mean(),cp.mean())
print("== 14 decorators")
def timed(f):
    @functools.wraps(f)
    def w(*a,**k):w.calls+=1;return f(*a,**k)
    w.calls=0;return w
@timed
def g(x):
    "doc";return x*2
g(1);g(2);print(g.calls,g.__name__,g.__doc__)
fs=[lambda:i for i in range(3)];print([f() for f in fs]);fs=[lambda i=i:i for i in range(3)];print([f() for f in fs])
@functools.lru_cache(None)
def fib(n):return n if n<2 else fib(n-1)+fib(n-2)
print(fib(80),fib.cache_info())
def noname(f):
    def w(*a):return f(*a)
    return w
@noname
def h():"d"
print(h.__name__,h.__doc__)
