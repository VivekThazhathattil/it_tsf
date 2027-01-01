import numpy as np, scipy.linalg as sl
from scipy.special import logsumexp
from scipy.stats import norm
rng=np.random.default_rng(5)
print("== 19.1 NB vs logreg (independent features true)")
from sklearn.naive_bayes import GaussianNB as NB
from sklearn.linear_model import LogisticRegression as LR
d=10;mu=np.zeros(d);mu[:3]=0.6
def data(n):
    y=rng.integers(0,2,n);return rng.normal(size=(n,d))+np.outer(2*y-1,mu),y
for n in (10,20,60,300,3000):
    a=[];b=[]
    for _ in range(60):
        X,y=data(n)
        if len(set(y))<2: continue
        Xt,yt=data(20000);a.append(1-NB().fit(X,y).score(Xt,yt));b.append(1-LR(C=1e4,max_iter=3000).fit(X,y).score(Xt,yt))
    print(n,'NB %.3f  logreg %.3f'%(np.mean(a),np.mean(b)))
print("== 19.7 DDPM Gaussian exact")
T=1000;beta=np.linspace(1e-4,0.02,T);al=1-beta;ab=np.cumprod(al);s2=4.0   # data N(0,s2)
print('alpha_bar_T',ab[-1],'sqrt',np.sqrt(ab[-1]))
# optimal eps predictor: E[eps|x_t] = sqrt(1-ab) x_t/(ab s2+1-ab)
def eps_hat(x,t): return np.sqrt(1-ab[t])*x/(ab[t]*s2+1-ab[t])
N=200000;x=rng.normal(size=N)
for t in range(T-1,-1,-1):
    e=eps_hat(x,t);mean=(x-beta[t]/np.sqrt(1-ab[t])*e)/np.sqrt(al[t])
    sig=np.sqrt(beta[t]);x=mean+(sig*rng.normal(size=N) if t>0 else 0)
print('ancestral sampling var',x.var(),'target',s2)
# DDIM deterministic with S steps
for S in (10,50):
    idx=np.linspace(T-1,0,S).astype(int);x=rng.normal(size=N)
    for i,t in enumerate(idx):
        e=eps_hat(x,t);x0=(x-np.sqrt(1-ab[t])*e)/np.sqrt(ab[t])
        if i+1<len(idx): tp=idx[i+1];x=np.sqrt(ab[tp])*x0+np.sqrt(1-ab[tp])*e
        else: x=x0
    print('DDIM',S,'steps var',x.var())
print("== 19.8 explicit score matching J(theta) Gaussian family p=N(0,1/lam) data N(0,1)")
xs=rng.normal(size=10**6)
for lam in (0.5,1,2):
    s=-lam*xs;J=np.mean(0.5*s**2-lam);Jex=0.5*np.mean((s-(-xs))**2)-0.5*1 ;print('lam',lam,'ISM',J,'ESM-0.5*E[score^2]',Jex)
print("== Langevin on mixture, weights .9/.1 at -4,+4 sigma 1")
w=np.array([.9,.1]);m=np.array([-4,4.])
def score(x,sig): 
    v=1+sig**2;lw=np.log(w)[None,:]-0.5*(x[:,None]-m[None,:])**2/v;r=np.exp(lw-lw.max(1,keepdims=True));r/=r.sum(1,keepdims=True);return (r*(m[None,:]-x[:,None])).sum(1)/v
def run(sigmas,steps,eps0=0.05,N=4000):
    x=rng.normal(size=N)*8;sl_=[]
    for sg in sigmas:
        eps=eps0*(1+sg**2)/(1+sigmas[-1]**2) if len(sigmas)>1 else eps0
        for _ in range(steps): x=x+eps*score(x,sg)+np.sqrt(2*eps)*rng.normal(size=N)
    return np.mean(x>0)
print('plain Langevin (sigma=0) 2000 steps frac in right mode:',run([0.],2000),'target 0.1')
print('annealed (sigma 10->0, 12 levels,200 steps each):',run(list(np.geomspace(10,1e-3,12)),200))
print("== CFG gaussian: p(x|y)=N(mu,s2), p(x)=N(0,tau2)")
mu,s2,tau2=2.,1.,5.
for wg in (0,1,3,7):
    prec=(1+wg)/s2-wg/tau2;mean=((1+wg)*mu/s2)/prec;print('w',wg,'guided mean',mean,'var',1/prec)
print("== FID")
def fid(m1,C1,m2,C2): 
    cs=sl.sqrtm(C1@C2);return np.sum((m1-m2)**2)+np.trace(C1+C2-2*cs.real)
d=64
A=rng.normal(size=(d,d))/np.sqrt(d);C=A@A.T+0.1*np.eye(d);Lc=np.linalg.cholesky(C)
for N in (100,500,2000,10000):
    v=[]
    for _ in range(5):
        X=rng.normal(size=(N,d))@Lc.T;Y=rng.normal(size=(N,d))@Lc.T;v.append(fid(X.mean(0),np.cov(X.T),Y.mean(0),np.cov(Y.T)))
    print('N',N,'FID between two samples of the SAME law, d=64:',np.mean(v))
print('closed form 1-D: N(0,1) vs N(1,4):',1+1+4-2*2,' W2^2 =',(1)**2+(1-2)**2)
print("== precision/recall k-NN")
from sklearn.neighbors import NearestNeighbors
def pr(R,F,k=3):
    def mask(A,B):
        nn=NearestNeighbors(n_neighbors=k+1).fit(A);rad=nn.kneighbors(A)[0][:,-1]
        dist=np.linalg.norm(B[:,None,:]-A[None,:,:],axis=2);return np.mean((dist<=rad[None,:]).any(1))
    return mask(R,F),mask(F,R)  # precision: fake in real manifold; recall: real in fake manifold
c=np.array([[0,0],[6,0],[0,6],[6,6.]]);R=np.concatenate([rng.normal(size=(500,2))*.5+ci for ci in c])
F1=np.concatenate([rng.normal(size=(500,2))*.5+ci for ci in c[:2]]);F2=rng.normal(size=(2000,2))*4+3
F3=R+rng.normal(size=R.shape)*0.0
Rn=R;print('mode drop (2 of 4 modes): precision/recall',pr(Rn,F1[rng.permutation(1000)][:1000]) )
print('broad blurry sample:',pr(Rn,F2[:1000]))
print('independent good sample:',pr(Rn,np.concatenate([rng.normal(size=(250,2))*.5+ci for ci in c])))
print("== collapse")
def chain(n,G,reps=400):
    out=[]
    for _ in range(reps):
        mu,s=0.,1.
        for g in range(G): x=rng.normal(mu,s,n);mu,s=x.mean(),x.std()
        out.append(s)
    return np.array(out)
for n in (20,100):
    for G in (10,50,200): s=chain(n,G);print('n',n,'gen',G,'median sigma',np.median(s),'mean sigma^2',np.mean(s**2))
print("== Good-Turing")
ranks=np.arange(1,200001);p=1/ranks;p/=p.sum();
cnt=rng.multinomial(20000,p);n1=np.sum(cnt==1);seen=cnt>0;print('N=20000 samples Zipf(1): singleton frac N1/N=',n1/20000,' true unseen mass',p[~seen].sum())
print("== CLIP loss")
B=4;I=rng.normal(size=(B,16));Tt=I+rng.normal(size=(B,16))*0.5;I/=np.linalg.norm(I,axis=1,keepdims=True);Tt/=np.linalg.norm(Tt,axis=1,keepdims=True)
S=I@Tt.T
for tau in (1.0,0.1,0.01):
    z=S/tau;l=-np.mean(np.diag(z)-logsumexp(z,axis=1));l2=-np.mean(np.diag(z)-logsumexp(z,axis=0));print('tau',tau,'loss',(l+l2)/2,'chance log B',np.log(B))
print(np.round(S,2))
print("== VQ")
from sklearn.cluster import KMeans
X=rng.normal(size=(5000,2))
for K in (4,16,64,256):
    km=KMeans(K,n_init=1,random_state=0).fit(X);print('K',K,'MSE',km.inertia_/len(X),' bits/vector',np.log2(K))
print("== scaling: 6ND, GPT3-like",6*175e9*300e9, 'Chinchilla-like 70e9 *1.4e12',6*70e9*1.4e12,'D/N',1.4e12/70e9)
