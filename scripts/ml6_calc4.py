import numpy as np, scipy.linalg as sl
from scipy.special import logsumexp
rng=np.random.default_rng(4)
print("== 19.1 LDA vs logistic regression")
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.linear_model import LogisticRegression as LR
def data(n,d,shape):
    y=rng.integers(0,2,n);mu=np.zeros(d);mu[:3]=0.6
    if shape=='gauss': X=rng.normal(size=(n,d))+np.outer(2*y-1,mu)
    else: # heavy tails / mislabeled-like: student t3 noise plus 5% outliers far
        X=rng.standard_t(2,size=(n,d))*0.7+np.outer(2*y-1,mu)
    return X,y
for shape in ('gauss','t2'):
    for n in (20,60,300,3000):
        e1=[];e2=[]
        for rep in range(40):
            X,y=data(n,10,shape);Xt,yt=data(20000,10,shape)
            if len(set(y))<2: continue
            e1.append(1-LDA().fit(X,y).score(Xt,yt));e2.append(1-LR(C=1e4,max_iter=2000).fit(X,y).score(Xt,yt))
        print(shape,n,'LDA err %.3f  logreg err %.3f'%(np.mean(e1),np.mean(e2)))
print("== 19.2 bpd")
sg=np.array([1/256,2/256,10/256,40/256]);
for s in sg:
    # data uniform over 256 levels; model N(0.5,s); dequantised bpd ~ E[-log2 density]/..; discrete prob mass = density*1/256
    x=(np.arange(256)+0.5)/256;ld=-0.5*np.log(2*np.pi*s**2)-(x-.5)**2/(2*s**2)
    print('sigma*256=',s*256,'avg bits/dim (discrete mass, density*(1/256)):',np.mean(-(ld-np.log(256)))/np.log(2))
print('uniform model 8 bpd; mass >1 density: N(0,sigma=1/1000) peak density',1/np.sqrt(2*np.pi)*1000)
# GMM degenerate
x=rng.normal(size=20);
for s in (1,.1,.01,1e-4): print('component centred on x0 with sigma',s,'loglik of that point',-0.5*np.log(2*np.pi*s**2))
print("== 19.3 MADE mask")
d=5;m_in=np.arange(1,d+1);m_h=rng.integers(1,d,size=12);Mh=(m_h[:,None]>=m_in[None,:]).astype(float);Mo=(m_in[:,None]>m_h[None,:]).astype(float)
W1=rng.normal(size=(12,d));W2=rng.normal(size=(d,12))
f=lambda x:W2@(Mo*1)@np.zeros(12) if False else (Mo*W2)@np.tanh((Mh*W1)@x)
J=np.array([(f(np.eye(d)[i]*1e-6)-f(-np.eye(d)[i]*1e-6))/2e-6 for i in range(d)]).T
print('Jacobian (row i out depends on inputs j<i) strictly lower-triangular:',np.allclose(np.triu(J),0))
print("== 19.3 decoding")
logit=np.array([3.,2.,1.,0.,-1.,-2.]);
def sm(l,T=1): z=l/T;z=np.exp(z-z.max());return z/z.sum()
for T in (0.5,1,2): p=sm(logit,T);print('T',T,np.round(p,3),'entropy bits',-(p*np.log2(p)).sum())
p=sm(logit);o=np.argsort(-p);cs=np.cumsum(p[o]);print('top-p 0.9 keeps',np.sum(cs<0.9)+1,'tokens; top-k=2 mass',p[o][:2].sum())
print('perplexity of uniform over V=50000: ',50000,'; ppl=exp(CE): CE 3.0 nats ->',np.exp(3.0))
print("== 19.4 IWAE on linear Gaussian")
x=1.5;lp=-0.5*np.log(2*np.pi*2)-x**2/4;print('log p(x)',lp)
post_m,post_v=x/2,0.5
def bound(K,a,s,N=200000):
    z=a+s*rng.normal(size=(N,K));lw=-0.5*np.log(2*np.pi)-z**2/2-0.5*np.log(2*np.pi)-(x-z)**2/2+0.5*np.log(2*np.pi*s**2)+(z-a)**2/(2*s**2)
    return np.mean(logsumexp(lw,axis=1)-np.log(K))
for name,(a,s) in {'exact q':(post_m,np.sqrt(post_v)),'q mean off by .5':(post_m+.5,np.sqrt(post_v)),'q too narrow (s=.3)':(post_m,.3)}.items():
    print(name,[round(bound(K,a,s,40000),4) for K in (1,5,25,125)])
print("== 19.6 coupling")
d=4;ws=rng.normal(size=(2,2))*.5;Wt=rng.normal(size=(2,2))
def cp(x):
    x1,x2=x[:2],x[2:];s=np.tanh(ws@x1);t=Wt@x1;return np.concatenate([x1,x2*np.exp(s)+t]),s.sum()
x=rng.normal(size=4);J=np.array([(cp(x+1e-6*e)[0]-cp(x-1e-6*e)[0])/2e-6 for e in np.eye(4)]).T
print('logdet numeric',np.log(abs(np.linalg.det(J))),'sum s',cp(x)[1],'triangular?',np.allclose(J[:2,2:],0))
# inverse
y,_=cp(x);s=np.tanh(ws@y[:2]);xr=np.concatenate([y[:2],(y[2:]-Wt@y[:2])*np.exp(-s)]);print('inverse err',abs(xr-x).max())
