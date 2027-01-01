"""Verification numbers for notes/onenote/r2e.tex, chapter 20 (round 2, batch e)."""
import numpy as np, math
from scipy import stats, integrate, special
rng=np.random.default_rng(20)
print('--1 Bertrand')
N=10**6; R=1; th=np.sqrt(3)
a=rng.uniform(0,2*np.pi,(2,N)); chord=2*np.abs(np.sin((a[0]-a[1])/2)); print('endpoints',np.mean(chord>th))
r=rng.uniform(0,1,N); print('radius',np.mean(2*np.sqrt(1-r**2)>th))
p=rng.uniform(-1,1,(2,N)); p=p[:,(p**2).sum(0)<1]; print('midpoint',np.mean(2*np.sqrt(1-(p**2).sum(0))>th))
print('--2 Benford')
d=np.arange(1,10); print('Benford',np.round(np.log10(1+1/d),4))
def lead(x): return np.floor(x/10**np.floor(np.log10(x))).astype(int)
n=np.arange(1,10001); l2=n*np.log10(2); m=10**(l2-np.floor(l2)); print('2^n',np.round(np.bincount(np.floor(m).astype(int),minlength=10)[1:]/len(n),4))
x=np.exp(rng.uniform(0,np.log(1e6),10**6)); print('logunif',np.round(np.bincount(lead(x),minlength=10)[1:]/len(x),4))
x=rng.normal(5000,1000,10**6); x=x[x>0]; print('narrow gauss',np.round(np.bincount(lead(x),minlength=10)[1:]/len(x),4))
x=np.exp(rng.normal(0,3,10**6)); print('lognormal s=3',np.round(np.bincount(lead(x),minlength=10)[1:]/len(x),4))
x=np.exp(rng.normal(0,1,10**6)); print('lognormal s=1',np.round(np.bincount(lead(x),minlength=10)[1:]/len(x),4))
print('--3 St Petersburg')
for L in (10,20,30): print('L',L,'E capped bank 2^L:',L+1)
print('log utility CE',math.exp(2*math.log(2))) 
for n in (10**2,10**4,10**6):
    k=rng.geometric(0.5,(n,)); print('n',n,'avg payoff',np.mean(2.0**k),'log2 n',np.log2(n))
k=rng.geometric(0.5,10**6); print('median',np.median(2.0**k),'P(payoff<=8)',np.mean(2.0**k<=8))
print('--4 Polya')
G=integrate.quad(lambda t: np.exp(-t)*special.i0e(t/3)**3*np.exp(t/3*3) ,0,np.inf)[0] if False else None
f=lambda t: np.exp(-t)*special.iv(0,t/3)**3
G3=integrate.quad(lambda t: np.exp(-t+t)*special.ive(0,t/3)**3*np.exp(0) ,0,np.inf)[0] if False else None
# I0(t/3)^3 e^{-t} = ive(0,t/3)^3 e^{t-t}: ive = iv*exp(-|x|), x=t/3 -> iv^3 = ive^3 e^{t}
G3=integrate.quad(lambda t: special.ive(0,t/3)**3,0,np.inf,limit=500)[0]
print('G3',G3,'return prob',1-1/G3)
# DP: probability of having returned to origin within T steps in d=1,2
def ret(d,T):
    L=2*T+3
    if d==1:
        P=np.zeros(L); c=T+1; P[c]=1; ret=0.
        for t in range(T):
            Q=0.5*(np.roll(P,1)+np.roll(P,-1)); ret+=Q[c]; Q[c]=0; P=Q
        return ret
    P=np.zeros((L,L)); c=T+1; P[c,c]=1; ret=0.
    for t in range(T):
        Q=0.25*(np.roll(P,1,0)+np.roll(P,-1,0)+np.roll(P,1,1)+np.roll(P,-1,1)); ret+=Q[c,c]; Q[c,c]=0; P=Q
    return ret
for T in (10,100,1000): print('1D returned by',T,ret(1,T))
for T in (10,100,400): print('2D returned by',T,ret(2,T))
# 3D by T steps
def ret3(T):
    L=2*T+3; P=np.zeros((L,L,L),dtype=np.float32); c=T+1; P[c,c,c]=1; r=0.
    for t in range(T):
        Q=(np.roll(P,1,0)+np.roll(P,-1,0)+np.roll(P,1,1)+np.roll(P,-1,1)+np.roll(P,1,2)+np.roll(P,-1,2))/6; r+=Q[c,c,c]; Q[c,c,c]=0; P=Q
    return r
for T in (10,60): print('3D returned by',T,ret3(T))
print('--5 Azuma / McDiarmid')
n=100; t=20; print('Azuma bound',math.exp(-t**2/(2*n)),'exact P(S>=20)',stats.binom.sf((n+t)/2-1,n,0.5))
for t in (10,20,30): print(t,'exact',2*stats.binom.sf((n+t)/2-1,n,0.5),'2-sided azuma',2*math.exp(-t**2/(2*n)))
m=100;nb=100; E=m*(1-1/m)**nb; reps=20000
emp=np.array([m-len(np.unique(rng.integers(0,m,nb))) for _ in range(reps)]); print('E empty',E,emp.mean(),'sd',emp.std())
for t in (5,10,15): print('t',t,'P dev>=t',np.mean(np.abs(emp-E)>=t),'McDiarmid',2*math.exp(-2*t**2/nb))
print('--6 moments')
s=1.0
def mom(k,eps):
    f=lambda u: np.exp(k*u)*stats.norm.pdf(u)*(1+eps*np.sin(2*np.pi*u))
    return integrate.quad(f,-14,14,limit=400)[0]
for k in range(0,6): print(k,mom(k,0),mom(k,1.0),mom(k,0)-mom(k,1.0), math.exp(k*k/2))
print('--7 inspection')
def insp(gen,T=1e7):
    g=gen(int(T/ (1)));
    return g
lam=1.0
gaps=rng.exponential(1/lam,2*10**6); cs=np.cumsum(gaps); tt=rng.uniform(1e3,cs[-1]-1e3,10**5)
i=np.searchsorted(cs,tt); print('exp straddling mean',gaps[i].mean(),'mean gap',gaps.mean())
gaps=rng.uniform(0,2,2*10**6); cs=np.cumsum(gaps); tt=rng.uniform(1e3,cs[-1]-1e3,10**5); i=np.searchsorted(cs,tt); print('U(0,2) straddling',gaps[i].mean(),'theory',(4/3))
print('--8 two envelopes')
q=0.4; K=60; pk=(1-q)*q**np.arange(K)  # x=2^k
x=2.0**np.arange(K); EA=0.5*np.sum(pk*(x+2*x)); print('E[A] finite prior',EA)
# observed a: a=2^k from smaller (prob pk/2) or from larger 2^(k-1) (prob p_{k-1}/2). gain of switching
gain=[]
for k in range(0,8):
    a=2.0**k; ps=pk[k]/2; pl=pk[k-1]/2 if k>0 else 0.
    pg=ps/(ps+pl); eb=pg*2*a+(1-pg)*a/2; gain.append((k,a,pg,eb-a))
for g in gain: print(g)
tot=sum(pk[k]/2*(2*2.0**k-2.0**k) + pk[k]/2*(2.0**k/1-2*2.0**k) for k in range(K)); print('total expected switching gain (smaller first/larger first)',tot)
print('infinite-mean prior q=2/3: E x term ratio',(2/3)*2)
print('--9 Wasserstein vs KL')
for D in (0.5,1,2,5): print(D,'KL',D**2/2,'W1',D)
a=np.linspace(0,1,2001); 
from scipy.stats import wasserstein_distance as wd
u=rng.uniform(0,0.2,10**5); v=rng.uniform(0.5,0.7,10**5); print('disjoint W1',wd(u,v),'KL inf, JS ln2',math.log(2))
for d in (0.1,0.3,0.6): v=rng.uniform(d,d+0.2,10**5); print('shift',d,'W1',wd(u,v))
print('--10 patterns')
def etime(pat):
    n=len(pat); 
    # Markov chain on prefix length
    A=np.zeros((n,n)); b=np.ones(n)
    for s in range(n):
        for c in 'HT':
            w=pat[:s]+c
            nxt=0
            for L in range(min(len(w),n),0,-1):
                if w[-L:]==pat[:L]: nxt=L;break
            if nxt==n: pass
            else: A[s,nxt]+=0.5
    return np.linalg.solve(np.eye(n)-A,b)[0]
for pat in ('HH','HT','HHH','HTH','HHT','THTH','HHHH'): print(pat,etime(pat))
def penney(p1,p2):
    # prob p1 appears before p2, state= last 3 flips
    import itertools
    states={}
    # simulate exactly via Markov chain on last up-to-3 flips
    from functools import lru_cache
    @lru_cache(None)
    def f(h):
        if h.endswith(p1): return 1.0
        if h.endswith(p2): return 0.0
        h=h[-2:]
        return 0.5*f(h+'H')+0.5*f(h+'T')
    # initial: no history; use recursion with growth limited
    return f('')
def penney2(p1,p2):
    # solve linear system on states of length<=2 histories
    hist=['']+[a for a in 'HT']+[a+b for a in 'HT' for b in 'HT']
    idx={h:i for i,h in enumerate(hist)}; M=np.eye(len(hist)); r=np.zeros(len(hist))
    for h in hist:
        for c in 'HT':
            w=h+c
            if w.endswith(p1): r[idx[h]]+=0.5
            elif w.endswith(p2): pass
            else: M[idx[h],idx[w[-2:]]]-=0.5
    return np.linalg.solve(M,r)[0]
print('P(THH before HHH)',penney2('THH','HHH'),'P(HTT before HHT)? ',penney2('HTT','HHT'),'P(HHT before HTH)',penney2('HHT','HTH'),'P(HTH before THH)',penney2('HTH','THH'),'P(THH before TTH)',penney2('THH','TTH'))
print('--11 records')
n=1000; H=sum(1/k for k in range(1,n+1)); V=sum(1/k-1/k**2 for k in range(1,n+1)); print('H_n',H,'var',V)
cnt=[]
for _ in range(20000):
    x=rng.random(n); cnt.append(np.sum(x==np.maximum.accumulate(x)))
print('sim',np.mean(cnt),np.var(cnt))
for n in (10,100,10**4,10**6): print(n,sum(1/k for k in range(1,min(n,10**6)+1)))
print('--12 high dim')
for d in (3,10,100,1000): print(d,'frac of ball volume in shell r>0.99:',1-0.99**d,' in r>0.9',1-0.9**d,'angle std',math.degrees(1/math.sqrt(d)))
for d in (2,10,100,1000):
    x=rng.normal(size=(2000,d)); nr=np.linalg.norm(x,axis=1); u=x/nr[:,None]; c=(u[:1000]*u[1000:]).sum(1)
    print(d,'norm mean',nr.mean(),'sqrt d',math.sqrt(d),'norm sd',nr.std(),'cos sd',c.std(),'1/sqrt d',1/math.sqrt(d))
for d in (2,5,10,20): print(d,'cube->ball acceptance',math.pi**(d/2)/math.gamma(d/2+1)/2**d)
print('--13 Mills')
for x in (1,2,3,4,5,6,8,10):
    Q=stats.norm.sf(x); phi=stats.norm.pdf(x); print(x,Q,'lower',x/(1+x*x)*phi,'upper',phi/x,'chernoff',0.5*math.exp(-x*x/2),'ratio',Q/(phi/x))
print('1/Q(6)',1/stats.norm.sf(6),'two-sided 6sigma',2*stats.norm.sf(6))
print('--14 debias')
p=0.3;q=1-p; print('VN out bits per input bit',p*q,'entropy',-(p*math.log2(p)+q*math.log2(q)))
def peres(bits):
    if len(bits)<2: return []
    out=[];u=[];v=[]
    for i in range(0,len(bits)-1,2):
        a,b=bits[i],bits[i+1]
        if a!=b: out.append(a)
        u.append(a^b if False else (1 if a==b else 0)); 
        if a==b: v.append(a)
    # pairs
    return out
def peres_rec(bits):
    if len(bits)<2: return []
    out=[];xor=[];same=[]
    for i in range(0,len(bits)-1,2):
        a,b=bits[i],bits[i+1]
        if a!=b: out.append(a)
        xor.append(a^b)
        if a==b: same.append(a)
    return out+peres_rec(xor)+peres_rec(same)
bits=(rng.random(2*10**6)<p).astype(int).tolist()
o=peres_rec(bits); print('VN rate',(sum(1 for i in range(0,len(bits)-1,2) if bits[i]!=bits[i+1]))/len(bits)); print('Peres rate',len(o)/len(bits),'mean of out',np.mean(o))
bits=np.array(bits); out=peres_rec(bits.tolist()); print('Peres out mean',np.mean(out),'lag1 corr',np.corrcoef(out[:-1],out[1:])[0,1])
print('--15 negative binomial')
mu=4; r=2
lam=rng.gamma(r,mu/r,10**6); c=rng.poisson(lam); print('mean',c.mean(),'var',c.var(),'theory var',mu+mu**2/r,'Fano',c.var()/c.mean())
pn=r/(r+mu); print('P0 NB',stats.nbinom.pmf(0,r,pn),'emp',np.mean(c==0),'Poisson P0',math.exp(-mu))
print('P(c>=12) NB',stats.nbinom.sf(11,r,pn),'Poisson',stats.poisson.sf(11,mu))
# chi2 dispersion test n=50 windows
cc=c[:50]; stat=np.sum((cc-cc.mean())**2)/cc.mean(); print('dispersion stat',stat,'df49 p',stats.chi2.sf(stat,49))
