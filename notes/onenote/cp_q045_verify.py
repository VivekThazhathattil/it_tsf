import numpy as np
rng=np.random.default_rng(1)
h=lambda p:0 if p in(0,1) else -p*np.log2(p)-(1-p)*np.log2(1-p)
H=lambda v:-sum(x*np.log2(x) for x in v if x>0)
print('Q864 iid',H([.5,.25,.25]))
# Q866
N=2**14; a=np.zeros(N+1)
for n in range(1,N+1):
    k=int(np.floor(np.log2(n))); a[n]=1 if k%2==0 else 0
c=np.cumsum(a)[1:]/np.arange(1,N+1)
print('Q866 cesaro at 2^13,2^14 ',c[2**13-1],c[2**14-1],' at 2^12',c[2**12-1])
# Markov example
P=np.array([[.8,.2],[.4,.6]]); pi=np.array([2/3,1/3]); assert np.allclose(pi@P,pi)
Hr=sum(pi[i]*H(P[i]) for i in range(2)); H1=H(pi)
print('Q867 Hr',Hr,'H1',H1,'h(.2)',h(.2),'h(.4)',h(.4),'perp',2**Hr,2**H1)
for n in range(1,7): print(' H(X^n)/n',n,(H1+(n-1)*Hr)/n)
# sim code length
N=200000;x=np.zeros(N,int);x[0]=rng.random()<pi[1]
for k in range(1,N): x[k]=rng.random()<P[x[k-1],1]
L=-np.log2(P[x[:-1],x[1:]]).mean(); print(' cond code len',L, ' marg',-np.log2(pi[x]).mean())
# Q871 mixture
for p in(.05,.5):
    n=100000;s=(rng.random(n)<p).sum()
    def lp(q): return s*np.log2(q)+(n-s)*np.log2(1-q)
    l=np.logaddexp2(lp(.05),lp(.5))-1
    print('Q871 true p',p,'-1/n log P',-l/n,'h',h(p))
print(' mean',(h(.05)+h(.5))/2)
# Q874
print('Q874',h(.01),1-h(.01),H1-Hr)
# Q875
Pn=np.array([1.,0]);
for n in range(1,9):
    print(' n',n,'H(Xn)',H(Pn),'H(Xn|Xn-1)',sum(Pn[i]*H(P[i]) for i in range(2))); Pn=Pn@P
P4=np.zeros((4,4));P4[:2,:2]=.5;P4[2:,2:]=[[.9,.1],[.1,.9]]
for st in(0,2):
    x=st;S=0;n=100000
    for k in range(n):
        y=rng.choice(4,p=P4[x]);S+=-np.log2(P4[x,y]);x=y
    print(' class start',st,S/n)
print(h(.1))
# Q878 logistic
M=10**6;u=rng.random(M);x=np.sin(np.pi*u)**2;sym=[]
for t in range(10): sym.append((x>.5).astype(int));x=4*x*(1-x)
for n in(1,2,4,6,8):
    code=sum(sym[t]<<t for t in range(n));cnt=np.bincount(code,minlength=2**n)/M
    print('Q878 logistic H(X^n)/n',n,H(cnt)/n)
# HMM
def hmm(p,e,nmax=16):
    A=np.array([[1-p,p],[p,1-p]]);B=np.array([[1-e,e],[e,1-e]])
    def blockH(init):
        al=init[None,:]*1.0; out=[0]
        # alpha[seq,state]=P(y1..yn,X_n=state) with emission at time n
        al=np.stack([init*B[:,0],init*B[:,1]],0).reshape(2,2) if False else None
        a=np.concatenate([(init*B[:,0])[None],(init*B[:,1])[None]],0)
        res=[H(a.sum(1))]
        for n in range(2,nmax+1):
            nxt=a@A
            a=np.concatenate([nxt*B[:,0],nxt*B[:,1]],0)
            pr=a.sum(1); res.append(-(pr[pr>0]*np.log2(pr[pr>0])).sum())
        return np.array(res)
    Hy=blockH(np.array([.5,.5]))
    Hc=.5*blockH(np.array([1.,0]))+.5*blockH(np.array([0,1.]))
    up=np.diff(np.concatenate([[0],Hy])); lo=np.diff(np.concatenate([[0],Hc]))
    return up,lo
for p,e in((.2,.05),):
    up,lo=hmm(p,e)
    print('HMM',p,e); [print(' n',n+1,round(up[n],4),round(lo[n],4)) for n in range(len(up))]
    print(' Hx',h(p),'H(Y|X)',h(e))
for e in(0,.01,.05,.1,.25,.5):
    up,lo=hmm(.2,e,18); print('eps',e,'up',round(up[-1],4),'lo',round(lo[-1],4),'Hr(X)',round(h(.2),4))
# Monte Carlo forward alg
p,e=.2,.05;A=np.array([[1-p,p],[p,1-p]]);N=10**6
x=np.zeros(N,int);fl=rng.random(N)<p
for k in range(1,N): x[k]=x[k-1]^fl[k]
y=x^(rng.random(N)<e)
al=np.array([.5,.5]);S=0
for k in range(N):
    al=(al@A if k else al)*np.array([1-e,e] if y[k]==0 else [e,1-e]) if False else al
al=np.array([.5,.5]);S=0
for k in range(N):
    b=np.array([1-e,e]) if y[k]==0 else np.array([e,1-e])
    nxt=al@A if k else al
    v=nxt*b;c=v.sum();S+=-np.log2(c);al=v/c
print('MC N=1e6',S/N)
for n in (10**3,10**4,10**5): pass
