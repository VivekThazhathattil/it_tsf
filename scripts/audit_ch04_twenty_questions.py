# Posterior-bisection (Horstein-type) strategy for twenty questions with lies (prob 0.1); audit of chapters/ch04 IQ04#1
import numpy as np,sys
rng=np.random.default_rng(12345)
def run(N,f=.1,thr=.999):
    s=rng.integers(N);w=np.ones(N)/N;q=0
    while w.max()<thr and q<300:
        o=np.argsort(-w);c=np.cumsum(w[o]);k=np.searchsorted(c,.5)
        if k>0 and abs(c[k-1]-.5)<abs(c[k]-.5):k-=1
        S=np.zeros(N,bool);S[o[:k+1]]=True          # set of largest-weight candidates with mass closest to 1/2
        ans=S[s]^(rng.random()<f)                    # answerer lies with probability f
        w=w*np.where(S==ans,1-f,f);w/=w.sum();q+=1
    return q,w.argmax()==s
for N,R in((1000,500),(10000,300),(1000000,24)):
    r=np.array([run(N) for _ in range(R)]);print(N,R,'mean q %.1f sd %.1f success %.3f bound %.1f'%(r[:,0].mean(),r[:,0].std(),r[:,1].mean(),np.log2(N)/(1+.9*np.log2(.9)+.1*np.log2(.1))),flush=True)
