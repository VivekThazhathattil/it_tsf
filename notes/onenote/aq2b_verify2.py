import numpy as np
rng=np.random.default_rng(1)
for n in [100,400,1600]:
    gaps=[];sel=[]
    for _ in range(4000):
        a=np.clip(rng.normal(0.75,0.02,50),0,1); v=rng.binomial(n,a)/n; i=v.argmax()
        gaps.append(v[i]-a[i]); sel.append(a[i]-a.max())
    print(n,"val optimism",np.mean(gaps).round(4),"true loss vs best",np.mean(sel).round(4))
# baseline true mean
print("avg true",0.75)
# slopsquat: probability at least one of s samples is a nonexistent name; and repeat fraction
h=0.05
for s in [1,10,100]: print("s",s,1-(1-h)**s)
# 3-option exposure matrix
import itertools
print(len(list(itertools.product([0,1],repeat=3))))
# reversal toy: forward-trained counts
V=1000
print("chance rank expectation",(V+1)/2,"loss ln V",np.log(V))
