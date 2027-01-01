import numpy as np, math
from scipy import stats
rng=np.random.default_rng(3)
# S1 semantic cache: query embeddings: paraphrase clusters. threshold trade-off
d=64; nq=3000
C=rng.standard_normal((300,d));C/=np.linalg.norm(C,axis=1,keepdims=True)
def emb(c,noise):
    v=C[c]+noise*rng.standard_normal(d)/math.sqrt(d); return v/np.linalg.norm(v)
# "distinct but similar" intents: pairs of clusters with cosine ~0.9 -> wrong hits
base=C.copy(); near=base[:150]*0.93+0.37*rng.standard_normal((150,d))/math.sqrt(d); near/=np.linalg.norm(near,axis=1,keepdims=True)
print('S1 near-pair cos mean',np.mean(np.sum(base[:150]*near,1)))
same=[emb(c,0.5)@emb(c,0.5) for c in range(150)]
diff=[emb(c,0.5)@ (near[c]+0.5*rng.standard_normal(d)/math.sqrt(d))/np.linalg.norm(near[c]+0.5*rng.standard_normal(d)/math.sqrt(d)) for c in range(150)]
same=np.array(same);diff=np.array(diff)
for th in [0.7,0.8,0.85,0.9,0.95]:
    print('S1 th',th,'hit rate true-paraphrase',round((same>th).mean(),3),'wrong-hit rate near-intent',round((diff>th).mean(),3))
# savings: cost per call 1, hit rate h, lookup cost e=0.01
for h in [0.1,0.3,0.5]:
    print('S1 savings h',h,1-(h*0.01+(1-h)*(1+0.01)))
# prompt caching breakeven: write cost 1.25x, read 0.1x, base 1
for k in [1,2,3,5]:
    print('S1 prompt cache reuse k',k,'cost vs none',(1.25+0.1*(k-1))/k)
# S2 token bucket for LLM: limit tokens/min; reserve estimate then reconcile
def sim(est_policy,limit=100000,n=20000):
    cap=limit; rate=limit/60; tokens=cap; t=0; rej=0; over=0;used=0
    for i in range(n):
        t+=rng.exponential(0.05); tokens=min(cap,tokens+rate*0.05) if False else tokens
    return None
# analytic: reserve max_tokens vs actual
mean_out=300; max_tok=4096
print('S2 reserve max_tokens vs actual: effective capacity fraction',mean_out/max_tok)
# S3 availability
a=0.999;b=0.99
print('S3 serial of 3 deps at 0.999',a**3,'two-provider parallel indep',1-(1-a)*(1-b),'with correlation rho of failure 30% shared',1-( (1-a)*(0.3+0.7*(1-b)) ))
# retries amplification
for p in [0.01,0.1,0.5]:
    r=3; load=sum(p**k for k in range(r+1)); print('S3 failure p',p,'load multiplier with 3 retries',round(load,3), 'if every layer of 3 retries',round(load**3,2))
# hedging: p99 reduction
lat=rng.lognormal(math.log(1.0),0.8,10**6); 
def hedge(delay): 
    l2=rng.lognormal(math.log(1.0),0.8,10**6); r=np.minimum(lat, np.where(lat>delay,delay+l2,lat)); return np.percentile(r,[50,99]),(lat>delay).mean()
print('S3 no hedge',np.percentile(lat,[50,99]))
for dl in [np.percentile(lat,90),np.percentile(lat,95)]:
    print('S3 hedge at',round(dl,2),hedge(dl))
# S4 capacity: Little's law & Erlang C
def erlangC(A,N):
    # A offered load, N servers
    s=sum(A**k/math.factorial(k) for k in range(N)); t=A**N/math.factorial(N)*N/(N-A)
    return t/(s+t)
lam=2000; svc=1.5; A=lam*svc; print('S4 A',A)
for rho in [0.5,0.7,0.8,0.9,0.95]:
    N=int(math.ceil(A/rho)); 
    # use log-space erlang via recursion
    B=1.0
    for k in range(1,N+1):B=A*B/(k+A*B)
    C=B/(1-(A/N)*(1-B)); W=C*svc/(N-A)
    print('S4 rho',rho,'N',N,'P(wait)',round(C,4),'mean wait s',round(W,4))
# Consumer-scale: 3e8 weekly users -> QPS
wau=3e8; dau=wau*0.4; msgs=8; peak=3; qps=dau*msgs/86400; print('S4 qps avg',qps,'peak',qps*peak)
tok_out=400; tps=qps*peak*tok_out; print('S4 peak output tok/s',tps)
per_gpu=2500 # decode throughput tok/s per GPU (assumed, batch)
print('S4 GPUs at assumed 2500 tok/s',tps/per_gpu, 'with 60% util',tps/per_gpu/0.6)
# S5 on-device: tok/s = bandwidth/ bytes
for name,P,bits,bw in [('7B int4 phone',7e9,4,50e9),('3B int4 phone',3e9,4,50e9),('7B fp16 laptop',7e9,16,100e9),('8B int4 M-class',8e9,4,400e9)]:
    print('S5',name,'GB',P*bits/8/1e9,'max tok/s',bw/(P*bits/8))
# S6 training ChatGPT-scale: 6ND
for N,D in [(70e9,2e12),(400e9,15e12)]:
    F=6*N*D; gpu=400e12*0.4  # H100-class assumed 400 TFLOPs dense bf16 *40% MFU
    print('S6 N',N,'D',D,'FLOPs',F,'GPU-days at 160 TFLOPs eff',F/gpu/86400,'on 16k GPUs days',F/gpu/16000/86400)
# S7 ACL filtered ANN
for sel in [0.5,0.1,0.01,0.001]:
    k=10;
    print('S7 selectivity',sel,'post-filter overfetch needed (mean)',k/sel,'P(at least k survive among 10k fetched? use k=100 fetch)',1-stats.binom.cdf(k-1,100,sel))
# S8 truth discovery
nS=5; nF=300; rel=np.array([0.9,0.8,0.6,0.55,0.5]); truth=rng.integers(0,4,nF)
claims=np.array([[truth[f] if rng.random()<rel[s] else rng.integers(0,4) for f in range(nF)] for s in range(nS)])
maj=np.array([np.bincount(claims[:,f],minlength=4).argmax() for f in range(nF)]);print('S8 majority acc',(maj==truth).mean())
w=np.ones(nS)*0.7
for it in range(20):
    sc=np.zeros((nF,4))
    for s in range(nS): 
        lw=math.log(w[s]*3/(1-w[s]+1e-9)) 
        for f in range(nF): sc[f,claims[s,f]]+=lw
    est=sc.argmax(1); w=np.clip(np.array([(claims[s]==est).mean() for s in range(nS)]),0.26,0.99)
print('S8 weighted acc',(est==truth).mean(),'est reliab',np.round(w,2))
# S9 Text-to-SQL schema size
print('S9 schema tokens',5000*25*10/1e6,'M tokens; retrieve top 20 tables x 25 cols x 10 tok',20*25*10)
