import numpy as np, heapq, math
from scipy import stats
rng=np.random.default_rng(0)
def unit(x): return x/np.linalg.norm(x,axis=-1,keepdims=True)
print("== Wilson 12/300"); 
def wilson(k,n,z=1.96):
    p=k/n; c=(p+z*z/2/n)/(1+z*z/n); h=z*math.sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n); return c-h,c+h
print(wilson(12,300),wilson(0,149))
print("== corpus growth: recall@10 vs N")
mu_rel,sd_rel,mu_d,sd_d=0.55,0.08,0.10,0.14
for N in [1e4,1e5,1e6,1e7]:
    # relevant score s; distractors above s ~ Poisson(N*P(Z>(s-mu_d)/sd_d)); recall@10 = P(count<10)
    s=rng.normal(mu_rel,sd_rel,20000); lam=N*stats.norm.sf((s-mu_d)/sd_d); print("N=%g recall@10=%.3f"%(N,np.mean(stats.poisson.cdf(9,lam))))
print("== fan-out tail latency")
for S in [1,10,50,100,200]:
    L=rng.lognormal(math.log(20),0.5,size=(100000,S)).max(1); print("S=%d shards: p50 %.1f p99 %.1f ms (single-shard p99 %.1f)"%(S,*np.percentile(L,[50,99]),20*math.exp(0.5*2.326)))
print("hedge: if p99 single=P, P(all S under P)=0.99^S: ",[round(0.99**s,3) for s in [1,10,100]])
print("== latency budget sum of stages (lognormal sigma 0.4, medians ms)")
med=[30,60,80,500]; Ls=np.stack([rng.lognormal(math.log(m),0.4,200000) for m in med]); 
p95=[np.percentile(l,95) for l in Ls]; tot=Ls.sum(0); print("sum of stage p95=%.0f ; p95 of sum=%.0f ; p50 sum=%.0f"%(sum(p95),np.percentile(tot,95),np.percentile(tot,50)),[round(x) for x in p95])
print("== MMR")
K=40; ncl=10; base=unit(rng.normal(size=(ncl,64))); cl=np.repeat(np.arange(ncl),4)  # each fact has 4 near-duplicate chunks
D=unit(base[cl]+0.15*rng.normal(size=(K,64))/8); q=unit(base[:5].sum(0)+0.5*rng.normal(size=64)/8)
sim=D@q; 
def mmr(lam,k=8):
    sel=[]; 
    while len(sel)<k:
        best=max((i for i in range(K) if i not in sel),key=lambda i:lam*sim[i]-(1-lam)*max([D[i]@D[j] for j in sel],default=0)); sel.append(best)
    return sel
for lam in [1.0,0.7,0.5,0.3]:
    s=mmr(lam); print("lambda",lam,"distinct facts covered among 8:",len(set(cl[s])),"of 10; relevant facts (0-4) covered:",len(set(cl[s])&set(range(5))))
print("== multi-hop toy")
d=128;N=200000;rho=0.7
qv=unit(rng.normal(size=d)); Av=unit(rho*qv+math.sqrt(1-rho**2)*unit(rng.normal(size=d))); Bv=unit(rho*Av+math.sqrt(1-rho**2)*unit(rng.normal(size=d)))
Dc=unit(rng.normal(size=(N,d)))*1.0; Dc=unit(Dc+0.0)
# make distractors topically near the query with some mass
near=unit(0.6*qv+0.8*unit(rng.normal(size=(5000,d))))
Dc[:5000]=near
Dall=np.vstack([Dc,Av,Bv]); iA=len(Dall)-2; iB=len(Dall)-1
r1=np.argsort(-(Dall@qv))[:10]; print("hop1 query: A in top10:",iA in r1,"B in top10:",iB in r1, "rank of B", int((Dall@qv>Dall[iB]@qv).sum())+1)
q2=unit(qv+Dall[iA]); print("hop2 (q+A): rank of B",int((Dall@q2>Dall[iB]@q2).sum())+1)
for r in [0.9,0.8,0.7]:
    print("per-hop recall",r,[round(r**h,3) for h in [1,2,3,4]])
print("== long context vs RAG arithmetic (assumed 7B GQA: 32 layers, 8 KV heads, head 128, fp16)")
kv=2*32*8*128*2; print("KV bytes/token",kv,"=> 128k tokens: %.1f GiB; 1M tokens %.1f GiB"%(kv*128000/2**30,kv*1e6/2**30),"; MHA 32 heads: %.1f GiB at 128k"%(4*kv*128000/2**30))
P=7e9
for n in [4000,100000,1000000]: print("prefill matmul FLOPs 2*P*n for n=%d: %.2e"%(n,2*P*n))
print("attention FLOPs prefill ~ 4*L*d*n^2/2 (causal), d=4096,L=32: n=1e5: %.2e"%(2*32*4096*1e10))
print("contract 200 pages * 500 tokens = %d tokens; RAG 8 chunks*512 = %d; ratio %.0f"%(200*500,8*512,200*500/(8*512)))
print("== cold-start shrinkage")
for c,i in [(2,5),(200,1000),(0,0)]: print(c,i,"posterior mean prior Beta(2,18):",(c+2)/(i+20))
print("== shard merge top-k with permission filter")
def merge(shards,allowed,k):
    h=[(-s[0][0],i,0) for i,s in enumerate(shards) if s]; heapq.heapify(h); out=[]; pops=0
    while h and len(out)<k:
        ns,i,j=heapq.heappop(h); pops+=1; sc,doc=shards[i][j]
        if allowed(doc): out.append((sc,doc))
        if j+1<len(shards[i]): heapq.heappush(h,(-shards[i][j+1][0],i,j+1))
    return out,pops
shards=[sorted([(rng.random(),(i,j)) for j in range(1000)],reverse=True) for i in range(8)]
allowed=lambda doc:(hash(doc)%10)<2   # 20% visible
o,p=merge(shards,allowed,10); bf=sorted([x for s in shards for x in s if allowed(x[1])],reverse=True)[:10]
print("merge equals brute force:",o==bf,"pops",p,"expected k/f=",10/0.2)
print("over-fetch K for 95% chance >=10 visible, visibility f:")
for f in [0.5,0.2,0.05,0.01]:
    K=10
    while stats.binom.sf(9,K,f)<0.95: K+=1
    print(f,K)
print("== LSM-style segments: query touches ~ sum of segments")
Nt=1e9;b=1e6
for f in [4,10]:
    segs=0;rem=Nt/b;lvl=0
    print("fanout",f,"levels",math.ceil(math.log(Nt/b,f)),"segments <= f*levels =",f*math.ceil(math.log(Nt/b,f)),"write amplification ~ levels=",math.ceil(math.log(Nt/b,f)))
print("== 100M docs memory")
nd=1e8; chunks=nd*5
for name,b in [("f32 1024",4096),("f16 1024",2048),("int8 1024",1024),("binary 1024 (+f16 on SSD)",128),("MRL 256 int8",256)]:
    print(name,"%.1f TB for 5e8 chunks"%(chunks*b/1e12))
print("HNSW links M=16: %.0f GB"%(chunks*32*4/1e9))
print("== cross-encoder / ColBERT / LLM reranker costs")
print("cross-encoder 110M params, 300 tok pair: %.2e FLOPs/pair; 100 candidates %.2e; at 50 TFLOP/s effective: %.0f ms"%(2*1.1e8*300,2*1.1e8*300*100,2*1.1e8*300*100/50e12*1e3))
print("bi-encoder query 20 tok: %.2e FLOPs"%(2*1.1e8*20))
print("ColBERT storage 1e8 docs*150 tok*128 dim: fp16 %.1f TB, 1 byte %.1f TB, 2 bit %.2f TB"%(1e8*150*128*2/1e12,1e8*150*128/1e12,1e8*150*128/4/1e12))
print("MaxSim cost per doc 32 q tok x150 d tok x128 = %d MACs"%(32*150*128))
print("LLM listwise 7B, 20 passages*150 tok: %.2e FLOPs"%(2*7e9*20*150))
print("cascade: 1e8 docs ->1000 (ANN) ->100 (cross-enc) ->10")
