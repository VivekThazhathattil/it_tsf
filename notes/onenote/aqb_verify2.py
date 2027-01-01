import numpy as np, heapq, math, re
from scipy import stats
rng=np.random.default_rng(0)
def unit(x): return x/np.linalg.norm(x,axis=-1,keepdims=True)
print("== chunk size/overlap")
a=150
for c,o in [(128,0),(256,0),(256,64),(512,0),(512,128),(1024,0),(1024,256)]:
    s=c-o; hit=min(1,max(0,(c-a+1)/s)) if c>=a else 0
    print("c=%d o=%d: P(answer span of %d tokens inside one chunk)=%.3f index inflation=%.2f"%(c,o,a,hit,c/s))
V=50000; E=unit(rng.normal(size=(V,256)))
for c in [150,300,600,1200]:
    cs=[]
    for _ in range(300):
        t=rng.choice(V,c,replace=False); q=E[t[:a]].mean(0); ch=E[t].mean(0); cs.append(q@ch/np.linalg.norm(q)/np.linalg.norm(ch))
    print("chunk %d tokens containing the %d query tokens: cos=%.3f theory sqrt(a/c)=%.3f"%(c,a,np.mean(cs),math.sqrt(a/c)))
print("== table linearisation words")
rows=[("Q1",12.4,3.1),("Q2",13.0,2.9),("Q3",14.2,3.4),("Q4",15.1,3.0),("Q5",15.8,3.6)]
hdr=("quarter","revenue_musd","churn_pct")
v1="\n".join(f"{hdr[0]}={r[0]}; {hdr[1]}={r[1]}; {hdr[2]}={r[2]}" for r in rows)
v2="| "+" | ".join(hdr)+" |\n"+"\n".join("| "+" | ".join(map(str,r))+" |" for r in rows)
v3=" ".join(hdr)+"\n"+"\n".join(" ".join(map(str,r)) for r in rows)
for n,v in [("key=value rows",v1),("markdown",v2),("plain",v3)]: print(n,"chars",len(v),"whitespace/punct tokens approx",len(re.findall(r"\w+|[^\w\s]",v)))
print("== retrieval metrics worked")
rel=[0,1,0,0,1,0,0,0,1,0]; tot=4
def dcg(r): return sum(x/np.log2(i+2) for i,x in enumerate(r))
print("recall@5=%.3f prec@5=%.3f MRR=%.3f nDCG@10=%.3f AP=%.3f"%(sum(rel[:5])/tot,sum(rel[:5])/5,1/2,dcg(rel)/dcg(sorted(rel,reverse=True)),np.mean([sum(rel[:i+1])/(i+1) for i,x in enumerate(rel) if x])*sum(rel)/tot))
print("n for +-0.05 at p=0.5: %d ; +-0.03: %d"%(math.ceil(1.96**2*.25/.05**2),math.ceil(1.96**2*.25/.03**2)))
# paired bootstrap on two retrievers
n=200; A=rng.random(n)<0.72; B=np.where(rng.random(n)<0.85,A,rng.random(n)<0.72)|(rng.random(n)<0.04)
d=B.astype(int)-A.astype(int); bs=[rng.choice(d,n).mean() for _ in range(5000)]
print("recall A %.3f B %.3f diff %.3f 95%% CI [%.3f,%.3f] discordant=%d"%(A.mean(),B.mean(),d.mean(),*np.percentile(bs,[2.5,97.5]),np.sum(d!=0)))
print("zero-failure rule: n for p<=2%% at 95%%: %d ; p<=1%%: %d"%(math.ceil(math.log(.05)/math.log(.98)),math.ceil(math.log(.05)/math.log(.99))))
from statsmodels.stats.proportion import proportion_confint
print("wilson 12/300:",proportion_confint(12,300,method='wilson'))
