# aqd verification part 3: systems simulations (rate limiter, retries, load balancing, autoscaling, goodput, A/B, caches, routing, constrained decoding)
import numpy as np, math, heapq, re
rng=np.random.default_rng(3)
print("== percentile averaging")
n_inst=10; samples=[rng.lognormal(np.log(0.5),0.4,10000) for _ in range(9)]+[rng.lognormal(np.log(2.0),0.4,1000)]
p99s=[np.percentile(s,99) for s in samples]; allv=np.concatenate(samples)
print("mean of p99s",np.mean(p99s),"global p99",np.percentile(allv,99),"mean of means",np.mean([s.mean() for s in samples]),"global mean",allv.mean())
# histogram merge
bins=np.geomspace(0.01,100,200); h=sum(np.histogram(s,bins)[0] for s in samples); cdf=np.cumsum(h)/h.sum(); print("histogram p99",bins[1:][np.searchsorted(cdf,0.99)])
print("== A/B pairwise")
from scipy import stats
za=1.959964;zb=0.841621
def nreq(w): return ((za*0.5+zb*math.sqrt(w*(1-w)))/(w-0.5))**2
for w in (0.55,0.52,0.60): print("true win rate",w,"n (no ties, perfect judge)",math.ceil(nreq(w)))
for acc in (0.8,0.7):
    for w in (0.55,):
        wobs=0.5+(2*acc-1)*(w-0.5); print("judge agreement",acc,"observed win",wobs,"n",math.ceil(nreq(wobs)))
def power(w,n,trials=4000):
    k=rng.binomial(n,w,trials); p=np.array([stats.binomtest(int(x),n,0.5).pvalue for x in k[:1000]]); return (p<0.05).mean()
print("sim power w=.55 n=783",power(0.55,783))
print("== semantic cache")
d=64
cent=rng.standard_normal((300,d)); cent/=np.linalg.norm(cent,axis=1,keepdims=True)
def emb(c,noise): v=c+noise*rng.standard_normal(d)/math.sqrt(d); return v/np.linalg.norm(v)
# same-intent pairs: query vs cached paraphrase; different-intent pairs: close intents (share base direction)
same=[];diff=[]
for i in range(4000):
    c=cent[rng.integers(300)]; same.append(emb(c,0.7)@emb(c,0.7))
    c2=c+0.9*(lambda v:v/np.linalg.norm(v))(rng.standard_normal(d))   # a nearby but different intent (e.g. "cancel" vs "upgrade" plan)
    c2/=np.linalg.norm(c2); diff.append(emb(c,0.7)@emb(c2,0.7))
same=np.array(same);diff=np.array(diff)
print("same-intent cos mean",same.mean(),"diff-intent mean",diff.mean())
for th in (0.6,0.7,0.8,0.9): print("thr",th,"hit rate (true paraphrases)",(same>th).mean(),"false-hit rate (different intent)",(diff>th).mean())
print("== routing cascade")
nq=200000; difficulty=rng.beta(2,2,nq)  # query difficulty in (0,1)
pS=1/(1+np.exp(8*(difficulty-0.4))); pL=1/(1+np.exp(8*(difficulty-0.85)))  # prob correct small/large
cS,cL=1.0,15.0
corrS=rng.random(nq)<pS; corrL=rng.random(nq)<pL
print("small acc",corrS.mean(),"large acc",corrL.mean(),"cost large only",cL)
for noise in (0.0,0.15,0.3):
    score=difficulty+noise*rng.standard_normal(nq)
    for thr in (0.4,0.5,0.6):
        toL=score>thr; acc=np.where(toL,corrL,corrS).mean(); cost=np.where(toL,cS+cL,cS).mean() # cascade: always pay small? router: classifier cheap -> only one model
        cost_router=np.where(toL,cL,cS).mean()
        print("router noise",noise,"thr",thr,"frac to large",toL.mean().round(3),"acc",acc.round(4),"cost router",cost_router.round(2))
print("== agent loop cost")
S=3000;delta=800;steps=12;pin,pcache,pout=3.0,0.30,15.0 # $/Mtok illustrative
no_cache=sum(S+k*delta for k in range(steps)); outtok=steps*200
cached_tokens=sum(S+k*delta for k in range(1,steps)) - 0  # simplified: all of previous context cached
new_tokens=S+ (steps-1)*0 + steps*delta - delta
fresh=S+ delta*(steps-1)  # tokens written fresh once
print("input tokens no cache",no_cache,"with cache: fresh",fresh,"cache reads",no_cache-fresh)
cost_no=no_cache*pin/1e6+outtok*pout/1e6; cost_c=fresh*pin/1e6+(no_cache-fresh)*pcache/1e6+outtok*pout/1e6
print("cost no cache $",cost_no,"cached $",cost_c,"ratio",cost_no/cost_c)
print("steps 24:",sum(S+k*delta for k in range(24)),"steps 48:",sum(S+k*delta for k in range(48)))
print("== retries/backoff")
def herd(N,policy,cap=1.0,rounds=12,base=0.1,seed=0):
    r=np.random.default_rng(seed); t=np.zeros(N); load=[]; done=np.zeros(N,bool); attempt=np.zeros(N,int)
    events=[]; times=np.zeros(N)  # all start at t=0
    served_total=0; peaks=[]
    pending=times.copy(); alive=np.ones(N,bool)
    # time-slotted: server handles 'cap*N' requests per slot of 0.1s (capacity 0.2 N/s ... simple)
    slot=0.1; capacity=int(0.15*N)
    buckets={}
    for i in range(N): buckets.setdefault(0,[]).append(i)
    maxslot=400; maxload=0; fin=0; tot=0
    for s in range(maxslot):
        reqs=buckets.pop(s,[])
        if not reqs: continue
        maxload=max(maxload,len(reqs)); tot+=len(reqs)
        r.shuffle(reqs)
        ok,fail=reqs[:capacity],reqs[capacity:]; fin+=len(ok)
        for i in fail:
            attempt[i]+=1; a=attempt[i]
            if policy=="fixed": delay=base*2**min(a,6) if False else 0.2
            elif policy=="exp": delay=base*2**a
            else: delay=r.uniform(0,base*2**a)
            buckets.setdefault(s+max(1,int(round(delay/slot))),[]).append(i)
    return fin/N,tot/N,maxload,attempt.mean()
for pol in ("fixed","exp","jitter"): print(pol,"served frac, attempts per request, peak load, mean retries",herd(2000,pol))
print("retry amplification 3 layers x 3 tries:",3**3,"; with one-retry budget 10%:",1.1)
print("== availability")
a=0.995
print("single",a,"two independent",1-(1-a)**2,"three chain in series",a**3,"series of 5 each .999",0.999**5)
print("downtime min/month at .995",(1-a)*43200,"at .99999",(1-0.99999)*43200)
print("correlated: both fail with joint prob .002 when each .005 ->",1-0.002)
print("== circuit breaker/timeouts budget"); 
print("p(timeout 8s retry 3x) per-attempt latency budget 30s: 3 attempts of 10s")
print("== token bucket")
class TB:
    def __init__(s,rate,cap): s.rate=rate;s.cap=cap;s.tok=cap;s.t=0
    def refill(s,t): s.tok=min(s.cap,s.tok+(t-s.t)*s.rate); s.t=t
    def reserve(s,t,n):
        s.refill(t)
        if s.tok>=n: s.tok-=n; return True
        return False
    def refund(s,t,n): s.refill(t); s.tok=min(s.cap,s.tok+n)
def run(policy,T=600,rate=2000,cap=8000,lam=1.2,maxtok=4000):
    tb=TB(rate,cap); t=0; served=0; rej=0; used=0; ev=[]
    r=np.random.default_rng(5)
    while t<T:
        t+=r.exponential(1/lam); actual=int(min(maxtok,r.lognormal(np.log(600),0.8)))+50
        need=maxtok if policy=="reserve" else (200 if policy=="count" else 0)
        if policy=="request": need=0
        if policy=="request":
            ok=True  # 100 req/min limit
            ok= (served+rej)/t <= 1.0
        else: ok=tb.reserve(t,need)
        if ok:
            served+=1
            if policy=="reserve": tb.refund(t+1,maxtok-actual)  # refund at completion (assume 1 s)
            if policy=="count": tb.tok-=0
            used+=actual
        else: rej+=1
    return served,rej,used/T
for pol in ("reserve","count","request"): print("policy",pol,run(pol))
print("average actual tokens",np.mean(np.minimum(4000,rng.lognormal(np.log(600),0.8,100000))+50))
print("== load balancing")
def lb(policy,N=16,lam=0.7,T=60000,seed=0):
    r=np.random.default_rng(seed); free=np.zeros(N); work=np.zeros(N); lat=[]; t=0; rr=0
    busy_until=np.zeros(N)
    for _ in range(T):
        t+=r.exponential(1/(lam*N)); s=r.lognormal(0,1.0)/math.exp(0.5)  # mean 1, heavy-ish tail
        backlog=np.maximum(busy_until-t,0)
        if policy=="random": i=r.integers(N)
        elif policy=="rr": i=rr%N; rr+=1
        elif policy=="p2c": a,b=r.integers(N,size=2); i=a if backlog[a]<=backlog[b] else b
        elif policy=="jsq": i=int(backlog.argmin())
        start=max(busy_until[i],t); busy_until[i]=start+s; lat.append(busy_until[i]-t)
    lat=np.array(lat[T//10:]); return lat.mean(),np.percentile(lat,99)
for pol in ("random","rr","p2c","jsq"): print(pol,"mean,p99 latency (service mean 1, util .7)",[round(x,2) for x in lb(pol)])
for pol in ("random","p2c","jsq"): print(pol,"util .9",[round(x,2) for x in lb(pol,lam=0.9)])
print("== autoscale sim")
def asim(lag,head,T=3000,seed=1):
    # demand 100 req/s base, spike to 300 at t=1000..1600; one replica serves 10 req/s; queue overflow dropped beyond 20s backlog
    cap=10; rep=int(100/cap/ head); pend=[]; q=0; drop=0; tot=0; worst=0
    for t in range(T):
        lam=100 if not (1000<=t<1600) else 300
        pend=[(tt,c) for tt,c in pend if True]
        arrivedrep=sum(c for tt,c in pend if tt<=t); pend=[(tt,c) for tt,c in pend if tt>t]; rep+=arrivedrep
        q+=lam; q-=min(q,rep*cap)
        if q>cap*rep*20: drop+=q-cap*rep*20; q=cap*rep*20
        tot+=lam; worst=max(worst,q/(cap*rep))
        target=math.ceil(lam/cap/head)  # reactive on current demand
        inflight=sum(c for tt,c in pend)
        if target>rep+inflight: pend.append((t+lag,target-rep-inflight))
        if target<rep and t>1700: rep=target
    return drop/tot,worst
for lag in (30,120,300):
    for head in (1.0,0.7,0.5): print("lag s",lag,"target util",head,"dropped fraction,worst queue delay s",[round(x,3) for x in asim(lag,head)])
print("cold start: 140GB at 2GB/s",140/2,"s; at 7GB/s",140/7,"; 70GB fp8 from NVMe 7GB/s",70/7,"; from host RAM 25GB/s",70/25)
print("== Young-Daly goodput")
def goodput(N,Mg,C,R,T,sim=200,hours=2000,seed=0):
    r=np.random.default_rng(seed); M=Mg/N*3600   # system MTBF seconds
    t=0;prog=0;ck=0;total=hours*3600
    while t<total:
        fail=r.exponential(M)
        # run: cycles of T work + C checkpoint
        cyc=T+C; ncyc=int(fail//cyc); prog+=ncyc*T; t+=ncyc*cyc
        rem=fail-ncyc*cyc; t+=rem  # lost partial
        t+=R
    return prog/t
N=50000;Mg=50000.0;C=120;R=600
M=Mg/N*3600; print("system MTBF s",M)
Tstar=math.sqrt(2*C*M); print("Young-Daly T* s",Tstar,"min",Tstar/60)
for T in (300,600,929,1800,3600):
    waste=(C/T)+(T/2+R)/M
    print("T",T,"model waste",round(waste,3),"sim goodput",round(goodput(N,Mg,C,R,T),3))
for N2 in (10000,100000):
    M2=Mg/N2*3600; print("N",N2,"MTBF min",M2/60,"T*",math.sqrt(2*C*M2),"waste at T*",C/math.sqrt(2*C*M2)+(math.sqrt(2*C*M2)/2+R)/M2)
print("== bloom")
for p in (1e-3,1e-2):
    bpi=-math.log(p)/(math.log(2)**2); k=bpi*math.log(2); print("fpr",p,"bits/item",bpi,"k",k,"GB for 1e10 items",bpi*1e10/8/1e9)
m=1<<22;kk=7;n=300000
bits=np.zeros(m,bool)
import hashlib
def hs(x): 
    h=hashlib.blake2b(str(x).encode(),digest_size=16).digest(); a=int.from_bytes(h[:8],'little');b=int.from_bytes(h[8:],'little')|1
    return [(a+i*b)%m for i in range(kk)]
for i in range(n): 
    for j in hs(i): bits[j]=True
fp=np.mean([all(bits[j] for j in hs(n+i)) for i in range(20000)]); th=(1-math.exp(-kk*n/m))**kk
print("bloom m",m,"n",n,"k",kk,"measured FPR",fp,"theory",th)
print("== canary detection")
def n_arm(p0,p1,al=0.05,pw=0.8):
    za=1.959964;zb=0.841621; pb=(p0+p1)/2
    return ((za*math.sqrt(2*pb*(1-pb))+zb*math.sqrt(p0*(1-p0)+p1*(1-p1)))/(p1-p0))**2
for p0,p1 in ((0.01,0.015),(0.05,0.06),(0.20,0.22)):
    n=n_arm(p0,p1); print("p",p0,"->",p1,"n per arm",math.ceil(n),"at 200 req/s with 5% canary: minutes",n/(200*0.05)/60)
print("== PII regex")
text="Contact john.doe@example.com or +1 (415) 555-0132, card 4111 1111 1111 1111 or 4111 1111 1111 1112, order 1234567890123, SSN 078-05-1120, bob at example dot com."
def luhn(s):
    d=[int(c) for c in re.sub(r"\D","",s)][::-1]; t=sum(d[0::2])+sum(sum(divmod(2*x,10)) for x in d[1::2]); return t%10==0
em=re.findall(r"[\w.+-]+@[\w-]+\.[\w.]+",text); cc=[m for m in re.findall(r"\b(?:\d[ -]?){13,16}\b",text)]
print("emails",em,"card candidates",cc,"luhn",[luhn(c) for c in cc],"ssn",re.findall(r"\b\d{3}-\d{2}-\d{4}\b",text))
print("== guardrail")
br=0.001;tpr=0.95;fpr=0.01
prec=br*tpr/(br*tpr+(1-br)*fpr); print("precision single filter",prec,"blocked benign per 1000 req",(1-br)*fpr*1000)
for tpr2,fpr2 in ((0.90,0.005),):
    miss=(1-tpr)*(1-tpr2); print("two independent filters: miss",miss,"FPR union (either blocks)",1-(1-fpr)*(1-fpr2),"corr .5 miss approx",(1-tpr)*(1-tpr2)+0.5*math.sqrt((1-tpr)*tpr*(1-tpr2)*tpr2))
print("== SSE overhead")
tok='data: {"id":"chatcmpl-123","object":"chat.completion.chunk","choices":[{"index":0,"delta":{"content":" flow"},"finish_reason":null}]}\n\n'
print("bytes per token event",len(tok),"payload ~5 bytes; overhead x",len(tok)/5)
print("500 tokens at 50 tok/s total KB",500*len(tok)/1e3,"per second KB",50*len(tok)/1e3)
