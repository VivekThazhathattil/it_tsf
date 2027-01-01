# demos for notes/onenote/aqj.tex (numbers quoted there); no figures
import sqlite3, heapq, random, time, numpy as np
rng=np.random.default_rng(0); random.seed(0)
print("== J1 SQL fan-out")
c=sqlite3.connect(":memory:"); q=c.cursor()
q.executescript("""create table orders(id int, cust int, amount real);
create table items(order_id int, sku text);
insert into orders values(1,1,100),(2,1,50),(3,2,200);
insert into items values(1,'a'),(1,'b'),(1,'c'),(2,'a'),(3,'a'),(3,'b');""")
print(q.execute("select sum(o.amount) from orders o join items i on i.order_id=o.id").fetchall(), q.execute("select sum(amount) from orders").fetchall())
print(q.execute("select count(*) from orders o left join items i on i.order_id=o.id").fetchall())
print(q.execute("select sum(o.amount) from orders o where exists(select 1 from items i where i.order_id=o.id)").fetchall())
print("== J2 pagination offset under inserts")
data=list(range(100,0,-1)) # newest first, ids
def fetch_offset(d,off,lim): return d[off:off+lim]
seen=[];d=list(data);off=0
for p in range(10):
    page=fetch_offset(d,off,10); seen+=page; off+=10
    d.insert(0,1000+p) # one new item per page
print(len(seen),len(set(seen)),"dups",len(seen)-len(set(seen)))
seen=[];d=list(data);cur=None
for p in range(10):
    page=[x for x in d if cur is None or x<cur][:10] if True else 0
    # cursor on id, new items have bigger id so are not seen
    page=[x for x in d if (cur is None or x<cur) and x<1000][:10]; seen+=page; cur=page[-1]; d.insert(0,1000+p)
print(len(seen),len(set(seen)))
print("== J3 entity resolution union-find")
# n records, true entities; noisy keys; block by email or phone; false link via shared generic phone
n_ent=2000; recs=[]
for e in range(n_ent):
    for s in range(3):
        recs.append((e,s,f"e{e}@x.com" if rng.random()<.7 else None, f"p{e}" if rng.random()<.7 else None))
# shared switchboard phone for 5% records
for i,(e,s,em,ph) in enumerate(recs):
    if rng.random()<0.03: recs[i]=(e,s,em,"main-switchboard")
def uf_run(keys):
    par=list(range(len(recs)))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in keys:
        first={}
        for i,r in enumerate(recs):
            v=r[k]
            if v is None: continue
            if v in first: par[f(i)]=f(first[v])
            else: first[v]=i
    cl={}
    for i,r in enumerate(recs): cl.setdefault(f(i),[]).append(r[0])
    sizes=sorted((len(v) for v in cl.values()),reverse=True)
    impure=sum(1 for v in cl.values() if len(set(v))>1)
    return len(cl),sizes[:3],impure
print("email only",uf_run([2])); print("email+phone",uf_run([2,3]))
print("== J4 quadratic loop vs hash join")
N=4000; A=[(k,float(rng.random())) for k in range(N)]; B=[(int(rng.integers(0,N)),float(rng.random())) for _ in range(N)]
t=time.perf_counter(); s1=0.
for k,w in B:
    for k2,v in A:
        if k2==k: s1+=w*v; break
t1=time.perf_counter()-t; t=time.perf_counter(); d=dict(A); s2=sum(w*d[k] for k,w in B); t2=time.perf_counter()-t
print(round(t1,3),round(t2,5),abs(s1-s2)<1e-6, round(t1/t2))
nan=float("nan"); print("nan==nan",nan==nan,"key in {nan}",nan in {nan}, "1==1.0",1==1.0, "'007'==7",'007'==7)
print("== J5 LWW clock skew")
# two replicas update same field, B clock skewed behind by 3 s; B's update is later in real time by 1 s
trials=100000; skew=rng.normal(0,2.0,trials)  # clock error difference sd
real_gap=1.0
lost=np.mean(real_gap+ -skew<0) # B ts = t+real_gap+eB ; A ts = t+eA ; B wins if real_gap+eB-eA>0
dd=rng.normal(0,2.0,trials); print("LWW picks wrong (older) write:",np.mean(real_gap+dd<0))
print("== J6 differencing attack / DP")
sal=rng.integers(40,120,50).astype(float); tot=sal.sum(); tot2=sal[1:].sum(); print("exact diff reveals",tot-tot2,sal[0])
eps=0.5; sens=120.0; scale=sens/eps; err=np.abs(rng.laplace(0,scale,100000)-rng.laplace(0,scale,100000)); 
print("noise sd per query",np.sqrt(2)*scale,"; sum of 50, true sd",sal.std()*np.sqrt(50)) 
print("eps for k repeated queries (basic composition):",[ (k,k*eps) for k in (1,10,100)])
print("avg of m repeats noise sd:",[ (m,round(np.sqrt(2)*scale/np.sqrt(m),1)) for m in (1,10,100)])
print("== J7 topk merge with permissions")
S=20; K=10
def sim(sel,over,trials=2000):
    miss=0
    for _ in range(trials):
        # each shard returns top 'over' by score; permitted with prob sel. global top-K permitted truth
        allc=[(rng.random(),s,i) for s in range(S) for i in range(200)]
        perm={ (s,i):rng.random()<sel for _,s,i in allc}
        truth=sorted([c for c in allc if perm[(c[1],c[2])]],reverse=True)[:K]
        got=[]
        for s in range(S):
            sh=sorted([c for c in allc if c[1]==s],reverse=True)[:over]
            got+= [c for c in sh if perm[(c[1],c[2])]]
        got=sorted(got,reverse=True)[:K]
        miss+= truth!=got
    return miss/trials
for sel in (0.5,0.1):
    print(sel,[(o,sim(sel,o,150)) for o in (10,25,60)])
print("== J9 text buffer: string vs gap buffer insert at random places")
import bisect
class Gap:
    def __init__(s,text): s.b=list(text); s.gs=len(s.b); s.b+= [None]*64; s.ge=len(s.b)
    def move(s,p):
        while s.gs>p: s.gs-=1; s.ge-=1; s.b[s.ge]=s.b[s.gs]
        while s.gs<p: s.b[s.gs]=s.b[s.ge]; s.gs+=1; s.ge+=1
    def ins(s,p,ch):
        s.move(p)
        if s.gs==s.ge: s.b[s.ge:s.ge]=[None]*max(64,len(s.b)); s.ge+=max(64,len(s.b))//2 if False else 0
        s.b[s.gs]=ch; s.gs+=1
n=2_000_000; txt="a"*n
# local typing: 20000 consecutive inserts at one place; plain str rebuilds each time
t=time.perf_counter(); s=txt
for i in range(2000): p=n//2+i; s=s[:p]+"x"+s[p:]
tstr=(time.perf_counter()-t)/2000
# piece table append-only: pieces list, insert splits one piece
pieces=[(0,0,n)]; add=[]
def pt_insert(pos,ch):
    off=0
    for i,(src,st,ln) in enumerate(pieces):
        if off<=pos<=off+ln:
            k=pos-off; add.append(ch); new=[]
            if k>0:new.append((src,st,k))
            new.append((1,len(add)-1,1))
            if k<ln:new.append((src,st+k,ln-k))
            pieces[i:i+1]=new; return
        off+=ln
t=time.perf_counter()
for i in range(2000): pt_insert(n//2+i,"x")
tpt=(time.perf_counter()-t)/2000
print("str insert us",round(tstr*1e6,1),"piece table us (linear scan of pieces, 2000 pieces)",round(tpt*1e6,1),len(pieces))
print("== J11 speculative edit: acceptance")
# file 500 lines ~ 12 tokens each = 6000 tokens; edit changes 15 lines
L=6000; changed=15*12
for a in (0.98,0.995):
  for g in (8,16,32):
    # expected tokens per target step with accept prob a per token (block copy), draft length g: (1-a^(g+1))/(1-a)
    e=(1-a**(g+1))/(1-a); print(a,g,round(e,1),"steps",round(L/e))
print("== J16 mixture p95")
N=200000; base=rng.lognormal(np.log(0.9),0.3,N)  # 1.2 s p95-ish
def p(x,q): return np.percentile(x,q)
print("base p50,p95",p(base,50),p(base,95))
for frac,ext in ((0.03,2.5),(0.08,2.5),(0.08,1.0)):
    slow=rng.random(N)<frac; y=base+slow*(ext+rng.lognormal(0,0.3,N)*0.5); print(frac,ext,"p50",round(p(y,50),2),"p95",round(p(y,95),2),"p99",round(p(y,99),2))
print("mean shift for p95 1.2->3 requires fraction slower than 5% :", "p95 moves only if >5% of requests affected")
print("== J18/19 Character numbers")
L=48;nkv=8;dh=128
def kv(tokens,b=2,nkv=nkv,L=L): return 2*L*nkv*dh*tokens*b
print("GQA fp16 per token KB",kv(1)/1024)
mha=kv(1,nkv=64)
print("MHA64 per tok KB",mha/1024)
for T in (180*60,):
    print("tokens",T,"GQA fp16 GB",kv(T)/1e9,"int8",kv(T,b=1)/1e9)
    # local attention window 1024 on 5 of 6 layers
    loc=(1/6*T+5/6*min(T,1024))/T; print("local/global 5:1 factor",loc, "combined int8",kv(T,b=1)*loc/1e9, "ratio vs MHA fp16", mha*T/(kv(T,b=1)*loc))
    # cross-layer sharing /2 more
    print("plus 2x layer sharing ratio", mha*T/(kv(T,b=1)*loc/2))
# cache hosts: 1M concurrent chats
for gb in (kv(10800,b=1)*loc/1e9,):
    print("per chat GB",gb,"1e6 chats TB",gb*1e6/1e3)
# prefill cost of recompute 10800 tokens, 70B model: 2*N*T flops
Np=70e9;T=10800; fl=2*Np*T; print("recompute PFLOP",fl/1e15,"H100 s at 400 TFLOPs effective",fl/4e14)
# transfer time from host over PCIe 50GB/s of fp16-int8 cache
print("load GB",kv(T,b=1)*loc/1e9,"s at 25GB/s",kv(T,b=1)*loc/1e9/25)
print("== message cost: 1 message: input avg 4000 tokens uncached vs cached, output 80 tokens")
# decode 80 tokens at batch; cost per GPU-hour $2.5; tokens/s per GPU decoding aggregated batch 64: 
gpu=2.5/3600; dec_tps=3000; pf_tps=15000
for hit in (0,0.9,0.99):
    cost=gpu*((4000*(1-hit))/pf_tps+80/dec_tps); print(hit,"cost $ per msg",cost, "per 1M msgs",cost*1e6)
print("== J10 rebase offsets")
def shift(pos,edit):  # edit=(start,end,newlen) applied before pos
    s,e,n=edit
    return pos if pos<=s else (pos+(n-(e-s)) if pos>=e else s+n)
doc="0123456789"; user=(2,2,3)  # user typed 3 chars at 2
agent=(5,7,1) # agent replaces [5,7)
# apply user first then agent shifted
s2,e2=shift(agent[0],user),shift(agent[1],user); print(agent,"->",(s2,e2))
print("== J14 diligence cost")
docs=5000; pages=40; tok_page=550; D=pages*tok_page; Q=18; out_q=120
pin,pout,pc=3.0,15.0,0.3 # $/Mtok assumed: input, output, cached input
A=docs*(D*pin+Q*out_q*pout)/1e6            # one call all questions
B=docs*(D*pin+(Q-1)*D*pc+Q*out_q*pout)/1e6 # 18 calls, doc prefix cached after first
C=docs*Q*(D*pin+out_q*pout)/1e6
print("tokens/doc",D,"total Mtok",docs*D/1e6,"A",A,"B",B,"C",C)
for tps in (2e6,):  # tokens/s prefill capacity fleet
    print("prefill hours for 1 pass",docs*D/tps/3600,"x18 uncached",docs*D*18/tps/3600)
print("recall chain: retrieval .95 x extraction .9 x applicable-clause-in-chunk .97 =",.95*.9*.97)
print("== J20 QAT vs PTQ (4-bit demo)")
X=rng.normal(size=(2000,20)); w=rng.normal(size=20); w[0]=8.0; y=X@w+0.1*rng.normal(size=2000)
def fq(w,bits):
    qmax=2**(bits-1)-1; sc=np.abs(w).max()/qmax; return np.clip(np.round(w/sc),-qmax,qmax)*sc
wf=np.linalg.lstsq(X,y,rcond=None)[0]
for bits in (8,4):
    ptq=fq(wf,bits); e_ptq=np.mean((X@ptq-y)**2)
    wq=wf.copy()
    for it in range(3000):                 # STE: gradient at quantised weights applied to latent weights
        g=2*X.T@(X@fq(wq,bits)-y)/len(y); wq-=0.01*g
    print(bits,"fp",np.mean((X@wf-y)**2),"PTQ",e_ptq,"QAT",np.mean((X@fq(wq,bits)-y)**2))
print("== J21 persona attention mass")
P=300
for adv in (1.0,2.0):
    print(adv,[ (n,round(P*np.exp(adv)/(P*np.exp(adv)+n),3)) for n in (500,2000,8000,32000)])
print("== J22 decoding mask")
p_ban=0.2; print("KL of renormalised mask = -log(1-p)",-np.log(1-p_ban),"; reject-resample expected tries",1/(1-p_ban))
print("== J23 age replacement Weibull")
k,eta=3.0,400.; Cp,Cu=40.,250.
from math import gamma
Ts=np.arange(50,800,5.); 
def cost(T):
    tt=np.linspace(0,T,2001); S=np.exp(-(tt/eta)**k); E=np.trapz(S,tt); F=1-np.exp(-(T/eta)**k); return (Cp*(1-F)+Cu*F)/E
cs=np.array([cost(T) for T in Ts]); T0=Ts[cs.argmin()]
print("run-to-failure cost per day",Cu/(eta*gamma(1+1/k)),"MTTF",eta*gamma(1+1/k),"best age T",T0,"cost",cs.min())
# predictive: detect with prob d at lead L days before failure, then planned repair; else failure
for d in (0.5,0.8,0.9):
    cpm=(d*Cp+(1-d)*Cu)/(eta*gamma(1+1/k)); print(d,"predictive cost/day (ignores false alarms)",cpm)
print("== J24 ICD threshold")
for cfp,cfn in ((1,1),(5,1),(10,1)): print(cfp,cfn,cfp/(cfp+cfn))
print("== J27 note overlap")
import re
n1="Patient is a 58 year old man with type 2 diabetes presenting with three weeks of burning pain in both feet. Exam shows reduced monofilament sensation. Plan: start gabapentin 300 mg at night, check B12 and HbA1c, follow up in four weeks."
n2="58M, T2DM, c/o bilateral foot burning x3 wk. Decreased sensation to 10 g monofilament. Assessment: probable diabetic neuropathy. Start gabapentin 300 mg qhs. Labs: HbA1c, vitamin B12. RTC 4 weeks."
n3="Patient is a 58 year old man with type 2 diabetes presenting with three weeks of burning pain in both feet. Exam shows reduced monofilament sensation. Plan: start gabapentin 900 mg at night, check B12 and HbA1c, follow up in four weeks."
def toks(s): return re.findall(r"[a-z0-9]+",s.lower())
def f1(a,b):
    from collections import Counter
    A,B=Counter(toks(a)),Counter(toks(b)); o=sum((A&B).values()); p=o/sum(B.values()); r=o/sum(A.values()); return 2*p*r/(p+r)
print("human1 vs human2 unigram F1",round(f1(n1,n2),2),"; human1 vs wrong-dose copy",round(f1(n1,n3),2))
