# aqd verification part 4: corrected simulations (retry storm, token limiter, Young-Daly exact)
import numpy as np, math
from scipy.optimize import minimize_scalar
def storm(N,cap,policy,base=0.1,slot=0.1,seed=0,maxslots=3000):
    r=np.random.default_rng(seed); att=np.zeros(N,int); sched={0:list(range(N))}; load=[]; done=0; s=0
    while done<N and s<maxslots:
        reqs=sched.pop(s,[])
        load.append(len(reqs))
        if reqs:
            r.shuffle(reqs); ok,fail=reqs[:cap],reqs[cap:]; done+=len(ok)
            for i in fail:
                att[i]+=1; a=att[i]
                if policy=="fixed": d=0.2
                elif policy=="exp": d=min(base*2**a,6.4)
                else: d=r.uniform(0,min(base*2**a,6.4))
                sched.setdefault(s+max(1,int(round(d/slot))),[]).append(i)
        s+=1
    load=np.array(load); return dict(slots_to_clear=s,total_requests_seen=int(load.sum()),peak=int(load.max()),after0_peak=int(load[1:].max()) if len(load)>1 else 0,mean_attempts=float(att.mean()+1))
for pol in ("fixed","exp","jitter"): print(pol,storm(2000,100,pol))
# token limiter
def limiter(policy,R=1000.0,cap=3000.0,lam=2.0,T=3600,maxtok=4000,seed=7):
    r=np.random.default_rng(seed); t=0; tok=cap; last=0; events=[]; 
    admitted=0;rej=0;actual_sum=0;comp=[]  # (time, adjustment)
    import heapq
    while t<T:
        t+=r.exponential(1/lam)
        while comp and comp[0][0]<=t:
            ct,adj=heapq.heappop(comp); tok=min(cap,tok+adj) if adj>0 else tok+adj
        tok=min(cap,tok+(t-last)*R) if tok<cap else cap; last=t
        prompt=int(r.lognormal(np.log(400),0.7))+1; out=int(min(maxtok,r.lognormal(np.log(500),0.8)))+1; actual=prompt+out
        if policy=="reserve": need=prompt+maxtok; ok=tok>=need
        elif policy=="estimate": need=prompt+400; ok=tok>0   # admit while balance positive; true-up allowed to go negative
        if ok:
            tok-=need; admitted+=1; actual_sum+=actual
            dur=out/50.0; heapq.heappush(comp,(t+dur,need-actual))   # refund (or extra debit)
        else: rej+=1
    return admitted,rej,actual_sum/T
for pol in ("reserve","estimate"): print(pol,"cap 8000 admitted,rejected,actual tokens/s",limiter(pol,cap=8000.0),"limit 1000 tok/s")
print("offered tokens/s",2*(np.exp(np.log(400)+0.49**2*1.0*0.5*0+0)+0))
rr=np.random.default_rng(1); print("mean prompt",np.mean(np.exp(np.log(400)+0.7*rr.standard_normal(10**6))),"mean out",np.mean(np.minimum(4000,np.exp(np.log(500)+0.8*rr.standard_normal(10**6)))))
# Young-Daly exact
M=3600.0;C=120;R=600
f=lambda T:-T/((M+R)*(math.exp((T+C)/M)-1))
o=minimize_scalar(f,bounds=(10,5000),method='bounded'); print("exact optimum T",o.x,"goodput",-o.fun)
for T in (300,600,929,1800,3600): print(T,"exact goodput",-f(T))
for N2 in (10000,50000,100000):
    M2=50000.0/N2*3600; f2=lambda T:-T/((M2+R)*(math.exp((T+C)/M2)-1)); o2=minimize_scalar(f2,bounds=(10,20000),method='bounded')
    print("N",N2,"MTBF min",M2/60,"YD T*",math.sqrt(2*C*M2),"exact opt",o2.x,"goodput",-o2.fun)
# faster checkpoint
for C2 in (120,30,10):
    f3=lambda T:-T/((M+R)*(math.exp((T+C2)/M)-1)); o3=minimize_scalar(f3,bounds=(1,5000),method='bounded'); print("C",C2,"opt T",o3.x,"goodput",-o3.fun)
# GQA / quick check constrained decoding
print("== constrained decoding toy")
# language: strings over {a,b,$}; valid = exactly 'ab$' or 'b$' ... toy: valid outputs must be 'a' repeated 1..2 then 'b' then '$'
# LM: unconstrained next-char probabilities (not aware of grammar)
import itertools
LM={ '':{'a':0.5,'b':0.4,'$':0.1}, 'a':{'a':0.2,'b':0.2,'$':0.6}, 'aa':{'a':0.4,'b':0.1,'$':0.5},'b':{'a':0.3,'b':0.3,'$':0.4},'ab':{'$':1.0,'a':0.0,'b':0.0},'aab':{'$':1.0,'a':0.0,'b':0.0}}
valid_strings=['ab$','aab$','b$']  # valid grammar: a{0,2} b $
def seqprob(s):
    p=1;pre=''
    for ch in s: p*=LM[pre][ch]; pre+=ch
    return p
Z=sum(seqprob(s) for s in valid_strings)
print("P(valid) unconstrained",Z,{s:seqprob(s) for s in valid_strings})
cond={s:seqprob(s)/Z for s in valid_strings}; print("true conditional given valid",cond)
# token-level masking (renormalise over grammar-allowed next chars)
allowed={'':'ab','a':'ab','aa':'b','b':'$','ab':'$','aab':'$'}
def masked(s):
    p=1;pre=''
    for ch in s:
        al=allowed[pre]; z=sum(LM[pre][c] for c in al); p*=LM[pre][ch]/z; pre+=ch
    return p
print("token-masked",{s:round(masked(s),4) for s in valid_strings},"sum",sum(masked(s) for s in valid_strings))
