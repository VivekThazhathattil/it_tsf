# aqd verification part 5: priority scheduling (strict vs FCFS vs aging), 1 server non-preemptive
import numpy as np, heapq
def sim(policy,lam_i=0.55,lam_b=0.3,T=200000,aging=0.0,seed=3):
    r=np.random.default_rng(seed); ev=[]
    t=0
    for lam,cls in ((lam_i,0),(lam_b,1)):
        tt=0
        while tt<T:
            tt+=r.exponential(1/lam); ev.append((tt,cls,r.exponential(1.0)))
    ev.sort(); q=[]; now=0; i=0; waits=[[],[]]
    while i<len(ev) or q:
        if not q and now<ev[i][0]: now=ev[i][0]
        while i<len(ev) and ev[i][0]<=now: q.append(ev[i]); i+=1
        if not q: continue
        if policy=="fcfs": k=0
        elif policy=="strict": k=min(range(len(q)),key=lambda j:(q[j][1],q[j][0]))
        else: k=min(range(len(q)),key=lambda j:q[j][1]*1.0-aging*(now-q[j][0]))  # aging: priority improves with wait
        a,c,s=q.pop(k); waits[c].append(now-a); now+=s
    return [ (np.mean(w),np.percentile(w,99)) for w in waits]
for pol,ag in (("fcfs",0),("strict",0),("aging",0.05),("aging",0.2)):
    print(pol,ag,[(round(m,2),round(p,1)) for m,p in sim(pol,aging=ag)])
print("util",0.55+0.3)
