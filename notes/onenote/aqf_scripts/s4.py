import numpy as np, heapq
rng=np.random.default_rng(8)
def run(policy,limit=100_000,secs=1200,lam=1.5):
    rate=limit/60; tok=limit; t=0; adm=rej=0; pend=[]; billed=0
    while t<secs:
        dt=rng.exponential(1/lam); t+=dt
        tok=min(limit,tok+rate*dt)
        while pend and pend[0][0]<=t:                      # completed: refund unused reservation
            _,refund=heapq.heappop(pend); tok+=refund
        inp=1000; out=min(int(rng.exponential(300))+1,4096)
        res=inp+(4096 if policy=='max' else 300 if policy=='mean' else 0)
        if tok>=res:
            adm+=1; tok-=res; billed+=inp+out
            heapq.heappush(pend,(t+out/50+0.5,res-(inp+out)))
        else: rej+=1
    return round(adm/(adm+rej),3), round(billed/secs*60)
for p in ['max','mean','after']: print(p,run(p),'(admit fraction, tokens/min used)')
