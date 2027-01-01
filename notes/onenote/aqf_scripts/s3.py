import numpy as np, collections
rng=np.random.default_rng(7)
# token-bucket on LLM tokens: limit 100k tokens/min; requests: input 1000 tok, output actual ~Exp(mean 300) capped 4096, max_tokens=4096
def run(policy,limit=100_000,minutes=10,lam=6.0):
    rate=limit/60; cap=limit; tok=cap; t=0; adm=0; rej=0; billed=0
    while t<minutes*60:
        dt=rng.exponential(1/lam); t+=dt; tok=min(cap,tok+rate*dt)
        out=min(int(rng.exponential(300))+1,4096); inp=1000
        need=inp+(4096 if policy=='reserve_max' else 300 if policy=='reserve_mean' else 0)
        if tok>=need:
            adm+=1; actual=inp+out
            tok-= need if policy!='reserve_max' else need
            if policy=='reserve_max': tok+=need-actual     # reconcile after completion
            elif policy=='reserve_mean': tok+=need-actual
            else: tok-=out
            billed+=actual
        else: rej+=1
    return adm/(adm+rej),billed/(minutes*60)*60
for p in ['reserve_max','reserve_mean','charge_after']:
    print('T1',p,run(p))
print('T1 ideal admit rate = 100000/ (1000+300) per min =',100000/1300)
# deficit round robin vs FIFO with noisy neighbour
def sim(fair,T=20000):
    # tenant A offers 10x, B,C normal; server serves 1 job per tick; job cost 1
    q={'A':collections.deque(),'B':collections.deque(),'C':collections.deque()}; wait={'A':[],'B':[],'C':[]}; fifo=collections.deque(); rr=['A','B','C']; i=0
    for t in range(T):
        for k,rate in [('A',0.8),('B',0.08),('C',0.08)]:
            if rng.random()<rate:
                q[k].append(t); fifo.append((k,t))
        if fair:
            for _ in range(3):
                k=rr[i%3]; i+=1
                if q[k]: wait[k].append(t-q[k].popleft()); break
        else:
            if fifo:
                k,t0=fifo.popleft(); q[k].popleft(); wait[k].append(t-t0)
    return {k:(round(np.mean(v),1),round(np.percentile(v,99),1)) for k,v in wait.items() if v}
print('T2 FIFO',sim(False)); print('T2 round-robin',sim(True))
# propagation delay
print('T3 fibre 200 km/ms: NY-London 5570 km RTT ms',2*5570/200,'Mumbai-Frankfurt 6600km',2*6600/200)
