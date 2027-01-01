import numpy as np, math, re
from scipy import stats
rng=np.random.default_rng(0)
def unit(x): return x/np.linalg.norm(x,axis=-1,keepdims=True)
print("== McNemar sample size")
za,zb=1.96,0.8416
for pd,dl in [(0.10,0.03),(0.10,0.05),(0.2,0.03)]:
    print("discordant %.2f diff %.2f: n=%d"%(pd,dl,math.ceil((za*math.sqrt(pd)+zb*math.sqrt(pd-dl*dl))**2/dl**2)))
# simulate power at n=2400
n=2400;pd,dl=0.10,0.03; b=(pd+dl)/2; c=(pd-dl)/2; rej=0
for _ in range(2000):
    x=rng.multinomial(n,[b,c,1-pd]); B,C=x[0],x[1]
    p=stats.binomtest(B,B+C,0.5).pvalue; rej+=p<0.05
print("simulated power at n=2400:",rej/2000)
print("== selection bias across 24 orderings (true acc 0.80, n=100 test items)")
mx=[];
for _ in range(5000): a=rng.binomial(100,0.8,24)/100; mx.append(a.max())
print("mean max over 24 equal prompts %.3f (true 0.80), SE single %.3f"%(np.mean(mx),math.sqrt(.8*.2/100)))
# re-evaluate chosen on fresh set
print("fresh-set accuracy of chosen = 0.80 by construction")
print("== constrained decoding toy")
# grammar: output must be {"a":<digits>} over vocab
vocab=['{','"a"',':','0','1','2','}','"b"',',','x','yes','eos']
# DFA states: 0 expect '{' ,1 expect '"a"',2 expect ':',3 expect digit,4 digit or '}',5 expect eos
allowed={0:{'{'},1:{'"a"'},2:{':'},3:{'0','1','2'},4:{'0','1','2','}'},5:{'eos'}}
nxt={0:lambda t:1,1:lambda t:2,2:lambda t:3,3:lambda t:4,4:lambda t:5 if t=='}' else 4,5:lambda t:5}
def run(constrained,T=1.0,L=None):
    s=0;out=[];lp=0
    for _ in range(8):
        lg=rng.normal(size=len(vocab))*T; 
        if constrained: m=np.array([t in allowed[s] for t in vocab]); lg=np.where(m,lg,-np.inf)
        p=np.exp(lg-lg.max());p/=p.sum(); i=rng.choice(len(vocab),p=p); t=vocab[i]
        if not constrained and t not in allowed[s]: return False
        out.append(t); s=nxt[s](t)
        if s==5: return True
    return False
for T in [1,2]:
    print("temp scale",T,"unconstrained valid rate %.4f"%np.mean([run(False,T) for _ in range(20000)]),"constrained valid %.4f"%np.mean([run(True,T) for _ in range(2000)]))
print("per-token valid prob p over 20 tokens:",[round(p**20,3) for p in [0.99,0.98,0.95]])
print("retry: expected calls 1/p_valid; for 0.82 -> %.2f"%(1/0.82))
print("== prompt chain reliability")
for p,k in [(0.95,5),(0.95,10),(0.9,5)]:
    print("p=%.2f steps=%d success %.3f"%(p,k,p**k), end=" ; ")
    for d,r in [(0.9,1),(0.9,2)]:
        # per step: success prob after up to r retries where failures detected with prob d (undetected failures pass through as failures)
        q=(p+(1-p)*(1-d)) if False else None
        fail=1-p; ok=p; tot_ok=ok; pend=fail*d  # detected failures retried
        undetected_fail=fail*(1-d)
        succ=ok
        for _ in range(r): succ+=pend*ok; undetected_fail+=pend*fail*(1-d); pend=pend*fail*d
        print("detect %.1f retries %d: step success %.4f chain %.3f"%(d,r,succ,succ**k),end=" ; ")
    print()
print("== multi-turn tokens")
S,u,a,T=1500,100,300,20
nocache=sum(S+t*(u+a)+u for t in range(T)); cache=S+T*(u+a)
print("no cache total prefill tokens over %d turns: %d; with prefix cache (new tokens only): %d; ratio %.1f"%(T,nocache,cache,nocache/cache))
print("summarise-every-10-turns: context stays <= S+10*(u+a)+summary(300)=",S+10*(u+a)+300)
print("== multilingual UTF-8 bytes")
for n,t in [("en","The pump is not working."),("fr","La pompe ne fonctionne pas."),("hi","पंप काम नहीं कर रहा है।"),("ko","펌프가 작동하지 않습니다."),("ar","المضخة لا تعمل.")]:
    print(n,"chars",len(t),"bytes",len(t.encode()),"bytes/char %.2f"%(len(t.encode())/len(t)))
print("== best-of-n with verifier (p=0.35 per sample, 10 samples)")
p=0.35;n=10
def trial(tpr,fpr):
    cor=rng.random(n)<p; acc=np.where(cor,rng.random(n)<tpr,rng.random(n)<fpr)
    if acc.any(): pick=rng.choice(np.where(acc)[0]); return cor[pick]
    return cor[rng.integers(n)]
for tpr,fpr in [(0.9,0.1),(0.8,0.3),(0.6,0.5),(0.5,0.5)]:
    print("verifier TPR %.1f FPR %.1f: accuracy %.3f"%(tpr,fpr,np.mean([trial(tpr,fpr) for _ in range(20000)])))
print("oracle pass@10 = %.3f ; single = 0.35"%(1-(1-p)**n))
# majority vote with answer diversity: correct answer prob .35, wrong answers spread over 8 options
def mv():
    ans=np.where(rng.random(n)<p,0,rng.integers(1,9,n)); return np.bincount(ans).argmax()==0
print("majority vote with wrong answers spread over 8 options: %.3f"%np.mean([mv() for _ in range(20000)]))
print("== injection compounding")
for p_,N in [(0.01,100),(0.001,1000),(0.05,50)]: print("per-attempt success",p_,"attempts",N,"P(at least one)=%.3f"%(1-(1-p_)**N))
for f,k in [(0.001,10),(0.01,10),(0.01,50)]: print("poison fraction",f,"k retrieved",k,"P(>=1 poisoned)=%.3f"%(1-(1-f)**k))
