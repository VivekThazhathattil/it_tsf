import numpy as np
rng=np.random.default_rng(0)
print("== min-p")
def softmax(z): e=np.exp(z-z.max()); return e/e.sum()
V=50
for name,z in [("peaked",np.r_[8.0,5.0,4.0,np.zeros(V-3)]),("flat",rng.normal(0,0.3,V))]:
    p=softmax(z); ps=np.sort(p)[::-1]
    cp=np.cumsum(ps); ktop=int(np.searchsorted(cp,0.9)+1)
    kmin=int((p>=0.1*p.max()).sum())
    print(name,"pmax",round(p.max(),3),"top-p0.9 size",ktop,"min-p0.1 size",kmin)
# temperature-scaled
z=np.r_[3.0,2.5,2.0,1.0,np.zeros(V-4)]
for T in [0.7,1.0,1.5,2.0]:
    p=softmax(z/T); ps=np.sort(p)[::-1]
    print("T",T,"pmax",round(p.max(),3),"top-p0.9",int(np.searchsorted(np.cumsum(ps),0.9)+1),"min-p0.1",int((p>=0.1*p.max()).sum()))
print("== PQ")
d=128;N=20000;M=8;K=256
# data with cluster structure
C=rng.normal(size=(200,d)); X=C[rng.integers(0,200,N)]+0.3*rng.normal(size=(N,d))
from scipy.cluster.vq import kmeans2
ds=d//M; cb=[];codes=np.zeros((N,M),int)
for m in range(M):
    c,l=kmeans2(X[:,m*ds:(m+1)*ds],K,minit='++',seed=1,iter=10); cb.append(c); codes[:,m]=l
Xh=np.hstack([cb[m][codes[:,m]] for m in range(M)])
print("mse rel",((X-Xh)**2).sum()/ (X**2).sum())
print("bytes raw",d*4,"pq",M, "ratio",d*4/M)
Q=C[rng.integers(0,200,100)]+0.3*rng.normal(size=(100,d))
tr=np.argsort(-(Q@X.T),1)[:,:10]
# ADC
rec=0;rec1=0
for i,q in enumerate(Q):
    tabs=np.stack([cb[m]@q[m*ds:(m+1)*ds] for m in range(M)])
    s=sum(tabs[m][codes[:,m]] for m in range(M))
    top=np.argsort(-s)[:100]
    rec+=len(set(top)&set(tr[i]))/10
    rec1+= tr[i][0] in top
print("recall10@100",rec/100,"top1 in top100",rec1/100)
print("flops exact",N*d,"adc",M*K*ds+N*M)
print("== SigLIP vs CLIP")
B=1024
print("pairs",B*B,"neg:pos",(B*B-B)/B)
b0=-np.log(B) ;print("init bias -log B",b0)
# at init with sims ~0, bias b=-10: sigmoid loss per-positive
t=10.0;b=-10.0
import math
sg=lambda x:1/(1+math.exp(-x))
L_pos=-math.log(sg(0*t+b*-1*-1)) if False else None
# z=+1 for pos: loss=-log sigmoid(z*(t*s+b)), s=0 -> -log sigmoid(b) (pos), neg: -log sigmoid(-b)
print("pos loss b=-10",-math.log(sg(-10)),"neg loss",-math.log(sg(10)), "total per batch",B*-math.log(sg(-10))+(B*B-B)*-math.log(sg(10)))
print("b=0: pos",math.log(2),"total",B*math.log(2)+(B*B-B)*math.log(2),"mean",B*B*math.log(2)/B/B)
print("b=-log B: total", B*-math.log(sg(-math.log(B)))+(B*B-B)*-math.log(sg(math.log(B))))
print("== warmup")
# Adam early update magnitude: with beta2=0.999, v_hat estimate from few samples has high variance
def adam_ratio(steps,n=200000):
    g=rng.normal(size=(n,steps)); b2=0.999;b1=0.9
    v=np.zeros(n);m=np.zeros(n)
    for t in range(steps):
        v=b2*v+(1-b2)*g[:,t]**2; m=b1*m+(1-b1)*g[:,t]
    vh=v/(1-b2**steps); mh=m/(1-b1**steps)
    return mh/np.sqrt(vh)
for s in [1,2,5,10,100,1000]:
    u=adam_ratio(s); print("step",s,"rms update",np.sqrt((u**2).mean()).round(3),"p99",np.percentile(abs(u),99).round(2))
# variance of effective lr 1/sqrt(vhat)
for s in [2,5,10,50,500]:
    g=rng.normal(size=(100000,s)); w=0.999**np.arange(s)[::-1]; vh=(w*g**2).sum(1)/w.sum()
    print("s",s,"std of 1/sqrt(vhat)/mean",(1/np.sqrt(vh)).std()/(1/np.sqrt(vh)).mean())
print("== RL mismatch")
# sampler p_s, trainer p_t differ by small logit noise; token-level ratio, sequence-level
V=100;L=1000
for sig in [0.01,0.05,0.1]:
    lr=[]
    for _ in range(2000):
        z=rng.normal(size=(L,V))*2
        pt=np.apply_along_axis(softmax,1,z); ps=np.apply_along_axis(softmax,1,z+sig*rng.normal(size=(L,V)))
        tok=np.array([rng.choice(V,p=p) for p in ps[:5]]) if False else None
        lr.append(0)
    break
def seq_stats(sig,L,n=400,V=100):
    out=[]
    for _ in range(n):
        z=rng.normal(size=(L,V))*2
        zs=z+sig*rng.normal(size=(L,V))
        ps=np.exp(zs-zs.max(1,keepdims=True)); ps/=ps.sum(1,keepdims=True)
        pt=np.exp(z-z.max(1,keepdims=True)); pt/=pt.sum(1,keepdims=True)
        idx=np.array([rng.choice(V,p=p) for p in ps])
        r=np.log(pt[np.arange(L),idx])-np.log(ps[np.arange(L),idx])
        out.append((r.max(),r.sum()))
    o=np.array(out);return o
for sig in [0.02,0.05,0.1]:
    for L in [100,2000]:
        o=seq_stats(sig,L,n=100)
        print("sig",sig,"L",L,"tokenratio max mean",np.exp(o[:,0]).mean().round(3),"seq log-ratio mean/std",o[:,1].mean().round(3),o[:,1].std().round(3),"seq ratio median",np.median(np.exp(o[:,1])).round(3))
print("== Muon")
G=rng.normal(size=(256,64))*np.r_[np.logspace(0,-3,64)]  # ill-conditioned
U,S,Vt=np.linalg.svd(G,full_matrices=False)
print("cond",S[0]/S[-1])
a,b,c=3.4445,-4.7750,2.0315
X=G/np.linalg.norm(G)
for i in range(6):
    s=np.linalg.svd(X,compute_uv=False)
    print(i,"sv min/max",s.min().round(3),s.max().round(3))
    A=X.T@X; X=a*X+b*X@A+c*X@A@A
exact=U@Vt
print("dist to polar",np.linalg.norm(X-exact)/np.linalg.norm(exact))
# classical NS
X=G/np.linalg.norm(G,2)
for i in range(10):
    X=1.5*X-0.5*X@X.T@X if False else 1.5*X-0.5*X@(X.T@X)
s=np.linalg.svd(X,compute_uv=False);print("classical NS10 sv min,max",s.min(),s.max())
print("update flops 3 iters (m,n)=(4096,4096):",3*3*2*4096**3/1e9,"GFLOP; params",4096**2/1e6,"M")
print("== router ceiling")
# two models, acc a1,a2, correlation
n=200000
for rho in [0.0,0.5,0.8]:
    z=rng.normal(size=n); e1=rho**.5*z+(1-rho)**.5*rng.normal(size=n); e2=rho**.5*z+(1-rho)**.5*rng.normal(size=n)
    # difficulty threshold
    ok1=e1<np.quantile(e1,0.7); ok2=e2<np.quantile(e2,0.85)
    print("rho",rho,"acc small",ok1.mean().round(3),"big",ok2.mean().round(3),"oracle",(ok1|ok2).mean().round(3))
# router with noisy signal
print("== reversal")
