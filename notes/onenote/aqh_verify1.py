# aqh verification part 1: MoE variants, MTP, router code, GLM masks, cost estimates, dense-vs-MoE decode
import numpy as np, math
from math import comb
rng=np.random.default_rng(0)
print("== S1 DeepSeekMoE combinatorics")
print("top2 of 8:",comb(8,2),"top8 of 32:",comb(32,8),"2 shared + 6 of 30:",comb(30,6))
d=4096;dff=14336
base=8*3*d*dff; fine=32*3*d*(dff//4); print("params/layer base",base/1e6,"fine",fine/1e6,"active base",2*3*d*dff/1e6,"fine",8*3*d*(dff//4)/1e6)
print("V3-style 1 shared + 8 of 256:",comb(256,8))
print("== S2 aux-loss-free bias balancing")
E,k,T=16,2,4096
pop=rng.normal(0,0.8,E)
def route(bias,u):
    sc=u+bias; idx=np.argsort(-sc,1)[:,:k]; return idx
def run(gamma,steps=300):
    bias=np.zeros(E); hist=[]
    for s in range(steps):
        u=pop+rng.normal(0,1,(T,E))
        idx=route(bias,u); load=np.bincount(idx.ravel(),minlength=E)/ (T*k)
        sel=np.take_along_axis(u,idx,1).mean()
        hist.append((load.max()*E,sel))
        bias-=gamma*np.sign(load-1/E)
    return hist,bias
h0,_=run(0.0,5); print("no balance: maxload/mean",h0[-1][0],"mean selected utility",h0[-1][1])
for g in [0.001,0.01,0.05]:
    h,b=run(g); print("gamma",g,"maxload/mean at 0,10,50,299:",[round(h[i][0],2) for i in (0,10,50,299)],"utility",round(np.mean([x[1] for x in h[-20:]]),3),"bias range",round(b.min(),2),round(b.max(),2))
# perfectly balanced oracle loss: utility with exactly equal loads (greedy assignment ignoring) - approximated by gamma run end
print("== S3 MTP expected tokens/step")
for a in [0.6,0.85,0.9]:
    for kk in [1,2,4]:
        th=(1-a**(kk+1))/(1-a)
        # Monte Carlo
        n=200000; cnt=0
        for _ in range(n):
            acc=0
            while acc<kk and rng.random()<a: acc+=1
            cnt+=acc+1
        print(a,kk,round(th,3),round(cnt/n,3))
for a,kk,ov in [(0.85,1,0.05),(0.85,1,0.15),(0.6,1,0.15)]:
    th=(1-a**(kk+1))/(1-a); print("speedup a",a,"overhead",ov,round(th/(1+ov),3))
print("== S4 router")
def moe_naive(x,Wr,experts,shared,k):
    out=np.zeros_like(x)
    for t in range(len(x)):
        lg=x[t]@Wr; p=np.exp(lg-lg.max()); p/=p.sum(); top=np.argsort(-p)[:k]; g=p[top]/p[top].sum()
        for gi,e in zip(g,top): out[t]+=gi*np.tanh(x[t]@experts[e])
        out[t]+=np.tanh(x[t]@shared)
    return out
def moe_fast(x,Wr,experts,shared,k,cap=None):
    T=len(x);E=Wr.shape[1]
    lg=x@Wr; lg-=lg.max(1,keepdims=True); p=np.exp(lg); p/=p.sum(1,keepdims=True)
    top=np.argpartition(-p,k-1,axis=1)[:,:k]; g=np.take_along_axis(p,top,1); g/=g.sum(1,keepdims=True)
    flat_e=top.ravel(); flat_t=np.repeat(np.arange(T),k); flat_g=g.ravel()
    order=np.argsort(flat_e,kind="stable"); fe,ft,fg=flat_e[order],flat_t[order],flat_g[order]
    starts=np.searchsorted(fe,np.arange(E+1)); out=np.tanh(x@shared); dropped=0
    for e in range(E):
        s,t=starts[e],starts[e+1]
        if cap is not None and t-s>cap: dropped+=t-s-cap; t=s+cap
        if t>s: np.add.at(out,ft[s:t],fg[s:t,None]*np.tanh(x[ft[s:t]]@experts[e]))
    return out,dropped
T,d,E,k=64,16,8,2
x=rng.normal(size=(T,d)); Wr=rng.normal(size=(d,E)); ex=rng.normal(size=(E,d,d))/4; sh=rng.normal(size=(d,d))/4
print("max err",np.abs(moe_naive(x,Wr,ex,sh,k)-moe_fast(x,Wr,ex,sh,k)[0]).max())
Wr2=Wr.copy(); Wr2[:,0]+=1.5
_,dr=moe_fast(x,Wr2,ex,sh,k,cap=int(1.25*T*k/E)); print("capacity",int(1.25*T*k/E),"dropped assignments",dr,"of",T*k)
print("== S5 GLM masks")
toks=list("x1 x2 x3 x4 x5 x6".split()); spans=[(2,3),(5,5)]  # 1-indexed inclusive positions masked
n=6; A=[];posA=[]
masked=set(); 
for a,b in spans: masked|=set(range(a,b+1))
partA=[];pos1=[];pos2=[]
i=1;cnt=0
for j in range(1,n+1):
    if j in masked:
        if j==spans[0][0] or j==spans[1][0]: partA.append("[M]");pos1.append(j);pos2.append(0)
    else: partA.append(f"x{j}");pos1.append(j);pos2.append(0)
print(partA,pos1)
# part B
partB=[];p1=[];p2=[]
order=[0,1]  # random span order
mp={}
for si,(a,b) in enumerate(spans):
    mp[si]=(partA.index("[M]") if si==0 else len(partA)-1-partA[::-1].index("[M]")+0)
mpos=[i+1 for i,t in enumerate(partA) if t=="[M]"]
for si,(a,b) in enumerate(spans):
    seq=["[S]"]+[f"x{j}" for j in range(a,b+1)]
    partB+=seq;p1+=[mpos[si]]*len(seq);p2+=list(range(1,len(seq)+1))
print(partB,p1,p2)
L=len(partA)+len(partB);M=np.zeros((L,L),int);nA=len(partA)
M[:, :nA]=1  # everyone sees part A
for q in range(nA,L):
    for kx in range(nA,q+1):
        # span-level: see own span prefix, and earlier spans (order 0 then 1)
        M[q,kx]=1
M[:nA,nA:]=0
print(M)
print("== S9 cost")
H800=989e12
for name,N,D,gh in [("V3-like active 37B",37e9,14.8e12,2.788e6),("Llama-3 405B dense",405e9,15e12,30.84e6)]:
    F=6*N*D; ef=F/(gh*3600); print(name,"FLOPs %.2e"%F,"eff per GPU TFLOPs %.0f"%(ef/1e12),"MFU vs 989T %.2f"%(ef/H800),"vs 1979T %.2f"%(ef/1979e12),"cost at $2: %.1fM"%(gh*2/1e6))
print("FLOP ratio",6*405e9*15e12/(6*37e9*14.8e12),"GPU-hour ratio",30.84/2.788)
print("== S8 dense vs MoE decode")
E_,k_=128,8; tot=30e9; nonexp=1.5e9; exp_=tot-nonexp; act=nonexp+exp_*k_/E_; print("active %.2fB"%(act/1e9))
BW=3.35e12; PF=989e12*0.5; Dn=32e9
print("B, touched experts, dense ms, moe ms, dense tok/s, moe tok/s")
for B in [1,2,4,8,16,32,64,128,256,512,1024]:
    touched=E_*(1-(1-k_/E_)**B); bytesM=2*(nonexp+exp_*touched/E_); bytesD=2*Dn
    tD=max(bytesD/BW,2*Dn*B/PF); tM=max(bytesM/BW,2*act*B/PF)
    print(B,round(touched,1),round(tD*1e3,2),round(tM*1e3,2),round(B/tD),round(B/tM))
print("compute-bound batch dense",2*Dn*0+ (2*Dn/BW)/(2*Dn/PF),"moe at all experts",(2*tot/BW)/(2*act/PF))
