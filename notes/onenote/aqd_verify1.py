# aqd verification part 1: serving numbers (scratch computations behind aqd.tex)
import numpy as np, math
rng=np.random.default_rng(1)
print("== A continuous vs static batching")
B=32; n=20000
L=np.minimum(np.maximum(rng.lognormal(np.log(150),0.9,n).astype(int)+1,1),2000)
print("mean len",L.mean(),"max",L.max())
# static: groups of B run until longest finishes
st_steps=sum(L[i:i+B].max() for i in range(0,n,B)); st_tok=L.sum()
print("static slot-steps",st_steps*B,"tokens",st_tok,"util",st_tok/(st_steps*B))
# continuous: each step, every slot busy while queue non-empty (ideal): steps ~ tokens/B
print("continuous util ~1 (ideal), throughput gain",(st_steps*B)/st_tok)
# actual event sim
import heapq
rem=list(L); q=list(range(n)); slots=[]; steps=0
active=[]
qi=0
while qi<n or active:
    while len(active)<B and qi<n: active.append(L[qi]); qi+=1
    steps+=1
    active=[a-1 for a in active if a-1>0]
print("continuous steps",steps,"util",st_tok/(steps*B))
print("== B paged attention")
kv_tok=2*80*8*128*2
print("KV bytes/token 70B GQA fp16",kv_tok,kv_tok/1024,"KiB")
prompt=rng.lognormal(np.log(500),0.8,n).astype(int)+1; out=L
tot=prompt+out
Lmax=4096; tot=np.minimum(tot,Lmax)
print("mean actual tokens",tot.mean(),"reserve-max util",tot.mean()/Lmax)
for bs in (16,32,128):
    alloc=np.ceil(tot/bs)*bs
    print("block",bs,"util",tot.sum()/alloc.sum(),"waste mean",(alloc-tot).mean())
budget=40e9
print("seqs fit budget 40GB reserve-max",budget/(Lmax*kv_tok),"paged",budget/(tot.mean()*kv_tok*1.0))
print("== C speculative decoding")
V=6
def spec_check(trials=400000):
    p=rng.dirichlet(np.ones(V)*0.7); q=rng.dirichlet(np.ones(V)*0.7)
    x=rng.choice(V,size=trials,p=q)
    acc=rng.random(trials)<np.minimum(1,p[x]/q[x])
    res=np.where(acc,x,-1)
    resid=np.maximum(p-q,0); resid/=resid.sum()
    rej=~acc
    res[rej]=rng.choice(V,size=rej.sum(),p=resid)
    emp=np.bincount(res,minlength=V)/trials
    return p,emp,np.minimum(p,q).sum(),acc.mean()
p,emp,alpha,accm=spec_check()
print("p",p.round(4));print("emp",emp.round(4));print("alpha=sum min",alpha,"acc rate",accm,"max dev",abs(p-emp).max())
for a in (0.6,0.8,0.9):
    for g in (3,5):
        E=(1-a**(g+1))/(1-a)
        for c in (0.05,0.1):
            print("alpha",a,"gamma",g,"c",c,"E tokens",round(E,3),"speedup",round(E/(1+c*g),3))
# simulate E
def simE(a,g,N=200000):
    k=0;t=0
    for _ in range(N):
        m=0
        while m<g and rng.random()<a: m+=1
        t+=m+1
    return t/N
print("sim E a=.8 g=5",simE(0.8,5),(1-0.8**6)/0.2)
# optimal gamma
a=0.8;c=0.1
print("best gamma",max(range(1,20),key=lambda g:((1-a**(g+1))/(1-a))/(1+c*g)))
print("== D prefix cache multi-turn")
S=2000;u=150;ans=300
for T in (5,20):
    no=sum(S+k*(u+ans)+u for k in range(T)); yes=S+sum(u+(ans if k>0 else 0) for k in range(T))
    print("turns",T,"prefill tokens no cache",no,"with cache",yes,"ratio",no/yes)
print("== E chunked prefill")
t0=7e9*2/3.35e12; c=14e9/ (400e12)
print("t0 ms",t0*1e3,"per token ms",c*1e3)
P=8000
print("unchunked stall ms",(t0+P*c)*1e3)
for ch in (256,512,1024,2048):
    step=t0+ch*c+0; print("chunk",ch,"step ms",step*1e3,"steps",math.ceil(P/ch),"prefill finish ms",math.ceil(P/ch)*step*1e3)
print("== F disaggregation")
kv=8000*kv_tok; print("KV bytes 8k",kv/1e9,"GB")
for name,bw in (("400Gb/s NIC",50e9),("NVLink 450",450e9),("PCIe5 x16",50e9)):
    print(name,"transfer ms",kv/bw*1e3)
pf=2*70e9*8000/400e12; print("prefill time 70B 8k s (400 TFLOP/s eff)",pf)
print("== H 70B memory")
W=70e9
print("fp16 GB",W*2/1e9,"GiB",W*2/2**30,"fp8",W/1e9)
for s in (4096,32768,131072):
    print("ctx",s,"KV GB per seq GQA",s*kv_tok/1e9,"MHA-equivalent 64 heads",s*2*80*64*128*2/1e9)
print("H100 80GB=",80e9/1e9,"free after fp8 weights",80-70)
print("== roofline")
bw=3.35e12; fl=989e12
print("ridge flop/byte",fl/bw)
for name,bytes_ in (("fp16 140GB 2xGPU",140e9),("fp8 70GB 1 GPU",70e9),("int4 35GB",35e9)):
    ngpu=2 if "2x" in name else 1
    print(name,"tokens/s upper bound",ngpu*bw/bytes_,"ms/token",bytes_/(ngpu*bw)*1e3)
print("== I TTFT/TPOT")
# 70B fp8 on 2 GPUs TP2: weights 70GB, KV 0.33MB per token * ctx 2000 per seq
ctx=2000; tw=70e9/(2*bw)
for Bq in (1,8,32,64,128,256):
    tk=Bq*ctx*kv_tok/(2*bw); tcomp=2*70e9*Bq/(2*fl*0.5)
    step=max(tw+tk,tcomp)
    print("B",Bq,"step ms",round(step*1e3,1),"tok/s",round(Bq/step),"per-user tok/s",round(1/step,1))
print("== J TP communication")
d=8192;Ls=80
for p in (8,):
  for tokens in (1,8192):
    size=tokens*d*2; vol=2*(p-1)/p*size
    print("tokens",tokens,"allreduce size MB",size/1e6,"ring vol MB per GPU",vol/1e6,"per forward (160 ar) GB",160*vol/1e9)
    for name,bwl in (("NVLink 450GB/s",450e9),("IB 50GB/s",50e9)):
        print("  ",name,"time ms",160*vol/bwl*1e3, "+latency 160*10us",1.6)
print("compute prefill per GPU s (TP8)",2*70e9*8192/(8*400e12))
print("== Q long context")
d=8192;Lr=80
for s in (8192,131072,1_000_000):
    lin=2*70e9*s; att=4*Lr*d*s*s/2
    print("s",s,"linear PFLOP",lin/1e15,"attention PFLOP",att/1e15,"ratio",att/lin,"time on 8 GPUs @400TF eff s",(lin+att)/(8*400e12),"KV GB",s*kv_tok/1e9)
print("crossover s=12d",12*d)
print("== S on-device")
Wb=3e9*4.5/8; print("3B 4.5bpw GB",Wb/1e9)
kv3=2*28*8*128*2; print("KV/token 3B",kv3,"at 4k MB",kv3*4096/2**20,"int8",kv3*4096/2**21)
for bwp in (30e9,60e9): print("phone bw",bwp/1e9,"decode tok/s bound",bwp/Wb)
for ops in (20e12,35e12):
    print("ops",ops/1e12,"1000-token prefill s at 50% util",2*3e9*1000/(ops*0.5))
print("load 1.7GB from flash at 1,2 GB/s",Wb/1e9/1,Wb/1e9/2)
