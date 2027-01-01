import numpy as np, hashlib
rng=np.random.default_rng(1)
print("== CDC vs fixed chunks")
data=rng.integers(0,256,4_000_000,dtype=np.uint8).tobytes()
edit=data[:1000]+rng.integers(0,256,100,dtype=np.uint8).tobytes()+data[1000:]   # insert 100 bytes near start
def fixed(b,sz=64*1024): return [hashlib.sha1(b[i:i+sz]).digest() for i in range(0,len(b),sz)]
def cdc(b,mask=(1<<16)-1,mn=8192,mx=262144):
    a=np.frombuffer(b,dtype=np.uint8).astype(np.uint64); W=48
    # rolling hash: sum of a[i]*P^(W-1-k) via polynomial, computed by cumulative trick mod 2^64
    P=np.uint64(1000003); n=len(a); h=np.zeros(n,dtype=np.uint64)
    pw=np.ones(W,dtype=np.uint64)
    for k in range(1,W): pw[k]=pw[k-1]*P
    h=np.zeros(n,dtype=np.uint64)
    for k in range(W): h[W:]+=a[W-k:n-k]*pw[k]
    cuts=[];last=0
    cand=np.where((h&np.uint64(mask))==0)[0]
    for c in cand:
        if c-last>=mn: cuts.append(int(c)); last=int(c)
        if len(cuts)>10**6: break
    # enforce max
    out=[];prev=0
    for c in cuts+[n]:
        while c-prev>mx: out.append(prev+mx); prev+=mx
        out.append(c); prev=c
    ch=[];s=0
    for e in out:
        ch.append(hashlib.sha1(b[s:e]).digest()); s=e
    return ch
for name,f in (("fixed 64KiB",fixed),("CDC ~64KiB avg",cdc)):
    A=f(data);B=f(edit); sa=set(A); new=sum(1 for x in B if x not in sa)
    print(name,"chunks",len(A),len(B),"new chunks in edited file",new,"fraction",round(new/len(B),3))
print("== scaling efficiency")
# ring all-reduce time for gradients: 2(p-1)/p * S/B ; assumed S=16 GB bf16 grads of 8B model, B per-node bus
S=16e9
for B_ in (50e9,25e9,12.5e9):   # bytes/s effective inter-node per GPU (400/200/100 Gb/s)
    for p in (8,64): print("B",B_/1e9,"GB/s p",p,"t_comm",round(2*(p-1)/p*S/B_,3),"s")
tc=0.9
for t in (0.2,0.5,0.8,1.1):
    print("t_comm",t,"no overlap eff",round(tc/(tc+t),3),"full overlap eff",round(tc/max(tc,t),3))
print("== Spark skew")
K=1000; ranks=np.arange(1,K+1); p=ranks**-1.2; p/=p.sum()
N=10_000_000; cnt=rng.multinomial(N,p); P=200
part=np.zeros(P); 
for k in range(K): part[hash((k,))%P]+=cnt[k]
print("top key share",cnt.max()/N,"max/mean partition",part.max()/part.mean())
for S_ in (4,16,64):
    part2=np.zeros(P)
    for k in range(K):
        if cnt[k]>N/P:   # salt only heavy keys
            for s in range(S_): part2[hash((k,s))%P]+=cnt[k]/S_
        else: part2[hash((k,))%P]+=cnt[k]
    print("salt",S_,"max/mean",round(part2.max()/part2.mean(),2),"extra rows build side x",S_)
print("heavy keys:",(cnt>N/P).sum())
print("== streaming duplicates")
events=list(range(1000)); out=[]
# batch of 100, crash after writing 60 rows of batch 5 but before committing offset
i=0; committed=0
def run(from_off,crash_at=None):
    global out
    off=from_off
    while off<1000:
        b=events[off:off+100]
        for j,e in enumerate(b):
            if crash_at is not None and off==500 and j==60: return off
            out.append(e)
        off+=100
    return off
run(0,crash_at=1); print("rows after crash",len(out)); run(500)
print("rows after restart",len(out),"unique",len(set(out)),"duplicates",len(out)-len(set(out)))
