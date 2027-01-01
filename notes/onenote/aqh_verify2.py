# aqh verification part 2: tokenizer fertility, digits, FIM, emergence, 70B layout, temperature sampling
import numpy as np, math, re, collections
rng=np.random.default_rng(1)
print("== S6a UTF-8 bytes per character")
S={"English":"Where is the nearest railway station?","Hindi":"निकटतम रेलवे स्टेशन कहाँ है?","Tamil":"அருகிலுள்ள ரயில் நிலையம் எங்கே?","Telugu":"సమీప రైల్వే స్టేషన్ ఎక్కడ ఉంది?","Chinese":"最近的火车站在哪里？","Arabic":"أين أقرب محطة قطار؟","Korean":"가장 가까운 기차역이 어디입니까?"}
for k,v in S.items(): print(k,len(v),len(v.encode()),round(len(v.encode())/len(v),2))
print("== S6b toy BPE with data share")
def mkdata(alpha,base,nw=1200):
    syl=[''.join(chr(base+j) for j in rng.choice(40,rng.integers(1,3),replace=False)) for _ in range(60)]
    words=[]
    while len(words)<nw:
        w=''.join(rng.choice(syl,rng.integers(1,4)))
        words.append(w)
    f=1/np.arange(1,nw+1)**1.0; f/=f.sum(); return words,f
EN,fe=mkdata(1,0x61); HI,fh=mkdata(1,0x0915)
def train_bpe(wc,M):
    vocab={tuple(w.encode()) if False else tuple(bytes([b]) for b in w.encode()):c for w,c in wc.items()}
    merges=[]
    for _ in range(M):
        pc=collections.Counter()
        for w,c in vocab.items():
            for a,b in zip(w,w[1:]): pc[(a,b)]+=c
        if not pc: break
        (a,b),_=pc.most_common(1)[0]; merges.append((a,b)); nv={}
        for w,c in vocab.items():
            out=[];i=0
            while i<len(w):
                if i<len(w)-1 and w[i]==a and w[i+1]==b: out.append(a+b);i+=2
                else: out.append(w[i]);i+=1
            nv[tuple(out)]=nv.get(tuple(out),0)+c
        vocab=nv
    return merges
def enc(w,merges):
    s=[bytes([b]) for b in w.encode()]
    for a,b in merges:
        out=[];i=0
        while i<len(s):
            if i<len(s)-1 and s[i]==a and s[i+1]==b: out.append(a+b);i+=2
            else: out.append(s[i]);i+=1
        s=out
    return len(s)
for share in [0.5,0.1,0.01]:
    wc={}
    for w,p in zip(EN,fe): wc[w]=wc.get(w,0)+int(1e6*(1-share)*p)+1
    for w,p in zip(HI,fh): wc[w]=wc.get(w,0)+int(1e6*share*p)+1
    mg=train_bpe(wc,600)
    ft=lambda W,f: sum(p*enc(w,mg) for w,p in zip(W,f))
    print("share",share,"fertility EN %.2f HI %.2f"%(ft(EN,fe),ft(HI,fh)),"bytes/word EN %.2f HI %.2f"%(sum(p*len(w.encode()) for w,p in zip(EN,fe)),sum(p*len(w.encode()) for w,p in zip(HI,fh))))
print("== S6c vocab cost")
d=4096;body=6.5e9
for V in [32000,128000,151000,262000]:
    emb=V*d; print(V,"emb+head params (untied) %.2fB"%(2*emb/1e9),"head FLOPs/token %.2fG"%(2*V*d/1e9),"frac of body %.3f"%(2*V*d/(2*body)))
print("fertility 3.0->1.5: FLOPs per word factor", (2*body+2*151000*d)*1.5/((2*body+2*32000*d)*3.0))
print("== S7 carries")
def chain(a,b):
    # length of carry chain feeding each output digit: number of lower digits needed
    la=str(a)[::-1];lb=str(b)[::-1];n=max(len(la),len(lb));carry=0;dep=[];run=0
    for i in range(n):
        da=int(la[i]) if i<len(la) else 0;db=int(lb[i]) if i<len(lb) else 0
        s=da+db+carry
        dep.append(run if carry else 0)
        if da+db>=10 or (da+db==9 and carry): run=run+1 if da+db==9 else 1; carry=1 if s>=10 else 0
        else: run=0;carry=1 if s>=10 else 0
        if not carry: run=0
    return dep
d_all=[]
for _ in range(20000):
    a=int(rng.integers(10**9,10**10));b=int(rng.integers(10**9,10**10)); d_all+=chain(a,b)
d_all=np.array(d_all)
print("P(carry-in from below)",(d_all>0).mean(),"P(chain>=2)",(d_all>=2).mean(),"P(chain>=4)",(d_all>=4).mean())
lens=rng.integers(1,11,(100000,2)); print("same length mod 3 (3-digit chunk phases align):",((lens[:,0]%3)==(lens[:,1]%3)).mean())
print("== S10 FIM")
def tok(s): return re.findall(r"\w+|\s+|[^\w\s]",s)
code="def total(price, qty):\n    return price * qty\n"
i,j=code.index("ret")+3,code.index("ret")+9
pre,mid,suf=code[:i],code[i:j],code[j:]
print(repr(pre[-8:]),repr(mid),repr(suf[:8]))
print("joint tokens around:",[t for t in tok(code) if 'return' in t or t in('ret','urn')],"separate:",tok(pre)[-1],tok(mid)[:2])
print("== S11 emergence")
Ls=[1,5,10,20]
for logN in np.arange(0,6.5,1.0):
    p=1-0.5*10**(-0.25*logN)  # per-token accuracy rises smoothly
    print("logN",logN,"p %.3f"%p,["%.3f"%(p**L) for L in Ls],"logloss/token %.3f"%(-math.log(p)))
print("== S12 70B layout")
Lr,dm,dff,nkv,h=80,8192,28672,8,64
attn=dm*dm*2+2*dm*(nkv*dm//h); ffn=3*dm*dff; body=Lr*(attn+ffn); emb=2*32000*dm
print("params %.2fB (body %.2fB)"%((body+emb)/1e9,body/1e9))
N=body+emb;print("state 16B/param TB",16*N/1e12)
tp,pp,dp=8,4,16;g=tp*pp*dp
w=2*N/(tp*pp)/1e9; gr=2*N/(tp*pp)/1e9; opt=12*N/(tp*pp*dp)/1e9
print("GPUs",g,"weights GB",w,"grads GB",gr,"zero1 optimizer GB",opt,"total",w+gr+opt)
s=4096;b=1;act_layer=34*s*b*dm/tp/1e9; stage_layers=Lr//pp; inflight=pp
print("act per layer GB",act_layer,"stage 0 total GB",act_layer*stage_layers*inflight)
gb_tokens=4*2**20; m=gb_tokens//(s*dp); print("microbatches/replica",m,"bubble",(pp-1)/(m+pp-1))
F=6*N*gb_tokens; print("FLOPs/step %.2e"%F,"step time s at 40pct MFU",F/(g*989e12*0.4),"at 30pct",F/(g*989e12*0.3))
print("tokens/day at 40pct %.2e"%(gb_tokens/(F/(g*989e12*0.4))*86400),"days for 2T tokens",2e12/(gb_tokens/(F/(g*989e12*0.4))*86400))
# TP all-reduce volume per layer fwd+bwd: 4 allreduces of s*b*dm*2 bytes (sequence parallel same volume)
vol=4*2*(tp-1)/tp*s*b*dm*2; print("TP traffic per layer per microbatch GB",vol/1e9,"at 450GB/s ms",vol/450e9*1e3,"compute ms per layer microbatch",6*(attn+ffn)*s*b/tp/(989e12*0.4)*1e3)
print("== S22 temperature sampling")
n={"en-fr":4e7,"en-de":2e7,"en-hi":2e6,"en-ta":3e5,"en-sw":1e5}
tot=sum(n.values())
for T in [1,2,5]:
    w={k:v**(1/T) for k,v in n.items()};z=sum(w.values());
    print("T",T,{k:round(v/z,3) for k,v in w.items()},"epochs over 1 pass of total data:",{k:round(v/z*tot/n[k],2) for k,v in w.items()})
