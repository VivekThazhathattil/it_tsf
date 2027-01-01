# aqd verification part 2: numerics (formats, GPTQ, MLA, MoE, attention logits, tiling, systolic, GGUF, nondeterminism)
import numpy as np, math
rng=np.random.default_rng(2)
def sqnr(x,y): return 10*np.log10((x**2).mean()/((x-y)**2).mean())
def fp_round(x,ebits,mbits,bias=None,maxval=None,subn=True):
    # round to nearest representable of a mini float (saturating)
    if bias is None: bias=2**(ebits-1)-1
    emin=1-bias
    ax=np.abs(x); e=np.floor(np.log2(np.maximum(ax,1e-300))); e=np.maximum(e,emin)
    step=2.0**(e-mbits); y=np.round(ax/step)*step
    if maxval is not None: y=np.minimum(y,maxval)
    return np.sign(x)*y
print("== formats")
N=200000
x=rng.standard_normal(N); xo=x.copy(); xo[:20]*=60   # 0.01% outliers of 60 sigma
fmts={"fp16":(5,10,None),"bf16":(8,7,None),"fp8_e4m3":(4,3,448.0),"fp8_e5m2":(5,2,57344.0),"fp4_e2m1":(2,1,6.0)}
for nm,(e,m,mx) in fmts.items():
    # scale tensor so absmax maps to maxval for 8/4 bit; fp16/bf16 no scaling
    if mx is None: y=fp_round(x,e,m); yo=fp_round(xo,e,m); print(nm,"SQNR gauss",round(sqnr(x,y),1),"outl",round(sqnr(xo,yo),1)); continue
    s=np.abs(x).max()/mx; y=fp_round(x/s,e,m,maxval=mx)*s
    so=np.abs(xo).max()/mx; yo=fp_round(xo/so,e,m,maxval=mx)*so
    # block scaling (32)
    xb=xo.reshape(-1,32); sb=np.abs(xb).max(1,keepdims=True)/mx; yb=(fp_round(xb/sb,e,m,maxval=mx)*sb).ravel()
    print(nm,"SQNR gauss",round(sqnr(x,y),1),"outliers per-tensor",round(sqnr(xo,yo),1),"block32",round(sqnr(xo,yb),1))
for b in (8,4):
    q=2**(b-1)-1
    for nm,xx in (("gauss",x),("outl",xo)):
        s=np.abs(xx).max()/q; y=np.round(xx/s).clip(-q,q)*s
        xb=xx.reshape(-1,32); sb=np.abs(xb).max(1,keepdims=True)/q; yb=(np.round(xb/sb).clip(-q,q)*sb).ravel()
        print("int",b,nm,"per-tensor",round(sqnr(xx,y),1),"block32",round(sqnr(xx,yb),1))
print("fp16 max 65504 min normal 6.1e-5 min subnormal 5.96e-8; bf16 eps 2^-7",2**-7,"fp16 eps",2**-10,"e4m3 eps",2**-3,"e5m2",2**-2,"fp4 mant 1 bit")
print("== GPTQ-like")
def gptq(W,H,bits,damp=0.01,groupsize=None):
    n=W.shape[1]; W=W.copy(); q=2**(bits-1)-1
    Hd=H+damp*np.mean(np.diag(H))*np.eye(n)
    Hinv=np.linalg.cholesky(np.linalg.inv(Hd)).T  # upper
    Q=np.zeros_like(W); s=np.abs(W).max(1)/q  # per-row scale fixed from original
    for j in range(n):
        w=W[:,j]; qj=np.clip(np.round(w/s),-q,q)*s; Q[:,j]=qj
        err=(w-qj)/Hinv[j,j]
        W[:,j+1:]-=np.outer(err,Hinv[j,j+1:])
    return Q
def rtn(W,bits):
    q=2**(bits-1)-1; s=np.abs(W).max(1,keepdims=True)/q; return np.clip(np.round(W/s),-q,q)*s
dout,din,ns=128,256,4096
A=rng.standard_normal((din,din)); C=A@A.T/din*0.3+np.eye(din)*0.05  # correlated inputs
Lc=np.linalg.cholesky(C); X=(Lc@rng.standard_normal((din,ns)))
sc=np.exp(rng.standard_normal(din)*0.8); X*=sc[:,None]   # channel scale spread (outlier channels)
W=rng.standard_normal((dout,din))*0.05
H=X@X.T/ns; Y=W@X
for bits in (4,3):
    e1=np.mean((W@X-rtn(W,bits)@X)**2); e2=np.mean((W@X-gptq(W,H,bits)@X)**2)
    print("bits",bits,"RTN out MSE",e1,"GPTQ",e2,"ratio",e1/e2,"weight MSE rtn",np.mean((W-rtn(W,bits))**2),"gptq",np.mean((W-gptq(W,H,bits))**2))
# activation-aware scaling (AWQ idea): scale channel j by s_j^alpha before quant
act=np.sqrt((X**2).mean(1))
for al in (0,0.5,1.0):
    sj=act**al; sj/=np.exp(np.log(sj).mean())
    Wq=rtn(W*sj[None,:],4)/sj[None,:]
    print("AWQ-like alpha",al,"out MSE",np.mean((W@X-Wq@X)**2))
print("== FP accumulation")
for K in (256,4096,65536):
    a=rng.standard_normal(K).astype(np.float32);b=rng.standard_normal(K).astype(np.float32)
    ex=np.dot(a.astype(np.float64),b.astype(np.float64))
    acc16=np.float16(0)
    for i in range(K): acc16=np.float16(acc16+np.float16(a[i]*b[i]))
    acc32=np.float32(0)
    for i in range(K): acc32=np.float32(acc32+a[i]*b[i])
    print("K",K,"exact",round(ex,3),"fp16 acc err",float(acc16)-ex,"fp32 acc err",float(acc32)-ex)
# many trials rel error vs K
for K in (1024,16384):
    errs=[]
    for t in range(20):
        a=rng.random(K).astype(np.float32); b=rng.random(K).astype(np.float32)  # positive: sum grows
        ex=np.dot(a.astype(np.float64),b.astype(np.float64)); acc=np.float16(0)
        for i in range(K): acc=np.float16(acc+np.float16(a[i]*b[i]))
        errs.append(abs(float(acc)-ex)/ex)
    print("positive data K",K,"mean rel err fp16 accumulation",np.mean(errs))
print("== MLA")
dm,nh,dh,dc=1024,16,64,128
Wq=rng.standard_normal((nh,dm,dh))*0.05; Wdkv=rng.standard_normal((dm,dc))*0.05; Wuk=rng.standard_normal((nh,dc,dh))*0.05; Wuv=rng.standard_normal((nh,dc,dh))*0.05
h=rng.standard_normal((10,dm)); c=h@Wdkv; hq=h[-1]
s1=[];s2=[]
for i in range(nh):
    q=hq@Wq[i]; K=c@Wuk[i]; s1.append(K@q)
    qa=Wuk[i]@q   # absorbed: (dc,)
    s2.append(c@qa)
print("max |diff| scores explicit vs absorbed",np.abs(np.array(s1)-np.array(s2)).max())
vals=lambda nh_,dh_:2*nh_*dh_
print("per token per layer values: MHA128x128",vals(128,128),"GQA8",vals(8,128),"MLA 512+64",576)
print("DeepSeek-V3-like 61 layers bf16 bytes/token MLA",61*576*2,"MHA",61*vals(128,128)*2)
print("== MoE expert coverage")
E,k=256,8
for Bt in (1,8,32,64,128,512):
    print("B",Bt,"expected distinct experts per layer",E*(1-(1-k/E)**Bt))
# imbalance
T=4096;
for skew in (0.0,0.5,1.0):
    pw=np.arange(1,E+1)**(-skew); pw/=pw.sum()
    loads=np.zeros(E)
    for t in range(T):
        sel=rng.choice(E,size=k,replace=False,p=pw); loads[sel]+=1
    gpu=loads.reshape(32,8).sum(1)  # 32 GPUs, 8 experts each, contiguous (hot experts concentrate)
    perm=rng.permutation(E); gpu2=loads[perm].reshape(32,8).sum(1)
    print("zipf skew",skew,"max/mean GPU load contiguous",gpu.max()/gpu.mean(),"random placement",gpu2.max()/gpu2.mean())
print("all-to-all per token per layer fp8 dispatch KB",8*7168/1e3,"bf16 combine KB",8*7168*2/1e3)
print("== attention logit growth")
d=128
q=rng.standard_normal(d); K=rng.standard_normal((1024,d))
def ent(z): p=np.exp(z-z.max()); p/=p.sum(); return -(p*np.log(p+1e-300)).sum(),p
for g in (1,3,10,30):
    z=g*(K@q)/np.sqrt(d)*1.0  # q,k scaled by sqrt(g) each
    zz=(np.sqrt(g)*q)@(np.sqrt(g)*K).T/np.sqrt(d)
    Hh,p=ent(zz); J=np.diag(p)-np.outer(p,p)
    print("norm scale",np.sqrt(g),"logit std",zz.std(),"entropy nats",Hh,"max p",p.max(),"||Jacobian||_F",np.linalg.norm(J))
print("ln1024",math.log(1024))
print("== tiling traffic and flash IO")
M=N_=K_=1024
naive=2*M*N_*K_
for T in (8,16,32,64): print("tile",T,"loads (elements)",2*M*N_*K_/T,"reduction",T)
print("min traffic",M*K_+K_*N_+M*N_)
# flash: standard attention HBM traffic: read Q,K,V (3Nd) write S (N^2) read S write P (2N^2) read P,V write O -> ~4N^2+4Nd
Nq,dd=8192,128;Msram=100*1024//2  # elements of 16-bit in 100KB
std=4*Nq*Nq+4*Nq*dd
Bc=Msram//(4*dd); Tc=math.ceil(Nq/Bc)
fl=2*Nq*dd+ Tc*2*Nq*dd + 2*Nq*dd  # K,V once; Q,O read per column block
print("N",Nq,"standard elements",std,"S matrix GB fp16",Nq*Nq*2/1e9,"flash approx elements",fl,"ratio",std/fl,"Bc",Bc,"Tc",Tc)
print("per head per layer standard attention bytes MB",std*2/1e6,"flash",fl*2/1e6)
print("== systolic")
def systolic_ws(A,Bm):
    # weight-stationary: PE(k,n) holds Bm[k,n]; A rows streamed skewed; partial sums flow down
    Mm,Kk=A.shape;Kk2,Nn=Bm.shape
    cyc=Mm+Kk+Nn-2
    # simulate
    a_reg=np.zeros((Kk,Nn));p_reg=np.zeros((Kk,Nn));out=np.zeros((Mm,Nn))
    for t in range(cyc+1):
        new_a=np.zeros_like(a_reg);new_p=np.zeros_like(p_reg)
        for k in range(Kk):
            for n in range(Nn):
                if n==0:
                    m=t-k; ain=A[m,k] if 0<=m<Mm else 0.0
                else: ain=a_reg[k,n-1]
                pin=p_reg[k-1,n] if k>0 else 0.0
                new_a[k,n]=ain; new_p[k,n]=pin+ain*Bm[k,n]
        a_reg,p_reg=new_a,new_p
        for n in range(Nn):
            m=t-(Kk-1)-n
            if 0<=m<Mm: out[m,n]=p_reg[Kk-1,n]
    return out,cyc
A_=rng.standard_normal((6,4));B_=rng.standard_normal((4,5))
o,cy=systolic_ws(A_,B_);print("systolic max err",np.abs(o-A_@B_).max(),"cycles",cy,"M+K+N-2",6+4+5-2)
print("256x256 MAC array=",256*256,"MACs; at 700 MHz TOPS",2*256*256*0.7e9/1e12)
print("LPU: 70B fp8 70GB / 230MB per chip =",70e9/230e6,"chips; fp16",140e9/230e6)
print("== GGUF block quant")
def q40(x):
    xb=x.reshape(-1,32); amax=xb[np.arange(len(xb)),np.abs(xb).argmax(1)]; d=amax/-8
    d=np.where(d==0,1,d); qq=np.clip(np.round(xb/d[:,None])+8,0,15); return ((qq-8)*d[:,None]).ravel()
def q80(x):
    xb=x.reshape(-1,32); d=np.abs(xb).max(1)/127; d=np.where(d==0,1,d); return (np.round(xb/d[:,None])*d[:,None]).ravel()
print("Q4_0 bpw",18*8/32,"Q8_0 bpw",34*8/32,"Q4_K bpw(144B/256)",144*8/256)
w=rng.standard_normal(N)*0.02; w[:20]*=30
print("Q4_0 SQNR",sqnr(w,q40(w)),"Q8_0",sqnr(w,q80(w)))
print("7B model GB Q4_0",7e9*4.5/8/1e9,"Q8_0",7e9*8.5/8/1e9,"fp16",14)
print("== nondeterminism")
n=4096
x=rng.standard_normal(n).astype(np.float32)
def summ(xx,perm): 
    s=np.float32(0)
    for i in perm: s=np.float32(s+xx[i])
    return s
base=summ(x,range(n)); diffs=[abs(summ(x,rng.permutation(n))-base) for _ in range(20)]
print("float32 sum order differences mean",np.mean(diffs),"max",np.max(diffs),"|sum|",abs(base))
eps=3e-6; gaps=rng.exponential(0.5,1000000); # top-2 logit gap ~ exponential(mean .5)
print("P(flip) with logit noise ~",eps,"ratio",(gaps<eps).mean(),"theory eps/0.5",eps/0.5)
print("over 500 tokens P(any flip)",1-(1-eps/0.5)**500)
print("== bulk-only SQNR with outliers (first 20 entries are outliers)")
bulk=slice(20,None)
def bulk_sqnr(x,y): return sqnr(x[bulk],y[bulk])
for b in (8,4):
    q=2**(b-1)-1; s=np.abs(xo).max()/q; y=np.round(xo/s).clip(-q,q)*s
    xb=xo.reshape(-1,32); sb=np.abs(xb).max(1,keepdims=True)/q; yb=(np.round(xb/sb).clip(-q,q)*sb).ravel()
    print("int",b,"bulk SQNR per-tensor",round(bulk_sqnr(xo,y),1),"block32",round(bulk_sqnr(xo,yb),1))
for nm,(e,m,mx) in (("e4m3",(4,3,448.0)),("fp4",(2,1,6.0))):
    s=np.abs(xo).max()/mx; y=fp_round(xo/s,e,m,maxval=mx)*s
    xb=xo.reshape(-1,32); sb=np.abs(xb).max(1,keepdims=True)/mx; yb=(fp_round(xb/sb,e,m,maxval=mx)*sb).ravel()
    print(nm,"bulk SQNR per-tensor",round(bulk_sqnr(xo,y),1),"block32",round(bulk_sqnr(xo,yb),1))
print("flash paper-style Bc=M/(4d), M=50000 elements:",50000//(4*128))
print("P(flip) bf16-level noise 1e-3: per token",1e-3/0.5,"over 500 tokens",1-(1-1e-3/0.5)**500)
