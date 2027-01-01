import numpy as np, math, itertools, ast, hashlib
from scipy import optimize, stats
rng=np.random.default_rng(0)
print("== Q1 KV")
L,nh,dh=32,32,128
for name,per in [("MHA",2*L*nh*dh*2),("GQA8",2*L*8*dh*2),("GQA4",2*L*4*dh*2),("MQA",2*L*1*dh*2),("MLA c512+r64",L*(512+64)*2)]:
    free=80e9-14e9
    print(name,per,"B/token", per*32768/2**30,"GiB@32k", per*131072/2**30,"GiB@128k", "batch@32k",int(free//(per*32768)))
d=64;dl=16;n=10
Wuk=rng.normal(size=(d,dl));q=rng.normal(size=d);C=rng.normal(size=(n,dl))
K=C@Wuk.T;s1=K@q;s2=C@(Wuk.T@q);print("absorb max diff",np.abs(s1-s2).max())
print("== Q2 flash IO")
N,d=8192,128;M=100_000  # elements of SRAM
std=3*N*d+4*N*N+N*d  # Q,K,V read; S write, S read, P write, P read ; O write (approx)
Bc=math.ceil(M/(4*d));Br=min(Bc,d);Tr=math.ceil(N/Br);Tc=math.ceil(N/Bc)
fl=N*d*2+Tc*N*d*2  # K,V once; Q,O read/written per column block (O read+write)
fl=2*N*d+ Tc*2*N*d
print("std",std,"flash",fl,"ratio",std/fl,"Bc",Bc,"Br",Br,"Tc",Tc,"S bytes fp16 GiB",N*N*2/2**30)
print("== Q3 tokenizers")
from collections import Counter
corpus={"low":5,"lower":2,"newest":6,"widest":3}
vocab={tuple(w)+("</w>",):c for w,c in corpus.items()}
merges=[]
for _ in range(6):
    pc=Counter()
    for w,c in vocab.items():
        for a,b in zip(w,w[1:]):pc[(a,b)]+=c
    best=max(pc,key=lambda p:(pc[p],p));merges.append((best,pc[best]))
    nv={}
    for w,c in vocab.items():
        o=[];i=0
        while i<len(w):
            if i<len(w)-1 and (w[i],w[i+1])==best:o.append(w[i]+w[i+1]);i+=2
            else:o.append(w[i]);i+=1
        nv[tuple(o)]=c
    vocab=nv
print(merges)
def unigram(word,lp):
    n=len(word);best=[(-1e9,None)]*(n+1);best[0]=(0,None)
    for e in range(1,n+1):
        for s in range(e):
            p=word[s:e]
            if p in lp and best[s][0]+lp[p]>best[e][0]:best[e]=(best[s][0]+lp[p],s)
    out=[];e=n
    while e>0:s=best[e][1];out.append(word[s:e]);e=s
    return out[::-1],best[n][0]
vocabp={"un":.05,"happi":.01,"ness":.04,"unhappi":.002,"happ":.02,"iness":.01,"u":.01,"n":.01,"h":.01,"a":.02,"p":.02,"i":.02,"e":.02,"s":.02}
print(unigram("unhappiness",{k:math.log(v) for k,v in vocabp.items()}))
def wordpiece(word,V):
    out=[];i=0
    while i<len(word):
        j=len(word)
        while j>i:
            p=word[i:j] if i==0 else "##"+word[i:j]
            if p in V:out.append(p);break
            j-=1
        else:return ["[UNK]"]
        i=j
    return out
print(wordpiece("unhappiness",{"un","##happi","##ness","##happ","##iness"}))
for w in ["flow","turbulence","湍流","3.14159","1234567"]:print(w,len(w),len(w.encode()))
print("== Q4 rope")
d=128;b=1e4;Ltr=4096;s=4
i=np.arange(d//2);th=b**(-2*i/d);lam=2*np.pi/th
print("dims with wavelength<Ltr:",(lam<Ltr).sum(),"of",d//2,"lam first,last",lam[0],lam[-1])
bn=b*s**(d/(d-2));lamn=2*np.pi/(bn**(-2*i/d));print("NTK ratio i=0,last",lamn[0]/lam[0],lamn[-1]/lam[-1],"formula",s**(2*(d//2-1)/(d-2)))
print("dims lam>Ltr (interp fully)",(lam>Ltr).sum(),"; r=Ltr/lam; r<1/32?; alpha=1,beta=32: r>32:",((Ltr/lam)>32).sum(),"r<1:",((Ltr/lam)<1).sum(),"mid",(((Ltr/lam)>=1)&((Ltr/lam)<=32)).sum())
print("PI: neighbour angle of dim0 at distance1:",1*th[0],"->",1/s*th[0])
print("yarn temp",0.1*math.log(s)+1)
print("== Q5 lost in middle")
n=64
A=np.tril(np.ones((n,n)));A/=A.sum(1,keepdims=True)
for Ln in [1,2,4,8]:
    P=np.linalg.matrix_power(A,Ln)[-1];print(Ln,"infl pos0,mid,last",P[0],P[n//2],P[-1],"ratio first/mid",P[0]/P[n//2])
print("== Q6 rmsnorm")
x=np.array([1.,2.,3.,4.]);rms=np.sqrt((x**2).mean());print(x/rms);ln=(x-x.mean())/np.sqrt(x.var()+1e-6);print(ln)
x2=rng.normal(size=4096);print("zero-mean x: max|LN-RMS|",np.abs((x2-x2.mean())/x2.std()-x2/np.sqrt((x2**2).mean())).max())
x3=x2+3;print("mean3: max diff",np.abs((x3-x3.mean())/x3.std()-x3/np.sqrt((x3**2).mean())).max())
print("== Q7 swiglu")
d=4096;print(2*d*4*d,3*d*11008,"dff 8/3d",8*d/3)
def feat_err(m,kind,ntr=4000):
    X=rng.uniform(-1,1,(ntr,2));y=X[:,0]*X[:,1];Xt=rng.uniform(-1,1,(4000,2));yt=Xt[:,0]*Xt[:,1]
    if kind=="relu":
        W=rng.normal(size=(2,2*m));bb=rng.uniform(-1,1,2*m);f=lambda Z:np.maximum(Z@W+bb,0)   # 2m params-columns
    else:
        W1=rng.normal(size=(2,m));W2=rng.normal(size=(2,m));f=lambda Z:(Z@W1)*(Z@W2)
    F=f(X);w=np.linalg.lstsq(F,y,rcond=None)[0];return np.sqrt(np.mean((f(Xt)@w-yt)**2))
for m in [2,4,8,16,32]:print(m,"relu(2m units)",feat_err(m,"relu"),"glu(m pairs)",feat_err(m,"glu"))
print("== Q8 sinks")
for p in [0.5,0.8,0.95]:print("sink mass",p,"others scale",1/(1-p))
print("window cache", 4096+4, "vs 131072 tokens ratio",131072/(4100),"receptive",32*4096)
print("== Q9 linear attention")
n,d=12,8;Q=rng.normal(size=(n,d));K=rng.normal(size=(n,d));V=rng.normal(size=(n,d))
phi=lambda x:np.where(x>0,x+1,np.exp(x))
Qp,Kp=phi(Q),phi(K)
num=np.tril(Qp@Kp.T)@V;den=np.tril(Qp@Kp.T).sum(1,keepdims=True);O1=num/den
S=np.zeros((d,d));z=np.zeros(d);O2=[]
for t in range(n):
    S+=np.outer(Kp[t],V[t]);z+=Kp[t];O2.append(Qp[t]@S/(Qp[t]@z))
print("equiv",np.abs(O1-np.array(O2)).max())
d=64
for npairs in [8,32,64,128,512]:
    errs=[]
    for _ in range(20):
        Kk=rng.normal(size=(npairs,d));Kk/=np.linalg.norm(Kk,axis=1,keepdims=True);Vv=rng.normal(size=(npairs,d))
        Sm=Kk.T@Vv;r=Kk[0]@Sm;errs.append(np.linalg.norm(r-Vv[0])/np.linalg.norm(Vv[0]))
    print(npairs,"rel err",np.mean(errs),"sqrt((n-1)/d)",math.sqrt((npairs-1)/d))
print("== Q10 ssm")
T=50;a=rng.uniform(.5,.99,T);bt=rng.normal(size=T);c=rng.normal(size=T);u=rng.normal(size=T)
h=0;y1=[]
for t in range(T):h=a[t]*h+bt[t]*u[t];y1.append(c[t]*h)
# associative scan: elements (A,B): (A2,B2)o(A1,B1)=(A2A1,A2B1+B2)
el=[(a[t],bt[t]*u[t]) for t in range(T)]
def comb(x,y_):return (y_[0]*x[0],y_[0]*x[1]+y_[1])
def scan(e):
    if len(e)==1:return e
    m=len(e)//2;l=scan(e[:m]);r=scan(e[m:]);tot=l[-1];return l+[comb(tot,x) for x in r]
hs=np.array([x[1] for x in scan(el)]);print("scan diff",np.abs(c*hs-np.array(y1)).max())
# LTI conv
a0=0.9;K_=a0**np.arange(T);y_conv=np.array([sum(K_[k]*u[t-k] for k in range(t+1)) for t in range(T)]);hh=0;yr=[]
for t in range(T):hh=a0*hh+u[t];yr.append(hh)
print("LTI conv diff",np.abs(y_conv-np.array(yr)).max())
dt=0.1;A=-1.0;print("ZOH a",math.exp(dt*A),"Euler",1+dt*A,"B factor",(math.exp(dt*A)-1)/A)
print("== Q11 context")
d=4096
print("crossover n=6d",6*d)
for n in [4096,32768,131072]:print(n,"S matrix GiB per head fp16",n*n*2/2**30,"attn/linear FLOP ratio",n/(6*d))
print("== Q12 conv")
m,T=300,50;print(m*T*(T+1)//2, "bounded W=2000+s=500:",sum(min(m*t,2000)+500 for t in range(1,T+1)))
print("== Q13 constrained")
pA,pC=.4,.6;pB_A,pX_A=.1,.9;pD_C,pX_C=.9,.1
Z=pA*pB_A+pC*pD_C;print("true cond",pA*pB_A/Z,pC*pD_C/Z,"masked",pA,pC)
print("== Q14 repetition")
V=5;logits=np.array([[0,3,0,0,0],[0,0,3,0,0],[3,0,0,0,0.0],[0,0,0,0,0],[0,0,0,0,0]]) 
def sm(z):e=np.exp(z-z.max());return e/e.sum()
z=np.array([2.0,1.8,-1,-2]);print(sm(z))
def crt(z,seen,th):z=z.copy();z[seen]=np.where(z[seen]>0,z[seen]/th,z[seen]*th);return z
print(sm(crt(z,[0],1.3)),sm(crt(z,[0],2.0)))
# loop probability: token repeats w.p. p each step; prob of >=5 repeats
print("p=0.9 loop persistence 0.9^10",0.9**10)
print("== Q15 stop")
bs="é".encode();print(bs,[bytes([x]).decode("utf8",errors="replace") for x in bs])
def stream(tokens,stops):
    buf="";out="";hold=max(len(s) for s in stops)-1
    for t in tokens:
        buf+=t
        for s in stops:
            k=buf.find(s)
            if k>=0:return out+buf[:k]
        if len(buf)>hold:out+=buf[:len(buf)-hold];buf=buf[len(buf)-hold:]
    return out+buf
print(repr(stream(["Hello"," wor","ld\n","\nUs","er: hi"],["\n\nUser:"])),repr(stream(["Hel","lo\n","\nUs"],["\n\nUser:"])))
print("== Q16 length")
for h in [0.01,0.005]:
    for dl_ in [0,1,2]:
        h2=h*math.exp(dl_)/(1-h+h*math.exp(dl_));print(h,dl_,"mean len",1/h2)
print("== Q17 selective")
n=20000;corr=rng.random(n)<0.7
sc=np.where(corr,rng.beta(5,2,n),rng.beta(2,4,n))
o=np.argsort(-sc);cs=np.cumsum(~corr[o])/np.arange(1,n+1);cov=np.arange(1,n+1)/n
print("risk at full",cs[-1],"AURC",cs.mean())
for target in [.2,.1,.05]:
    k=np.where(cs<=target)[0];print(target,"coverage",cov[k[-1]] if len(k) else 0,"thr",sc[o][k[-1]] if len(k) else None)
print("random-ranking AURC",0.3)
print("== Q19 minhash/dp")
def sh(t,k=5):return {t[i:i+k] for i in range(len(t)-k+1)}
t1="the quick brown fox jumps over the lazy dog near the river bank today";t2="the quick brown fox jumps over the lazy cat near the river bank today"
a_,b_=sh(t1),sh(t2);J=len(a_&b_)/len(a_|b_)
def mh(S,nh=256):return np.array([min(int(hashlib.md5(f"{i}{x}".encode()).hexdigest(),16) for x in S) for i in range(nh)])
est=(mh(a_)==mh(b_)).mean();print("J",J,"est",est)
P=7e9;B=4096;print("dp noise norm",math.sqrt(P)/B)
print("== Q20 ast")
src="import numpy as np\nx=np.float(3)\ny=np.int(2)\nz=np.zeros(3,dtype=np.bool)\n"
dep={"float","int","bool","object"}
class V(ast.NodeVisitor):
    def visit_Attribute(self,n):
        if isinstance(n.value,ast.Name) and n.value.id=="np" and n.attr in dep:print("line",n.lineno,"np."+n.attr)
        self.generic_visit(n)
V().visit(ast.parse(src))
print("numpy",np.__version__,hasattr(np,"float"))
print("== Q21 alignment tax")
H1=np.diag([10.,1.]);H2=np.diag([1.,10.]);a=np.array([1.,0.]);b=np.array([0.,1.])
Lc=lambda t:.5*(t-a)@H1@(t-a);La=lambda t:.5*(t-b)@H2@(t-b)
for lam in [0,.25,.5,.75,1]:
    th=(1-lam)*a+lam*b;wsum=np.linalg.solve((1-lam)*H1+lam*H2,(1-lam)*H1@a+lam*H2@b)
    print(lam,"interp",round(Lc(th),3),round(La(th),3),"optimal",round(Lc(wsum),3),round(La(wsum),3))
print("== Q22 KL")
xs=np.linspace(-12,12,4001);dx=xs[1]-xs[0]
pt=.5*stats.norm.pdf(xs,-3,1)+.5*stats.norm.pdf(xs,3,1)
def fkl(p):mu,ls=p;q=stats.norm.pdf(xs,mu,np.exp(ls));return np.sum(pt*np.log((pt+1e-300)/(q+1e-300)))*dx
def rkl(p):mu,ls=p;q=stats.norm.pdf(xs,mu,np.exp(ls));return np.sum(q*np.log((q+1e-300)/(pt+1e-300)))*dx
f=optimize.minimize(fkl,[0.5,1],method="Nelder-Mead");print("forward",f.x[0],np.exp(f.x[1]),f.fun)
for init in [3.5,-3.5]:
    r=optimize.minimize(rkl,[init,0],method="Nelder-Mead");print("reverse",r.x[0],np.exp(r.x[1]),r.fun)
print("== Q23 BoN verifier")
def bon(n,dprime,p=0.3,trials=20000):
    ok=0
    for _ in range(trials):
        c=rng.random(n)<p;s=rng.normal(size=n)+dprime*c;ok+=c[np.argmax(s)]
    return ok/trials
for dpr in [0,1,2]:print(dpr,[round(bon(n,dpr),3) for n in [1,4,16,64]])
print("pass@n oracle",[round(1-.7**n,3) for n in [1,4,16,64]])
print("== Q24 GRPO")
def run(method,seed,steps=300,G=8,lr=0.5):
    r=np.random.default_rng(seed);th=np.zeros(4);rew=np.array([0.,0.,1.,0.2]);hist=[]
    for t in range(steps):
        p=sm(th);a=r.choice(4,size=G,p=p);R=(r.random(G)<rew[a]).astype(float)
        if method=="grpo":A=(R-R.mean())/(R.std()+1e-8)
        elif method=="reinforce0":A=R
        else:A=R-R.mean()
        g=np.zeros(4)
        for ai,Ai in zip(a,A):oh=np.eye(4)[ai];g+=Ai*(oh-p)
        th+=lr*g/G;hist.append(sm(th)[2])
    return np.array(hist)
for m in ["grpo","reinforce0","mean"]:
    H=np.array([run(m,s) for s in range(30)]);print(m,"p(best) at 50,100,300",H[:,49].mean(),H[:,99].mean(),H[:,-1].mean(),"std@100",H[:,99].std())
print("== Q25 diffusion LM")
J=np.array([[.45,.05],[.05,.45]]);pa=J.sum(1);pb=J.sum(0);prod=np.outer(pa,pb)
print("KL joint||prod",np.sum(J*np.log2(J/prod)),"bits; TV",.5*np.abs(J-prod).sum(),"prob (a!=b) joint",J[0,1]+J[1,0],"prod",prod[0,1]+prod[1,0])
print("== Q26 watermark")
def wm(n,gam=.25,delta=2.0,V=50,trials=3000):
    out=[]
    for _ in range(trials):
        zs=0;green=0
        for t in range(n):
            lg=rng.normal(size=V)*1.0;gr=rng.random(V)<gam;lg=lg+delta*gr;p=sm(lg);tok=rng.choice(V,p=p);green+=gr[tok]
        out.append((green-gam*n)/math.sqrt(n*gam*(1-gam)))
    return np.array(out)
for n in [25,100]:
    w=wm(n,trials=600);null=wm(n,delta=0,trials=600);print(n,"z mean wm",w.mean(),"null mean/std",null.mean(),null.std(),"detect@z>4",(w>4).mean(),"FP",(null>4).mean())
print("one-sided p z=4",stats.norm.sf(4))
print("== Q27 SLM")
E,A,Bc_,al,be=1.69,406.4,410.7,0.34,0.28
Lf=lambda N,D:E+A*N**-al+Bc_*D**-be
def lifetime(Ntarget,Tinf):
    out=[]
    for N in np.logspace(9,12,400):
        # D from target loss
        rem=Ntarget-E-A*N**-al
        if rem<=0:continue
        D=(Bc_/rem)**(1/be);cost=6*N*D+2*N*Tinf;out.append((cost,N,D))
    return min(out)
for Tinf in [0,1e12,1e13,1e14]:
    c,N,D=lifetime(2.0,Tinf);print(Tinf,"N %.2e D %.2e tokens/param %.1f cost %.2e"%(N,D,D/N,c))
print("== Q28 breakeven")
print("gpu $/h 2.5 at 1500 tok/s:",2.5/(1500*3600)*1e6,"$ per M tok at util 1; at 30% util",2.5/(1500*3600*.3)*1e6)
print("== Q29 recursive")
for k in [4,16]:print(k,[round(q**k*qa,3) for q,qa in [(.95,.95),(.99,.95)]])
import numpy as np
E,A,B,al,be=1.7,400.,985.,0.3,0.3
def life(Lt,Tinf):
    best=None
    for N in np.logspace(8.5,12.5,2000):
        rem=Lt-E-A*N**-al
        if rem<=0:continue
        D=(B/rem)**(1/be);c=6*N*D+2*N*Tinf
        if best is None or c<best[0]:best=(c,N,D)
    return best
for Lt in [2.1]:
  for T in [0,1e12,1e13,1e14]:
    c,N,D=life(Lt,T);print(T,"N %.2e D %.2e D/N %.0f cost %.2e train-only-cost %.2e"%(N,D,D/N,c,6*N*D))
