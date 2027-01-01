# numerical checks for notes/onenote/aqc.tex (fine-tuning part)
import numpy as np, math
from scipy.stats import norm
rng=np.random.default_rng(0)
print("== F1 break-even")
# assumed prices per 1M tokens: base in 3, out 15; fine-tuned model in 4.5 (1.5x) ; few-shot prompt 3000 tokens vs 300 after FT; query 200 in, 150 out
pin,pout=3e-6,15e-6
base=3000*pin+200*pin+150*pout; ft=300*1.5*pin+200*1.5*pin+150*1.5*pout  # ft prices 1.5x
print(base,ft,'saving/query',base-ft)
train=3*20000*400  # 3 epochs 20k ex 400 tok
train_cost=train*25e-6  # assumed $25 / M training tokens
print('train tokens',train,'cost',train_cost,'break-even queries',train_cost/(base-ft))
print("== F2 memory 7B")
P=7e9
def gb(x): return round(x/1e9,1)
# mixed precision full FT: bf16 weights 2, bf16 grads 2, fp32 master 4, adam m,v 8 -> 16 B/param
print('full 16B/param',gb(16*P), ' pure bf16 + bf16 adam states',gb((2+2+4)*P), ' 8-bit adam', gb((2+2+4+2)*P))
r=16; d=4096; L=32; mats=4  # q,k,v,o all d x d
lora=L*mats*r*(d+d); print('lora params',lora, round(lora/P*100,3),'%')
print('LoRA: weights bf16',gb(2*P),'+ lora (bf16 w, fp32 master+adam: 2+2+4+8=16B)',gb(16*lora),'total',gb(2*P+16*lora))
# QLoRA: nf4 4bit + absmax per 64 block in fp32 =0.5 bits per param... double quant 8bit constants + fp32 per 256
bpp=4+32/64; bpp2=4+8/64+32/(64*256); print('bits/param simple',bpp,'double quant',round(bpp2,3))
print('QLoRA weights',gb(P*bpp2/8),'+lora',gb(16*lora),'total',gb(P*bpp2/8+16*lora))
# activations: per layer ~ 34*s*b*d bytes (Korthikanti, no recompute, bf16) from memory
s,b=2048,4; print('activation GB (34 s b d L, from memory)',gb(34*s*b*d*L),' with ckpt ~', gb(2*s*b*d*L))
print("== F3 rank")
n=512
U=np.linalg.qr(rng.normal(size=(n,n)))[0]; V=np.linalg.qr(rng.normal(size=(n,n)))[0]
for name,sv in (('fast',np.exp(-np.arange(n)/8.)),('slow',1/np.sqrt(1+np.arange(n)))):
    dW=U@np.diag(sv)@V.T; tot=(sv**2).sum()
    print(name,[ (r,round(1-(sv[:r]**2).sum()/tot,4)) for r in (1,4,8,16,64)], 'params r=8:',2*8*n,'of',n*n)
# alpha/r scaling: update norm after one SGD-like step with B=0 init: dW=(alpha/r) B A ; grad of B ~ (alpha/r) G A^T ; effective step ~ (alpha/r)^2 * ||G A^T A||
for r in (4,16,64):
    A=rng.normal(size=(r,n))/np.sqrt(n)  # kaiming-ish: var 1/n
    G=rng.normal(size=(n,n))
    for scale in ('alpha/r (alpha=16)','alpha/sqrt r'):
        s_=16/r if scale.startswith('alpha/r') else 16/np.sqrt(r)
        dB=s_*G@A.T  # B after one step lr=1 -> B=-dB*lr
        dW=s_*dB@A
        print(r,scale,round(np.linalg.norm(dW)/np.linalg.norm(G),3),end=' | ')
    print()
print("== F4 merging")
d=64; r=4
A1,A2=rng.normal(size=(r,d)),rng.normal(size=(r,d)); B1,B2=rng.normal(size=(d,r)),rng.normal(size=(d,r))
avg_prod=(B1@A1+B2@A2)/2; prod_avg=((B1+B2)/2)@((A1+A2)/2)
print('rel err avg(A),avg(B) vs avg(BA)',np.linalg.norm(avg_prod-prod_avg)/np.linalg.norm(avg_prod))
print('rank of avg product',np.linalg.matrix_rank(avg_prod))
# SLERP
def slerp(a,b,t):
    a_,b_=a/np.linalg.norm(a),b/np.linalg.norm(b); om=np.arccos(np.clip(a_@b_,-1,1)); return (np.sin((1-t)*om)*a+np.sin(t*om)*b)/np.sin(om)
a=rng.normal(size=1000);b=rng.normal(size=1000)
print('norms lerp .5',np.linalg.norm(.5*a+.5*b)/np.linalg.norm(a),'slerp',np.linalg.norm(slerp(a,b,.5))/np.linalg.norm(a))
# task vectors with sparse support & conflicting signs
N=100000; tv=[]
for k in range(3):
    t=np.zeros(N); idx=rng.random(N)<0.1; t[idx]=rng.normal(0,1,idx.sum())*np.where(rng.random(idx.sum())<0.5,1,1); tv.append(t)
# make overlap: shared mask
base_mask=rng.random(N)<0.15
tv=[np.where(base_mask,rng.normal(0,1,N),0) for _ in range(3)]
for i in range(3): tv[i]=np.where(rng.random(N)<0.7,tv[i],0)
T=np.array(tv); avg=T.mean(0)
sign=np.sign(T.sum(0)); keep=(np.sign(T)==sign)&(T!=0); ties=np.where(keep.sum(0)>0,(T*keep).sum(0)/np.maximum(keep.sum(0),1),0)
for i in range(3): print('cos(avg,tv%d)'%i,round(avg@T[i]/np.linalg.norm(avg)/np.linalg.norm(T[i]),3),'cos(ties)',round(ties@T[i]/np.linalg.norm(ties)/np.linalg.norm(T[i]),3))
# DARE
x=rng.normal(size=N); pdrop=0.9; m=rng.random(N)>pdrop; dare=x*m/(1-pdrop)
print('DARE mean preserved: E[dare]-x mean',round((dare-x).mean(),4),'; output of random layer w: ',end='')
w=rng.normal(size=N); print(round(w@x,1),round(w@dare,1),'noise std theory',round(math.sqrt(pdrop/(1-pdrop))*np.linalg.norm(x*w),1))
print("== F5 NF4 vs int4")
q=np.array([-1.0,-0.6962,-0.5251,-0.3949,-0.2844,-0.1848,-0.0911,0.0,0.0796,0.1609,0.2461,0.3379,0.4407,0.5626,0.7230,1.0]) # NF4 values quoted from memory
w=rng.normal(size=(20000,64))
def quant(w,levels):
    s=np.abs(w).max(1,keepdims=True); x=w/s; idx=np.abs(x[...,None]-levels).argmin(-1); return levels[idx]*s
int4=np.linspace(-1,1,16)
# true int4 symmetric 15 levels -7..7 /7 plus -8
i4=np.arange(-8,8)/8*1.0; i4=np.append(np.arange(-7,8)/7,[]) 
for nm,lv in(('NF4(from memory)',q),('int4 absmax',i4)):
    wq=quant(w,lv); print(nm,'mse',((w-wq)**2).mean())
for bs in(16,64,256,1024):
    wb=rng.normal(size=(2**20//bs,bs)); print('block',bs,'mse int4',((wb-quant(wb,i4))**2).mean())
# NF4 construction: quantiles of N(0,1) normalised
pos=norm.ppf(np.linspace(0.5+1/30,1-1/60,8)); neg=-norm.ppf(np.linspace(0.5+1/30,1-1/60,7))
nf=np.sort(np.concatenate([neg,[0],pos])); nf/=np.abs(nf).max(); print(np.round(nf,3))
print("== F7 GRPO")
# policy: softmax over 2 outputs... one-prompt bandit: success prob p, group size G; advantages
p=0.3
for G in (4,8,16,64):
    z=0; 
    res=[]
    for _ in range(100000//10):
        r=(rng.random(G)<p).astype(float)
        sd=r.std()
        adv=(r-r.mean())/(sd+1e-4)  # no value net
        res.append(r.mean())
    pass
# gradient estimator variance for scalar logit theta, p=sigmoid(theta); grad logp(a)= a - p ; true grad = p(1-p)
theta=math.log(0.3/0.7); p=0.3; true=p*(1-p)
def est(G,mode,n=200000):
    a=(rng.random((n,G))<p).astype(float); r=a; score=a-p
    if mode=='plain': g=(r*score).mean(1)
    elif mode=='mean': g=((r-r.mean(1,keepdims=True))*score).mean(1)
    elif mode=='loo': 
        b=(r.sum(1,keepdims=True)-r)/(G-1); g=((r-b)*score).mean(1)
    elif mode=='std':
        sd=r.std(1,keepdims=True); adv=np.where(sd>0,(r-r.mean(1,keepdims=True))/np.maximum(sd,1e-8),0); g=(adv*score).mean(1)
    return g.mean(),g.std()
print('true',true)
for G in (4,8,16):
    print(G,{m:tuple(round(x,4) for x in est(G,m)) for m in('plain','mean','loo','std')})
print('value net memory 7B (bf16+fp32 adam 16B/param): extra',round(16*7e9/1e9),'GB')
print("== F8 DPO likelihood displacement")
# softmax policy over K responses with logits z = W phi ; two responses with similar features
K=3; phi=np.array([[1,0.9,0.0],[1,1.1,0.0],[0,0,1.0]]) # y_w=0, y_l=1, other=2 : first two nearly collinear
theta=np.zeros(3); ref=np.zeros(3)
def logp(th): z=phi@th; z-=z.max(); return z-np.log(np.exp(z).sum())
lr=0.5; beta=0.5
ref_lp=logp(theta)
for it in range(300):
    lp=logp(theta); m=beta*((lp[0]-ref_lp[0])-(lp[1]-ref_lp[1])); s=1/(1+np.exp(m))
    # grad of -log sigmoid(m) wrt theta : -s*beta*(grad lp0 - grad lp1); grad lp_k = phi_k - sum p_j phi_j
    pr=np.exp(lp); gk=lambda k: phi[k]-pr@phi
    g=-s*beta*(gk(0)-gk(1)); theta-=lr*g
    if it in(0,5,20,100,299): print(it,'p_w',round(np.exp(lp[0]),4),'p_l',round(np.exp(lp[1]),4),'p_other',round(np.exp(lp[2]),4),'margin',round(m,3))
print("== F9 PRM vs ORM")
# chain of L steps each correct w.p. q; wrong steps make final wrong (unless lucky 0). sample n=8 chains; select by verifier
L=6; q=0.85; n=8; N=200000
steps=rng.random((N,n,L))<q; final=steps.all(2)
# ORM: score=final correctness + noise sd s ; PRM: product of per-step scores, each step score = correct + noise
for s in (0.5,1.0):
    orm=final+rng.normal(0,s,final.shape)
    prm=(steps+rng.normal(0,s*1.0,steps.shape)).sum(2)  # sum of step scores
    pick_o=orm.argmax(1); pick_p=prm.argmax(1)
    print('noise',s,'ORM acc',final[np.arange(N),pick_o].mean().round(3),'PRM acc',final[np.arange(N),pick_p].mean().round(3),'random',final.mean().round(3),'oracle',final.any(1).mean().round(3))
print("== F10 RLVR zero-signal groups")
for p in (0.02,0.1,0.5,0.9,0.98):
    for G in (8,16):
        print(p,G,round((1-p)**G+p**G,3),end=' | ')
    print()
print("== F11 AI judge noise attenuation")
# Bradley-Terry: true reward diff d~N(0,1); label=1 w.p. sigmoid(d); flipped w.p. eps. fit slope by logistic regression
from sklearn.linear_model import LogisticRegression
n=200000; d=rng.normal(0,2,n); y=(rng.random(n)<1/(1+np.exp(-d))).astype(int)
for eps in(0,0.1,0.2,0.3):
    yy=np.where(rng.random(n)<eps,1-y,y); lr_=LogisticRegression(C=1e6).fit(d[:,None],yy); print(eps,round(lr_.coef_[0,0],3))
print('agreement of two judges each with flip eps: ',[round((1-e)**2+e**2,3) for e in(0.1,0.2,0.3)])
print("== F12 kappa & majority")
def kappa(po,pe): return (po-pe)/(1-pe)
# two annotators accuracy a vs latent truth, binary balanced
for a in(0.9,0.8,0.7,0.6):
    po=a*a+(1-a)**2; print(a,'agreement',round(po,3),'kappa',round(kappa(po,0.5),3),'maj3 acc',round(a**3+3*a*a*(1-a),3),'maj5',round(sum(math.comb(5,k)*a**k*(1-a)**(5-k) for k in(3,4,5)),3))
print('kappa .4-> a=',round((1+math.sqrt(0.4))/2,3))
print("== F13 minhash")
import hashlib
def shingles(t,k=3): w=t.split(); return {' '.join(w[i:i+k]) for i in range(len(w)-k+1)}
docs=['the flow past a circular cylinder becomes unsteady at a reynolds number near forty seven','the flow past a circular cylinder becomes unsteady at a reynolds number of about forty seven','large language models are trained on tokens of text from the web']
S=[shingles(x) for x in docs]; J=lambda a,b:len(a&b)/len(a|b); print('jaccard',J(S[0],S[1]),J(S[0],S[2]))
def mh(s,K=256): return np.array([min(int(hashlib.md5((str(i)+x).encode()).hexdigest()[:8],16) for x in s) for i in range(K)])
M=[mh(s) for s in S]; print('minhash est',(M[0]==M[1]).mean(),(M[0]==M[2]).mean())
# LSH banding
for b,r_ in((16,16),(32,8),(64,4)):
    print('bands',b,'rows',r_,[round(1-(1-J_**r_)**b,3) for J_ in(0.3,0.5,0.8,0.9)])
print("== F14 steps")
ex,toks,ep,bs=20000,400,3,32; print('steps',ex*ep//bs,'tokens',ex*toks*ep)
print('batch tokens at 32x(avg 400)=',32*400)
print("== F15 CPT")
for P_,D in((7e9,10e9),(7e9,100e9),(70e9,100e9)):
    F=6*P_*D; hrs=F/(0.4*989e12)/3600; print(P_,D,'%.2e'%F,'H100-hours at 40%% MFU, 989 TFLOP/s peak (from memory): %.0f'%hrs)
print("== F17 forward vs reverse KL")
x=np.linspace(-8,8,4001); dx=x[1]-x[0]
pT=0.5*norm.pdf(x,-3,0.7)+0.5*norm.pdf(x,3,0.7)
def kl(p,q): m=p>1e-12; return (p[m]*np.log(p[m]/np.maximum(q[m],1e-300))).sum()*dx
best={}
for nm in('fwd','rev'):
    bb=(1e9,None)
    for mu in np.linspace(-4,4,81):
        for sg in np.linspace(0.3,5,95):
            q_=norm.pdf(x,mu,sg); v=kl(pT,q_) if nm=='fwd' else kl(q_,pT)
            if v<bb[0]: bb=(v,(mu,sg))
    best[nm]=bb; print(nm,bb)
