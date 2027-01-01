import numpy as np, math
rng=np.random.default_rng(2)
# M1 image tokens
def toks(H,W,p,pool=1): return (H//p)*(W//p)//(pool*pool)
for H,W,p,pool in [(224,224,14,1),(336,336,14,1),(448,448,14,2),(1344,1344,14,2),(1792,1344,14,2)]:
    print('M1',H,W,p,pool,toks(H,W,p,pool))
# video: 60 s at 1 fps / 2 fps with 256 tok/frame, merging 2 frames
for fps in [0.5,1,2]:
    n=60*fps*256; print('M1 video 60s fps',fps,'tokens',n,'full attn pairs',n**2/1e6,'M; KV per token 7B (32L,32 heads*128, fp16)',n*2*32*4096*2/1e9,'GB')
# page: 20 page doc, 1000 tokens per page at 1344 px
print('M2 doc 40 pages x 1024 tok',40*1024,'; x 4096 hi-res',40*4096)
# per-page token needed for text height: 10pt text on A4 at 150dpi: x-height ~ 10px; patch 14 px
print('M2 A4 at 100dpi',int(8.27*100),int(11.69*100), toks(827//14*14,1169//14*14,14),'tok; at 200 dpi',toks(1654//14*14,2338//14*14,14))
# M3 DDIM on gaussian data N(0,s2) exact score; compare steps
s=2.0; T=1000
ab=lambda t:np.cos(0.5*math.pi*(t/T+0.008)/1.008)**2/np.cos(0.5*math.pi*0.008/1.008)**2
def ddim(steps,n=200000):
    x=rng.standard_normal(n); ts=np.linspace(T-1,0,steps+1)
    for i in range(steps):
        a=ab(ts[i]); a2=ab(ts[i+1]) if i<steps-1 else 1.0
        var=a*s*s+(1-a)   # marginal var of x_t
        # exact eps prediction: E[eps|x_t]=sqrt(1-a) x_t/var
        eps=np.sqrt(1-a)*x/var; x0=(x-np.sqrt(1-a)*eps)/np.sqrt(a)
        x=np.sqrt(a2)*x0+np.sqrt(1-a2)*eps
    return x
for st in [2,4,10,50]:
    x=ddim(st); print('M3 steps',st,'std',round(x.std(),3),'target',s)
# M4 guidance diversity: mixture of 3 modes with conditioning c = mode 0 ; guided score approx
# conditional dist N(0,1) at mode 0 (width 0.5); unconditional mixture of 3 modes at -3,0,3 width .5
# Gaussian guidance analytic: tilted density p(x|c)^{1+w}/p(x)^w. Use grid
x=np.linspace(-8,8,4001)
def g(m,s):return np.exp(-(x-m)**2/(2*s*s))/(s*np.sqrt(2*np.pi))
# class c has a within-class mixture of two sub-styles: modes at -0.8 and 0.8 (width 0.3); other classes at +-4
pc=0.5*g(-0.8,0.3)+0.5*g(0.8,0.3); pu=(pc+g(-4,0.5)+g(4,0.5)+g(-8+0.0+0.5,0.5)*0)/3.0
for w in [0,1,3,7]:
    q=pc**(1+w)/pu**w; q/=np.trapz(q,x)
    mean=np.trapz(q*x,x); sd=np.sqrt(np.trapz(q*(x-mean)**2,x))
    mass_left=np.trapz(q[x<0],x[x<0]); ent=-np.trapz(q*np.log(q+1e-300),x)
    print('M4 w',w,'sd',round(sd,3),'P(left style)',round(mass_left,3),'entropy',round(ent,3))
# M5 moderation cascade: fast classifier (cost 1, thresholds) then LLM (cost 50) then human (cost 2000)
n=10**6; prev=0.01
# classifier scores: pos ~ N(2,1) neg ~ N(0,1); send to LLM if score in band
from scipy.stats import norm
for lo,hi in [(0.5,2.5),(1.0,2.0),(-0.5,3.0)]:
    pos=n*prev;neg=n-pos
    frac_pos_band=norm.cdf(hi,2,1)-norm.cdf(lo,2,1); frac_neg_band=norm.cdf(hi,0,1)-norm.cdf(lo,0,1)
    llm=pos*frac_pos_band+neg*frac_neg_band
    auto_rm=pos*(1-norm.cdf(hi,2,1))+neg*(1-norm.cdf(hi,0,1)); 
    missed=pos*norm.cdf(lo,2,1); 
    cost=n*1+llm*50
    print('M5 band',lo,hi,'LLM calls',int(llm),'frac',round(llm/n,3),'auto-removed pos',int(pos*(1-norm.cdf(hi,2,1))),'auto-removed neg (false)',int(neg*(1-norm.cdf(hi,0,1))),'missed pos',int(missed),'cost',int(cost))
# M6 modality gap
d=64; 
img=rng.standard_normal((2000,d))*0.3+ np.r_[np.ones(d)*0.15]
txt=rng.standard_normal((2000,d))*0.3- np.r_[np.ones(d)*0.15]
# paired signal: shared latent
z=rng.standard_normal((2000,d)); img=z+rng.standard_normal((2000,d))*0.8+0.7; txt=z+rng.standard_normal((2000,d))*0.8-0.7
n_=lambda a:a/np.linalg.norm(a,axis=1,keepdims=True); I=n_(img);Tt=n_(txt)
print('M6 gap',np.linalg.norm(I.mean(0)-Tt.mean(0)))
S=I@Tt.T; r_i2t=(S.argmax(1)==np.arange(2000)).mean()
# mixed index: images+text in one index; text query; rank items
idx=np.vstack([I,Tt]); q=Tt[:500]; sc=q@idx.T; top10=np.argsort(-sc,1)[:,:10]; frac_text=(top10>=2000).mean()
print('M6 i2t top1',r_i2t,'fraction of top-10 for a text query that are text items',frac_text,'within-modality cos',np.mean(np.sum(Tt[:500]*Tt[500:1000],1)),'cross matched cos',np.mean(np.sum(I[:500]*Tt[:500],1)))
Ic=n_(img-img.mean(0));Tc=n_(txt-txt.mean(0)); idx=np.vstack([Ic,Tc]);q=Tc[:500];top10=np.argsort(-(q@idx.T),1)[:,:10];print('M6 centred text frac',(top10>=2000).mean(),'i2t top1',((Ic@Tc.T).argmax(1)==np.arange(2000)).mean())
# index size video frames
frames=1e9*3600/ (1/1)  # skip
N=10_000*3600  # 10k hours at 1 fps
print('M6 frames',N,'fp16 768d GB',N*768*2/1e9,'PQ 64B GB',N*64/1e9)
# M7 contrastive decoding toy
p_img=np.array([0.5,0.4,0.1]); p_noimg=np.array([0.9,0.07,0.03])   # tokens: A prior-favoured, B image-supported, C
for a in [0,0.5,1,2]:
    s=(1+a)*np.log(p_img)-a*np.log(p_noimg); p=np.exp(s-s.max());p/=p.sum(); print('M7 alpha',a,np.round(p,3))
