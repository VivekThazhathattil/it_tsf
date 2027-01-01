import numpy as np, math, asyncio
rng=np.random.default_rng(1)
# V6 shallow fusion bias toy: true word either rare drug (in list) or common confusable
# acoustic log-score margin m ~ N(mu,1): positive favours true word. Bias b added to list word.
def run(b,n=200000,p_list_true=0.5,mu=0.5,s=1.5):
    true_list=rng.random(n)<p_list_true
    m=rng.normal(mu,s,n)           # margin favouring the TRUE word
    # if true word is list word: score_list-score_other = m + b ; else = -m + b
    d=np.where(true_list,m+b,-m+b)
    pick_list=d>0
    err=np.where(true_list,~pick_list,pick_list)
    return err[true_list].mean(), err[~true_list].mean()
for b in [0,0.5,1,2,3]:
    miss,fa=run(b); print('V6 b',b,'miss list word',round(miss,3),'false insertion of list word',round(fa,3))
# list size effect: with L list words, each a competitor; chance a spurious word is boosted
# V13 DER
def der(ref,hyp,total):
    # ref/hyp: arrays per 10ms frame of speaker label (-1 silence) ; optimal mapping via brute force
    import itertools
    labs_r=sorted(set(ref)-{-1});labs_h=sorted(set(hyp)-{-1});best=None
    for perm in itertools.permutations(labs_h,min(len(labs_r),len(labs_h))):
        mp=dict(zip(labs_r,perm)); conf=0;
        sp=(ref!=-1)
        corr=sum(((ref==r)&(hyp==h)).sum() for r,h in mp.items())
        best=corr if best is None else max(best,corr)
    spk=(ref!=-1).sum(); miss=((ref!=-1)&(hyp==-1)).sum(); fa=((ref==-1)&(hyp!=-1)).sum()
    conf=((ref!=-1)&(hyp!=-1)).sum()-best
    return (miss+fa+conf)/spk, miss/spk, fa/spk, conf/spk
ref=np.array([0]*300+[1]*200+[-1]*50+[0]*100+[1]*150); hyp=ref.copy()
hyp[290:330]=1; hyp[500:520]=-1; hyp[100:130]=2
print('V13 DER',der(ref,hyp,len(ref)))
# role attribution: cluster ids to roles by content: sym
# V15 LID viterbi
T=60; true=np.array([0]*30+[1]*30)
post=np.clip(0.5+ (np.where(true==0,0.12,-0.12))+rng.normal(0,0.35,T),0.02,0.98)  # P(lang0)
def vit(post,pen):
    ll=np.log(np.vstack([post,1-post]).T); T=len(post); sc=ll[0].copy(); bp=np.zeros((T,2),int)
    for t in range(1,T):
        new=np.zeros(2)
        for j in range(2):
            c=[sc[i]-(pen if i!=j else 0) for i in range(2)]; bp[t,j]=int(np.argmax(c)); new[j]=max(c)+ll[t,j]
        sc=new
    p=[int(np.argmax(sc))]
    for t in range(T-1,0,-1): p.append(bp[t,p[-1]])
    return np.array(p[::-1])
for pen in [0,2,4,8]:
    p=vit(post,pen); print('V15 pen',pen,'switches',(np.diff(p)!=0).sum(),'frame err',(p!=true).mean())
# V17 HOL blocking
pps=50
for loss in [0.005,0.01,0.02,0.05]:
    print('V17 loss',loss,'expected losses/s',pps*loss,'P(>=1 loss in a 1s)',1-(1-loss)**pps)
# V14 dubbing: syllables
en=180; es=en*1.15; print('V14 Spanish needs',es,'syll/min vs rate; speed-up required to fit if natural rate same: 1.15')
# V12 asyncio
async def tts_stream(q,log):
    try:
        for i in range(100):
            await asyncio.sleep(0.01); await q.put(i)
    except asyncio.CancelledError:
        log.append('upstream cancelled at chunk %d'%i); raise
async def main():
    q=asyncio.Queue(); log=[]
    up=asyncio.create_task(tts_stream(q,log))
    async def client():
        got=0
        while True:
            await q.get(); got+=1
            if got==10: return got
    n=await client(); up.cancel()
    try: await up
    except asyncio.CancelledError: pass
    return n,log
print('V12',asyncio.run(main()))
