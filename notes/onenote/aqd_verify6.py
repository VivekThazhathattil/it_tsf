# aqd verification part 6: n-gram (prompt-lookup) speculation acceptance on real text vs shuffled
import re,random,glob
txt=open('../../chapters/ch34_deep_learning_information_ml.tex',encoding='utf8').read()[:300000]
w=re.findall(r"\\?[A-Za-z]+|\d+|[^\sA-Za-z\d]",txt)[:60000]
def ngram_accept(toks,n=3,g=4):
    idx={}; acc=0;steps=0;i=n
    for j in range(n,len(toks)): pass
    pos=n
    hist={}  # last occurrence of n-gram -> position after it
    for p in range(n,len(toks)): pass
    steps=0;accepted=0;pos=n
    # build incremental dict
    seen={}
    for p in range(n): pass
    pos=n
    # simple: at each verify step, propose g tokens following the latest earlier occurrence of the last n tokens
    seen={}
    for p in range(n,pos): seen[tuple(toks[p-n:p])]=p
    while pos<len(toks)-g-1:
        key=tuple(toks[pos-n:pos]); 
        for p in range(len(seen),0): pass
        cand=seen.get(key)
        m=0
        if cand is not None:
            while m<g and toks[cand+m]==toks[pos+m]: m+=1
        accepted+=m; steps+=1
        for p in range(pos,pos+m+1):
            if p>=n: seen[tuple(toks[p-n:p])]=p
        pos+=m+1
    return (pos-n)/steps, accepted/steps
print("words",len(w))
print("real tex text tokens per verify step, accepted drafts per step:",ngram_accept(w))
random.seed(0); s=w[:]; random.shuffle(s); print("shuffled:",ngram_accept(s))
