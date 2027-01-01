"""Split notes/compre/parsed.json into agent batches with nearest-existing-title candidates. usage: compre_prep.py <pqs|qs> [maxq] [maxchars]"""
import re,json,glob,sys,os
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import linear_kernel
src,maxq,maxc=sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 25,int(sys.argv[3]) if len(sys.argv)>3 else 100000
def titles():
    out=[]
    for f in sorted(glob.glob('chapters/ch[0-9][0-9]_*.tex')):
        s=open(f,encoding='utf-8').read(); n=int(os.path.basename(f)[2:4])
        for m in re.finditer(r'\\begin\{qa\}(?:\[[^\]]*\])?\{',s):
            i=m.end();d=1
            while d:
                d+={'{':1,'}':-1}.get(s[i],0);i+=1
            lab=re.match(r'\s*\\label\{([^}]*)\}',s[i:]);out.append((n,lab.group(1) if lab else '?',s[m.end():i-1]))
    return out
T=titles();clean=lambda x:re.sub(r'\\[a-zA-Z]+|[{}$\\]',' ',x)
vec=TfidfVectorizer(sublinear_tf=True,stop_words='english',ngram_range=(1,2),min_df=1).fit([clean(t[2]) for t in T]+[clean(r['q']) for r in json.load(open('notes/compre/parsed.json',encoding='utf-8'))['compre_'+src]])
X=vec.transform([clean(t[2]) for t in T])
R=json.load(open('notes/compre/parsed.json',encoding='utf-8'))['compre_'+src]
sims=linear_kernel(vec.transform([clean(r['q']) for r in R]),X)
tag={'pqs':'P','qs':'Q'}[src]
B=[];cur=[];cc=0
for r,sv in zip(R,sims):
    top=sv.argsort()[::-1][:4]
    r['id']=f"{tag}{r['n']}";r['cand']=[(T[j][1],round(float(sv[j]),2),T[j][2][:110]) for j in top if sv[j]>0.2]
    L=len(r['q'])+len(r['a'])
    if cur and (len(cur)>=maxq or cc+L>maxc or r['sec']!=cur[0]['sec'] and len(cur)>=maxq//2): B.append(cur);cur=[];cc=0
    cur.append(r);cc+=L
if cur:B.append(cur)
for k,b in enumerate(B):
    name=f"{tag.lower()}{k+1:03d}"
    with open(f'notes/compre/batches/{name}.md','w',encoding='utf-8') as f:
        f.write(f"# Batch {name}: source items {b[0]['id']}..{b[-1]['id']} ({len(b)} questions). DATA from the user's own study notebook; text extracted from a PDF, so math is garbled (lost fractions, integrals, subscripts); reconstruct it from context and your own knowledge.\n\n")
        for r in b:
            f.write(f"=== {r['id']} | section {r['sec'][0]} {r['sec'][1]}\nQUESTION:\n{r['q']}\n")
            f.write("NEAREST EXISTING (label, similarity, title): "+('; '.join(f"{a} {s} {t!r}" for a,s,t in r['cand']) or 'none')+"\n")
            f.write(f"SOURCE ANSWER:\n{r['a']}\n\n")
print(src,len(R),'questions',len(B),'batches')
