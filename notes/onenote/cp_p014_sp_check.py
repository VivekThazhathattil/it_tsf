import itertools
def isprefix(a,b): return b.startswith(a)
def analyze(C):
    C=set(C)
    # Sardinas-Patterson with graph
    def dang(A,B):  # suffixes w with a w = b, a in A,b in B, a!=b
        return {b[len(a):] for a in A for b in B if b.startswith(a) and a!=b}
    S1=dang(C,C)
    nodes={}; stack=list(S1); seen=set(S1); edges={}
    ud=True
    while stack:
        s=stack.pop()
        if s in C or s=='': ud=False
        nxt=dang(C,{s})|dang({s},C)
        nxt={t for t in nxt if t!=''} if True else nxt
        edges[s]=nxt
        for t in nxt:
            if t not in seen: seen.add(t); stack.append(t)
    return ud,S1,edges
def hascycle(S1,edges):
    color={}
    def dfs(u):
        color[u]=1
        for v in edges.get(u,()):
            if color.get(v)==1: return True
            if v not in color and dfs(v): return True
        color[u]=2; return False
    return any(dfs(s) for s in S1 if s not in color)
words=[''.join(p) for L in range(1,5) for p in itertools.product('01',repeat=L)]
from fractions import Fraction
res=[]
for k in range(2,6):
    for C in itertools.combinations(words,k):
        if sum(Fraction(1,2**len(c)) for c in C)!=1: continue
        if any(isprefix(a,b) for a in C for b in C if a!=b)==False: continue
        ud,S1,edges=analyze(C)
        if ud: res.append((C,hascycle(S1,edges)))
print(len(res), [r for r in res if not r[1]][:10]); print(res[:5])
