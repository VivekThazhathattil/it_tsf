import numpy as np, itertools, networkx as nx
def rips_persistence(P,maxdim=1):
    n=len(P);D=np.linalg.norm(P[:,None]-P[None],axis=2)
    simp=[((0.0,0,(i,))) for i in range(n)]
    for i,j in itertools.combinations(range(n),2):simp.append((D[i,j],1,(i,j)))
    if maxdim>=1:
        for t in itertools.combinations(range(n),3):simp.append((max(D[a,b] for a,b in itertools.combinations(t,2)),2,t))
    simp.sort(key=lambda s:(s[0],s[1],s[2]))
    index={s[2]:k for k,s in enumerate(simp)}
    cols=[]
    for f,d,s in simp:
        cols.append(set() if d==0 else {index[tuple(x for x in s if x!=v)] for v in s})
    low={};pairs=[]
    for k in range(len(simp)):
        c=cols[k]
        while c and max(c) in low:c=c^cols[low[max(c)]]
        cols[k]=c
        if c:low[max(c)]=k
    paired=set()
    bars={0:[],1:[]}
    for l,k in low.items():
        paired.add(l);paired.add(k)
        d=simp[l][1];b,dth=simp[l][0],simp[k][0]
        if d in bars and dth>b+1e-12:bars[d].append((b,dth))
    for k,s in enumerate(simp):
        if k not in paired and s[1] in bars:bars[s[1]].append((s[0],np.inf))
    return bars,D
def betti_direct(P,eps):
    n=len(P);D=np.linalg.norm(P[:,None]-P[None],axis=2)
    G=nx.Graph();G.add_nodes_from(range(n));G.add_edges_from((i,j) for i,j in itertools.combinations(range(n),2) if D[i,j]<=eps)
    E=list(G.edges);T=[t for t in itertools.combinations(range(n),3) if all(D[a,b]<=eps for a,b in itertools.combinations(t,2))]
    ei={e:i for i,e in enumerate(E)}
    # rank of boundary d2 over GF(2)
    M=np.zeros((len(E),len(T)),dtype=np.uint8)
    for k,t in enumerate(T):
        for e in itertools.combinations(t,2):M[ei[e],k]=1
    def rank2(M):
        M=M.copy();r=0
        for c in range(M.shape[1]):
            piv=np.flatnonzero(M[r:,c])
            if len(piv)==0:continue
            p=piv[0]+r;M[[r,p]]=M[[p,r]]
            for rr in np.flatnonzero(M[:,c]):
                if rr!=r:M[rr]^=M[r]
            r+=1
            if r==M.shape[0]:break
        return r
    b0=nx.number_connected_components(G);b1=len(E)-(n-b0)-rank2(M) if len(T) else len(E)-(n-b0)
    return b0,b1
def cloud(seed=4):
    r=np.random.default_rng(seed)
    t1=np.sort(r.uniform(0,2*np.pi,10));t2=np.sort(r.uniform(0,2*np.pi,8))
    P=np.vstack([np.c_[np.cos(t1),np.sin(t1)]+0.05*r.standard_normal((10,2)),np.c_[3+0.5*np.cos(t2),0.5*np.sin(t2)]+0.03*r.standard_normal((8,2))])
    return P
if __name__=='__main__':
    P=cloud();bars,D=rips_persistence(P)
    print('H0 bars',len(bars[0]),'finite',sorted(round(d,3) for b,d in bars[0] if np.isfinite(d))[-5:],'infinite',sum(np.isinf(d) for b,d in bars[0]))
    mst=sorted(d['weight'] for _,_,d in nx.minimum_spanning_tree(nx.from_numpy_array(D)).edges(data=True));print('MST weights top',[round(w,3) for w in mst[-5:]],'n edges',len(mst))
    print('H0 finite deaths == MST weights?',np.allclose(sorted(d for b,d in bars[0] if np.isfinite(d)),mst))
    print('H1 bars',[(round(b,3),round(d,3) if np.isfinite(d) else d,round(d-b,3)) for b,d in sorted(bars[1],key=lambda x:-(x[1]-x[0]))])
    for eps in (0.3,0.6,1.0,1.3,1.8,2.2):
        b0,b1=betti_direct(P,eps);cnt0=sum(1 for b,d in bars[0] if b<=eps<d);cnt1=sum(1 for b,d in bars[1] if b<=eps<d);print('eps',eps,'direct (b0,b1)',(b0,b1),'from barcode',(cnt0,cnt1))
    # stability
    r=np.random.default_rng(9);eta=0.02;Q=P+r.uniform(-eta,eta,P.shape)/np.sqrt(2)  # displacement <= eta
    disp=np.linalg.norm(Q-P,axis=1).max();bq,_=rips_persistence(Q)
    long=lambda B:sorted([x for x in B[1] if x[1]-x[0]>0.3],key=lambda x:x[0])
    print('max displacement',disp,'long H1 bars P',long(bars),'Q',long(bq))
