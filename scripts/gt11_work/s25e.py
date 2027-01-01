import numpy as np, networkx as nx, itertools, math, sympy as sp
# exact DB fixation, donation game
def fixprob(G,b,c,delta):
    n=len(G);nodes=list(G);idx={u:i for i,u in enumerate(nodes)};nb=[[idx[v] for v in G[u]] for u in nodes]
    S=2**n;P=np.zeros((S,S))
    def pay(s,i):
        k=len(nb[i]);return b*sum((s>>j)&1 for j in nb[i])-c*k*((s>>i)&1)
    for s in range(S):
        if s==0 or s==S-1:P[s,s]=1;continue
        F=[1+delta*pay(s,i) for i in range(n)]
        for i in range(n):  # i dies (prob 1/n), neighbours compete
            tot=sum(F[j] for j in nb[i])
            for j in nb[i]:
                s2=(s&~(1<<i))|(((s>>j)&1)<<i);P[s,s2]+=F[j]/tot/n
    # absorption prob into all-C
    Q=P[1:S-1,1:S-1];r=P[1:S-1,S-1];h=np.linalg.solve(np.eye(S-2)-Q,r)
    start=[1<<i for i in range(n)];return np.mean([h[s-1] for s in start])
def crit(G,b0=None):
    n=len(G);k=2*G.number_of_edges()//n
    f=lambda b:(fixprob(G,b,1,1e-4)-fixprob(G,b,1,0))/1e-4
    lo,hi=0.5,40
    from scipy.optimize import brentq
    return brentq(f,lo,hi,xtol=1e-6)
for name,G in (('cycle N=6',nx.cycle_graph(6)),('cycle N=8',nx.cycle_graph(8)),('cycle N=10',nx.cycle_graph(10)),('cube N=8 k=3',nx.hypercube_graph(3)),('complete N=6',nx.complete_graph(6))):
    n=len(G);k=2*G.number_of_edges()//n
    try:
        bc=crit(G);th=(n-2)/(n/k-2) if n/k!=2 else float('inf')
        print(name,'critical b/c numeric',round(bc,3),'formula (N-2)/(N/k-2)',th)
    except Exception as e:print(name,'no root in [0.5,40]:',e,'formula',(n-2)/(n/k-2) if n/k!=2 else 'inf')
# neutral check: delta=0 fixation = 1/N
print(fixprob(nx.cycle_graph(6),3,1,0),1/6)
# Nowak-May
def nowak_may(L,b,steps,seed,init=0.9):
    rg=np.random.default_rng(seed);S=(rg.random((L,L))<init).astype(int)  # 1=C
    sh=[(dx,dy) for dx in (-1,0,1) for dy in (-1,0,1)]
    for t in range(steps):
        pay=np.zeros((L,L))
        for dx,dy in sh:
            if (dx,dy)==(0,0):
                nbS=S
            else:nbS=np.roll(np.roll(S,dx,0),dy,1)
            # payoff of focal vs neighbour: C-C 1, D-C b, else 0 ; self-interaction: C gets 1 ,D 0
            pay+=np.where(S==1,np.where(nbS==1,1,0),np.where(nbS==1,b,0))
        best=pay.copy();new=S.copy();bp=pay.copy()
        for dx,dy in sh:
            if (dx,dy)==(0,0):continue
            pn=np.roll(np.roll(pay,dx,0),dy,1);sn=np.roll(np.roll(S,dx,0),dy,1);m=pn>bp
            new=np.where(m,sn,new);bp=np.where(m,pn,bp)
        S=new
    return S.mean()
for b in (1.05,1.5,1.7,1.9,2.1):
    print('Nowak-May b',b,[round(nowak_may(100,b,200,s),3) for s in (1,2,3)])
# replicator snowdrift
x,b,c=sp.symbols('x b c',positive=True);fC=x*(b-c/2)+(1-x)*(b-c);fD=x*b;print(sp.solve(sp.Eq(fC,fD),x),sp.simplify(sp.solve(sp.Eq(fC,fD),x)[0]-(b-c)/(b-c/2)))
