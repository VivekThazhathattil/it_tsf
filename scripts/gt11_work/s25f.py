import numpy as np, networkx as nx, itertools
from scipy.optimize import linprog, linear_sum_assignment
V=np.array([[12,4,2],[8,7,6],[7,5,2]]);n=3
r,cc=linear_sum_assignment(-V);print('opt assign buyer->seller',list(zip(r,cc)),'welfare',V[r,cc].sum())
# dual LP: min sum u + sum p ; u_i+p_j>=v_ij, p>=0 (minimal prices: minimise sum p)
# variables u(3),p(3); minimise sum p subject to optimal welfare: use sum u + sum p min first, then min sum p
A=[];bb=[]
for i in range(n):
    for j in range(n):
        row=np.zeros(2*n);row[i]=-1;row[n+j]=-1;A.append(row);bb.append(-V[i,j])
cost=np.ones(2*n);res=linprog(cost,A_ub=A,b_ub=bb,bounds=[(0,None)]*(2*n));print('dual value',res.fun,'u',res.x[:n],'p',res.x[n:])
# lowest-price market clearing: minimise sum p subject to dual optimal
res2=linprog(np.r_[np.zeros(n),np.ones(n)],A_ub=A,b_ub=bb,A_eq=[np.ones(2*n)],b_eq=[res.fun],bounds=[(0,None)]*(2*n));print('min price vector',res2.x[n:],'payoffs',res2.x[:n])
res3=linprog(np.r_[np.zeros(n),-np.ones(n)],A_ub=A,b_ub=bb,A_eq=[np.ones(2*n)],b_eq=[res.fun],bounds=[(0,None)]*(2*n));print('max price vector',res3.x[n:])
# ascending auction
p=np.zeros(n);it=0
while True:
    pref=[]
    for i in range(n):
        u=V[i]-p;best=np.flatnonzero(u==u.max()) if u.max()>=0 else np.array([],int);pref.append(best)
    B=nx.Graph();B.add_nodes_from([('b',i) for i in range(n)],bipartite=0);B.add_nodes_from([('s',j) for j in range(n)],bipartite=1)
    for i,bs in enumerate(pref):
        for j in bs:B.add_edge(('b',i),('s',j))
    M=nx.bipartite.hopcroft_karp_matching(B,top_nodes=[('b',i) for i in range(n)]);
    print('round',it,'prices',p,'preferred sets',[list(x) for x in pref],'matching size',len(M)//2)
    if len(M)//2==n:break
    # constricted set: via König/alternating from unmatched buyer
    un=[i for i in range(n) if ('b',i) not in M][0];S={('b',un)};T=set();fr=[('b',un)]
    while fr:
        u=fr.pop()
        if u[0]=='b':
            for v in B[u]:
                if v not in T:T.add(v);fr.append(v)
        else:
            if u in M and M[u] not in S:S.add(M[u]);fr.append(M[u])
    for v in T:p[v[1]]+=1
    it+=1
    if it>30:break
# Eisenberg-Noe
def EN(Lmat,e):
    n=len(e);pbar=Lmat.sum(1);Pi=np.where(pbar[:,None]>0,Lmat/np.maximum(pbar[:,None],1e-15),0)
    p=pbar.copy()
    for _ in range(2000):
        pn=np.minimum(pbar,Pi.T@p+e)
        if np.abs(pn-p).max()<1e-14:break
        p=pn
    return p,pbar
n=10
ring=np.zeros((n,n));[ring.__setitem__((i,(i+1)%n),1.) for i in range(n)]
comp=np.ones((n,n))/(n-1);np.fill_diagonal(comp,0)
for s in (0.2,0.6,1.0,1.4,2.0,4.0):
    e=np.full(n,0.5);e[0]-=s;e=np.maximum(e,0)  # shock removes external assets (can't go below 0) -> extra loss ignored
    out=[]
    for Lm in (ring,comp):
        p,pbar=EN(Lm,e);out.append((int((p<pbar-1e-9).sum()),round(float((pbar-p).sum()),4)))
    print('shock s',s,'ring (defaults, shortfall)',out[0],'complete',out[1])
