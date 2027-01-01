import numpy as np, networkx as nx, itertools
exec(open('s25b.py').read().split('# classification')[0])
D=nx.DiGraph([('a','b'),('b','c'),('c','a'),('b','d'),('c','d')]);E=list(D.edges);n=len(D);msz=len(maxmatch(D))//2
mm=[set(s) for s in itertools.combinations(E,msz) if len({u for u,v in s})==msz and len({v for u,v in s})==msz]
print(n,msz,ND(D),len(mm))
for e in E:
    k=sum(e in M for M in mm);print(e,k,len(mm),'critical' if k==len(mm) else 'redundant' if k==0 else 'ordinary')
for v in D:
    un=sum(all(vv!=v for _,vv in M) for M in mm);print(v,un,'critical' if un==len(mm) else 'redundant' if un==0 else 'intermittent')
# verify Kalman rank for driver sets of size N_D random weights
rg=np.random.default_rng(0)
idx={u:i for i,u in enumerate(D)}
def rank_with(drivers):
    A=np.zeros((n,n))
    for u,v in D.edges:A[idx[v],idx[u]]=rg.standard_normal()
    B=np.zeros((n,len(drivers)))
    for j,d in enumerate(drivers):B[idx[d],j]=1
    M=[B]
    for _ in range(n-1):M.append(A@M[-1])
    return np.linalg.matrix_rank(np.hstack(M),tol=1e-9)
for ds in itertools.combinations(D,ND(D)):print(ds,rank_with(ds))
