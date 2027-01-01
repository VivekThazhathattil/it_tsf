import numpy as np, networkx as nx
from ph import *
P=np.load('ph_cloud.npy');bars,D=rips_persistence(P)
for eta in (0.01,0.03):
    r=np.random.default_rng(9);dv=r.standard_normal(P.shape);dv/=np.linalg.norm(dv,axis=1,keepdims=True);Q=P+eta*dv  # each point moved exactly eta
    bq,_=rips_persistence(Q);long=lambda B:sorted([x for x in B[1] if x[1]-x[0]>0.3],key=lambda x:x[1]-x[0])
    a=long(bars);b=long(bq);print('eta',eta,'H1 long bars P',[(round(x,3),round(y,3)) for x,y in a],'Q',[(round(x,3),round(y,3)) for x,y in b],'max endpoint shift',max(max(abs(x1-x2),abs(y1-y2)) for (x1,y1),(x2,y2) in zip(a,b)))
# critical link check
exec(open('s25b.py').read().split('# classification')[0].split('rg=')[0])
D=nx.DiGraph([('a','b'),('b','c'),('c','a'),('b','d'),('c','d')])
print('N_D',ND(D))
for e in list(D.edges):
    H=D.copy();H.remove_edge(*e);print('remove',e,'N_D',ND(H))
import itertools
idx={u:i for i,u in enumerate(D)};n=len(D);rg=np.random.default_rng(0)
def rank_with(G,drivers,sensors=False):
    A=np.zeros((n,n))
    for u,v in G.edges:A[idx[v],idx[u]]=rg.standard_normal()
    if sensors:
        C=np.zeros((len(drivers),n))
        for j,d in enumerate(drivers):C[j,idx[d]]=1
        M=[C]
        for _ in range(n-1):M.append(M[-1]@A)
        return np.linalg.matrix_rank(np.vstack(M),tol=1e-9)
    B=np.zeros((n,len(drivers)))
    for j,d in enumerate(drivers):B[idx[d],j]=1
    M=[B]
    for _ in range(n-1):M.append(A@M[-1])
    return np.linalg.matrix_rank(np.hstack(M),tol=1e-9)
for s in D:print('sensor',s,'obs rank',rank_with(D,[s],True))
print('N_S (reversed) ',ND(D.reverse()))
