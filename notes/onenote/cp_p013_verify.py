import numpy as np, itertools, math
from scipy.optimize import minimize_scalar
from scipy.stats import nbinom
H=lambda p:-sum(x*np.log2(x) for x in np.atleast_1d(p) if x>0)
def rate(Adj):
    d=Adj.sum(1); mu=d/d.sum(); return float((mu*np.log2(d)).sum()), d
# P301
A=np.array([[0,1,1],[1,0,0],[0,1,0]],float); ev=np.linalg.eigvals(A); lam=max(ev.real); print('lam',lam,np.log2(lam),ev)
f=lambda a:-(H([a,1-a])/(3-a)); r=minimize_scalar(f,bounds=(1e-6,1-1e-6),method='bounded'); print('alpha*',r.x,-r.fun,'1/lam^2',1/lam**2)
x=np.array([1,1,0.]);
for n in range(2,41): x=A@x
print('count n=40',x.sum(), (np.log2(x.sum())/40))
# brute force check n=6
def valid(s):
    import re
    if '000' in s: return False
    if s.startswith('000'): return False
    idx=[i for i,c in enumerate(s) if c=='1']
    return all(b-a-1>=1 for a,b in zip(idx,idx[1:])) and all(b-a-1<=2 for a,b in zip(idx,idx[1:])) and (idx==[] or idx[0]<=2) 
for n in (1,2,3,6):
    c=sum(valid(''.join(t)) for t in itertools.product('01',repeat=n)); x=np.array([1,1,0.])
    for _ in range(n-1): x=A@x
    print(n,c,x.sum())
# P303
for p in (0.1,0.3,0.5):
    q=p*p+(1-p)**2; print('P303',p,1+H(q)-2*H(p) if False else 1+H([q,1-q])-2*H([p,1-p]),H([p,1-p]))
# P305
def grid(moves):
    idx=lambda r,c:3*r+c; Adj=np.zeros((9,9))
    for r in range(3):
        for c in range(3):
            for dr in range(-2,3):
                for dc in range(-2,3):
                    if (dr,dc)!=(0,0) and moves(dr,dc):
                        rr,cc=r+dr,c+dc
                        if 0<=rr<3 and 0<=cc<3: Adj[idx(r,c),idx(rr,cc)]=1
    return Adj
# blocked paths: rook/bishop/queen on 3x3 slides; need blocking-free: sliding moves reach all squares on line (empty board)
king=lambda dr,dc:max(abs(dr),abs(dc))==1
rook=lambda dr,dc:dr==0 or dc==0
bish=lambda dr,dc:abs(dr)==abs(dc)
queen=lambda dr,dc:rook(dr,dc) or bish(dr,dc)
for nm,m in [('king',king),('rook',rook),('bishop',bish),('queen',queen)]:
    Ad=grid(m); h,d=rate(Ad); print(nm,h,sorted(set(d)),d.sum()/2)
Ad=grid(bish); 
import scipy.sparse.csgraph as cg
nc,lab=cg.connected_components(Ad); print('bishop comps',nc,lab)
for k in range(nc):
    s=np.where(lab==k)[0]; sub=Ad[np.ix_(s,s)]; print(k,s+1,rate(sub)[0])
# P306
import networkx as nx
for G in nx.graph_atlas_g():
    if G.number_of_edges()==4 and nx.is_connected(G):
        d=np.array([x for _,x in G.degree()]); mu=d/d.sum(); print('graph',sorted(d),(mu*np.log2(d)).sum())
# P307
d=np.array([3]*8+[4]*12+[5]*6+[6]); print('maze',(d*np.log2(d)).sum()/d.sum(),d.sum(),'mu',3/108,4/108,5/108,6/108)
# brute 3x3x3
Ad=np.zeros((27,27)); co=list(itertools.product(range(3),repeat=3))
for i,a in enumerate(co):
    for j,b in enumerate(co):
        if sum(abs(x-y) for x,y in zip(a,b))==1: Ad[i,j]=1
print('maze brute',rate(Ad)[0])
# P314
for n in (1,2,5,10,50,200):
    k=np.arange(n,n+4000); pm=nbinom.pmf(k-n,n,0.5); print('H(S_n)',n,H(pm),0.5*np.log2(2*np.pi*np.e*2*n))
# P315
P=np.array([[.5,.25,.25],[.25,.5,.25],[.25,.25,.5]]); print('P315',H(P[0]),np.log2(3))
# P313
p1,p2=0.1,0.5; print('P313',(H([p1,1-p1])+H([p2,1-p2]))/2, H([(p1+p2)/2,1-(p1+p2)/2]),H([p1,1-p1]),H([p2,1-p2]))
# P320 quick numeric concavity
P=np.array([[.7,.2,.1],[.1,.6,.3],[.2,.3,.5]]); w,v=np.linalg.eig(P.T); mu=np.real(v[:,0]);mu/=mu.sum()
f=[sum(mu[i]*H(np.linalg.matrix_power(P,n)[i]) for i in range(3)) for n in range(8)]; print('f',np.round(f,4),np.round(np.diff(f,2),5))
# P318/319 random check
rng=np.random.default_rng(1)
def MI(pxy): 
    px=pxy.sum(1);py=pxy.sum(0);m=pxy>0; return (pxy[m]*np.log2(pxy[m]/np.outer(px,py)[m])).sum()
worst=1
for _ in range(2000):
    p1=rng.dirichlet(np.ones(3)); T=[rng.dirichlet(np.ones(3)*0.3,size=3) for _ in range(3)]
    J=np.einsum('a,ab,bc,cd->abcd',p1,*T)
    m=lambda i,j:J.sum(axis=tuple(k for k in range(4) if k not in (i,j))) 
    d=MI(m(0,3))+MI(m(1,2))-MI(m(0,2))-MI(m(1,3)); worst=min(worst,d)
print('chain ineq min slack',worst)
# P302 example
for pv in ([0.9,0.1],[0.5,0.3,0.2]):
    k=np.arange(1,200000); E=0; EN=0
    for pi in pv:
        g=pi*(1-pi)**(k-1); E+=pi*(g*np.log2(k)).sum(); EN+=pi*(g*k).sum()
    print('P302',pv,'EN',EN,'ElogN',E,'H',H(pv))
