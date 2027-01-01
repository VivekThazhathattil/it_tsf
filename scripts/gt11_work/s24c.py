import numpy as np, networkx as nx
rng=np.random.default_rng(5)
exec(open('s24b.py').read().split('def Lap')[1].split('G2=')[0].join(['def Lap','']) if False else '')
def Lap(n,E,w):
    L=np.zeros((n,n))
    for (a,b),x in zip(E,w):L[a,a]+=x;L[b,b]+=x;L[a,b]-=x;L[b,a]-=x
    return L
def sparsify(E,q,p,rg):
    idx=rg.choice(len(E),size=q,p=p);w=np.zeros(len(E))
    for i in idx:w[i]+=1/(q*p[i])
    return w
D=nx.barbell_graph(30,0);ED=list(D.edges);Ld=Lap(60,ED,np.ones(len(ED)));Lpd=np.linalg.pinv(Ld)
Rd=np.array([Lpd[a,a]+Lpd[b,b]-2*Lpd[a,b] for a,b in ED]);pd_=Rd/Rd.sum();l0=np.linalg.eigvalsh(Ld)[1]
for q in (300,1000,3000):
    l=[];kept=[]
    for _ in range(100):
        w=sparsify(ED,q,pd_,rng);l.append(np.linalg.eigvalsh(Lap(60,ED,w))[1]);kept.append((w>0).sum())
    print('q',q,'mean distinct edges',np.mean(kept),'of',len(ED),'lambda2 mean',np.mean(l),'min',np.min(l),'max',np.max(l),'true',l0)
# uniform sampling with same number of distinct edges kept ~
for pk in (0.2,0.5):
    l=[]
    for _ in range(200):
        keep=rng.random(len(ED))<pk;l.append(np.linalg.eigvalsh(Lap(60,ED,np.where(keep,1/pk,0)))[1])
    print('uniform p',pk,'frac lambda2<1e-9',np.mean(np.array(l)<1e-9),'mean',np.mean(l))
