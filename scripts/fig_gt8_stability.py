import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import numpy as np,networkx as nx,scipy.linalg as sla,matplotlib.pyplot as plt,figstyle as fs
k=6;G=nx.Graph();blocks=[list(range(b*k,(b+1)*k)) for b in range(4)]
for B in blocks:G.add_edges_from([(a,b) for i,a in enumerate(B) for b in B[i+1:]])
for p,q in [(0,1),(2,3)]:
    for s in range(3):G.add_edge(blocks[p][s],blocks[q][s])
G.add_edge(blocks[1][5],blocks[2][5]);n=24
A=nx.to_numpy_array(G,nodelist=range(n));d=A.sum(1);P=A/d[:,None];pi=d/d.sum();Lrw=np.eye(n)-P
w,V=np.linalg.eig(Lrw);o=np.argsort(w.real);w=w.real[o];V=V[:,o].real;Vi=np.linalg.inv(V)
def stab(part,t):
    R=(V*np.exp(-t*w))@Vi;return sum(sum(pi[i]*R[i,j] for i in S for j in S)-pi[S].sum()**2 for S in part)
parts={'singletons':[[i] for i in range(n)],'4 cliques':blocks,'2 halves':[blocks[0]+blocks[1],blocks[2]+blocks[3]]}
ts=np.logspace(-2,3,300);R={k_:np.array([stab(p,t) for t in ts]) for k_,p in parts.items()}
fig,ax=plt.subplots(figsize=(4.6,3.2))
for (nm,y),c,ls in zip(R.items(),'krb',['-','--','-.']):ax.semilogx(ts,y,c+ls,label=nm)
ax.set_xlabel('Markov time $t$');ax.set_ylabel('Markov stability $r(t)$');ax.legend(fontsize=7,frameon=False)
fs.save(fig,'ch36_gt_stability',params=dict(cliques=4,k=k,links='3 within pair, 1 between pairs'))
c1=ts[np.argmax(R['4 cliques']>R['singletons'])];c2=ts[np.argmax(R['2 halves']>R['4 cliques'])];print('cross singles->cliques',c1,'cliques->halves',c2)
print('eigs',w[:5],'times',1/w[1:4])
