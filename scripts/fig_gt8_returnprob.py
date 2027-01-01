import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import numpy as np,networkx as nx,matplotlib.pyplot as plt,figstyle as fs
ts=np.logspace(0,3.2,60)
Lr=2000;lam1=2-2*np.cos(2*np.pi*np.arange(Lr)/Lr)
f1=np.array([np.mean(np.exp(-t*lam1)) for t in ts])
def sierp(k):
    def rec(a,b,c,lev,E):
        if lev==0:E.update({frozenset((a,b)),frozenset((b,c)),frozenset((a,c))});return
        ab=((a[0]+b[0])//2,(a[1]+b[1])//2);bc=((b[0]+c[0])//2,(b[1]+c[1])//2);ca=((c[0]+a[0])//2,(c[1]+a[1])//2)
        rec(a,ab,ca,lev-1,E);rec(ab,b,bc,lev-1,E);rec(ca,bc,c,lev-1,E)
    E=set();s=2**k;rec((0,0),(s,0),(0,s),k,E);return nx.convert_node_labels_to_integers(nx.Graph([tuple(e) for e in E]))
def ret(G,ts):
    L=nx.laplacian_matrix(G).toarray().astype(float);w=np.linalg.eigvalsh(L);return np.array([np.mean(np.exp(-t*w)) for t in ts])
Gg=sierp(7);rg=ret(Gg,ts);Gr=nx.random_regular_graph(3,2000,seed=1);rr=ret(Gr,ts)
fig,ax=plt.subplots(figsize=(4.6,3.4))
ax.loglog(ts,f1,'k-',label='ring ($d_s=1$)');ax.loglog(ts,f1**2,'r--',label='square torus ($d_s=2$)');ax.loglog(ts,f1**3,'b-.',label='cubic torus ($d_s=3$)')
ax.loglog(ts,rg,'c:',lw=1.6,label='Sierpinski gasket');ax.loglog(ts,rr,'m-',lw=1,label='random 3-regular')
ax.set_xlim(1,1.6e3);ax.set_ylim(1e-9,1);ax.set_xlabel('diffusion time $t$');ax.set_ylabel('return probability density $p_t(i,i)$')
ax.legend(fontsize=7,loc='lower left',frameon=False)
fs.save(fig,'ch35_gt_returnprob',params=dict(ring=Lr,sierpinski_level=7,rr=(3,2000)))
m=(ts>8)&(ts<150)
for nm,y in [('ring',f1),('2d',f1**2),('3d',f1**3),('gasket',rg),('rr3',rr)]:
    print(nm,np.polyfit(np.log(ts[m]),np.log(y[m]),1)[0])
