import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, numpy as np, networkx as nx, matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
def node(ax,p,l,c='k'): ax.plot(*p,'o',ms=15,mfc='w',mec=c,zorder=3); ax.text(*p,l,ha='center',va='center',zorder=4,fontsize=9)
def clean(ax): ax.set_aspect('equal'); ax.axis('off')
# 1 Konigsberg multigraph (nodes: A island, B north bank, C south bank, D east island)
fig,ax=plt.subplots(figsize=(3.6,3.2));P=dict(A=(0,0),B=(0,1.3),C=(0,-1.3),D=(1.8,0))
def arc(u,v,rad,c='k'): ax.add_patch(FancyArrowPatch(P[u],P[v],arrowstyle='-',connectionstyle=f'arc3,rad={rad}',color=c,lw=1.4,shrinkA=8,shrinkB=8))
arc('A','B',0.25);arc('A','B',-0.25);arc('A','C',0.25);arc('A','C',-0.25);arc('A','D',0);arc('B','D',0);arc('C','D',0)
for k,p in P.items(): node(ax,p,k,'r' if k in 'BCD' else 'b')
ax.text(-0.9,0,r'$d=5$',color='b',ha='center');ax.text(0.25,1.55,r'$d=3$',color='r');ax.text(0.25,-1.7,r'$d=3$',color='r');ax.text(2.1,0.25,r'$d=3$',color='r')
ax.set_xlim(-1.3,2.6);ax.set_ylim(-2,1.9);clean(ax);fs.save(fig,'ch35_gt_konigsberg',params={'graph':'Konigsberg multigraph'})
# 2 cubic pair K33 vs prism + cospectral pair
fig,axs=plt.subplots(1,2,figsize=(5.6,2.8))
ang=lambda n,r,o=0:{i:(r*np.cos(o+2*np.pi*i/n),r*np.sin(o+2*np.pi*i/n)) for i in range(n)}
ax=axs[0];K=nx.complete_bipartite_graph(3,3);pos={0:(-1,1),1:(-1,0),2:(-1,-1),3:(1,1),4:(1,0),5:(1,-1)}
nx.draw_networkx_edges(K,pos,ax=ax,width=1.2);[node(ax,pos[i],str(i),'k') for i in K];ax.set_xlim(-1.4,1.4);clean(ax)
ax=axs[1];Pr=nx.circular_ladder_graph(3);o=ang(3,1.1,np.pi/2);i_=ang(3,0.5,np.pi/2);pos={**o,**{i+3:i_[i] for i in range(3)}}
col=['r' if (u<3)==(v<3) and (u<3) else 'b' if (u>=3)==(v>=3) and u>=3 else 'k' for u,v in Pr.edges()]
nx.draw_networkx_edges(Pr,pos,ax=ax,width=1.2);[node(ax,pos[i],str(i),'k') for i in Pr];ax.set_xlim(-1.4,1.4);clean(ax)
fs.save(fig,'ch35_gt_cubic_pair',params={'graphs':'K33 and triangular prism'})
# 3 signed graph balanced with two camps
fig,ax=plt.subplots(figsize=(3.6,3.0));pos={0:(-1,0.8),1:(-1,-0.8),2:(1,0.8),3:(1,-0.8)}
E=[(0,1,1),(2,3,1),(0,2,-1),(1,3,-1),(0,3,-1),(1,2,-1)]
for u,v,s in E: ax.plot(*zip(pos[u],pos[v]),color='b' if s>0 else 'r',ls='-' if s>0 else '--',lw=1.6)
for i,p in pos.items(): node(ax,p,str(i))
ax.text(-1,1.25,'camp 1',ha='center');ax.text(1,1.25,'camp 2',ha='center');ax.set_xlim(-1.6,1.6);ax.set_ylim(-1.3,1.6);clean(ax);fs.save(fig,'ch35_gt_balance',params={'signed':'K4 split 2+2'})
# 4 multiplex lambda2(w)
L1=nx.laplacian_matrix(nx.path_graph(5)).toarray().astype(float);I=np.eye(5);w=np.linspace(0,1,201)
l2=[np.linalg.eigvalsh(np.block([[L1+x*I,-x*I],[-x*I,L1+x*I]]))[1] for x in w]
fig,ax=plt.subplots();ax.plot(w,l2,'k-',label=r'supra-Laplacian $\lambda_2$');ax.plot(w,np.minimum(2*w,np.linalg.eigvalsh(L1)[1]),'r--',label=r'$\min(2\omega,\lambda_2(L))$')
ax.set_xlabel(r'inter-layer coupling $\omega$');ax.set_ylabel(r'$\lambda_2$');ax.legend();fs.save(fig,'ch35_gt_multiplex',params={'layers':'two identical P5 layers'})
