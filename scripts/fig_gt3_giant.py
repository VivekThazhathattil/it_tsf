import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import numpy as np,networkx as nx,matplotlib.pyplot as plt,figstyle as fs
from scipy.optimize import brentq
def S(c): return 0.0 if c<=1 else brentq(lambda s:s-1+np.exp(-c*s),1e-9,1)
cs=np.linspace(0,4,200);fig,ax=plt.subplots(1,2,figsize=(7.4,3.0))
ax[0].plot(cs,[S(c) for c in cs],'k-',label='$S=1-\\mathrm{e}^{-cS}$')
cm=np.linspace(0.2,4,20);res={}
for ls,(n,mk) in zip(['r','b'],[(1000,'o'),(20000,'s')]):
    sm=[np.mean([len(max(nx.connected_components(nx.fast_gnp_random_graph(n,c/n,seed=100*i+int(c*10))),key=len))/n for i in range(5)]) for c in cm]
    ax[0].plot(cm,sm,mk,color=ls,ms=4,mfc='none',label='simulation $n=%d$'%n);res[n]=sm
ax[0].set_xlabel('mean degree $c$');ax[0].set_ylabel('giant-component fraction $S$');ax[0].legend(fontsize=7)
ns=[500,1000,2000,4000,8000,16000,32000,64000];big=[];sec=[]
for n in ns:
    b=[];s2=[]
    for i in range(10):
        cc=sorted((len(x) for x in nx.connected_components(nx.fast_gnp_random_graph(n,1/n,seed=i))),reverse=True);b.append(cc[0]);s2.append(cc[1])
    big.append(np.mean(b));sec.append(np.mean(s2))
ax[1].loglog(ns,big,'ko-',ms=4,label='largest, $c=1$');ax[1].loglog(ns,sec,'rs--',ms=4,label='second largest, $c=1$')
nn=np.array(ns,float);ax[1].loglog(nn,big[0]*(nn/ns[0])**(2/3),'b:',label='$n^{2/3}$')
ax[1].set_xlabel('$n$');ax[1].set_ylabel('component size');ax[1].legend(fontsize=7)
fs.save(fig,'ch35_gt_giant',params=dict(ns=ns))
print('S(2)',S(2),'S(1.5)',S(1.5),'S(3)',S(3));print('c=2 sim n=20000',np.interp(2,cm,res[20000]))
print('slope',np.polyfit(np.log(ns),np.log(big),1)[0],np.polyfit(np.log(ns),np.log(sec),1)[0]);print(dict(zip(ns,big)))
for c in [1.9,2.1]: print(c, S(c))
