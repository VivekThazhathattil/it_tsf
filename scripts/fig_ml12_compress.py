import sys,os,copy,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'ml12'))
import warnings; warnings.filterwarnings('ignore')
import figstyle
from figstyle import plt, LS
from compress import *
rng=np.random.default_rng(0); Xtr,Xte,ytr,yte=data(); net=Net([64,128,64,10],rng); net.train(Xtr,ytr,rng,epochs=40); base=net.acc(Xte,yte)
fig,ax=plt.subplots(1,2,figsize=(9,3.3))
bits=[8,7,6,5,4,3,2]; pt=[];pc=[]
for b in bits:
    pt.append(net.acc(Xte,yte,[quant_sym(w,b)[0] for w in net.W])); pc.append(net.acc(Xte,yte,[quant_sym(w,b,axis=0)[0] for w in net.W]))
Wo=[w.copy() for w in net.W]; Wo[1][0,0]=15*np.abs(net.W[1]).max(); po=[net.acc(Xte,yte,[quant_sym(w,b)[0] for w in Wo]) for b in bits]; pco=[net.acc(Xte,yte,[quant_sym(w,b,axis=0)[0] for w in Wo]) for b in bits]
ax[0].plot(bits,pt,'k-o',ms=4,label='per-tensor'); ax[0].plot(bits,pc,'r--s',ms=4,label='per-channel'); ax[0].plot(bits,po,'b-.^',ms=4,label='per-tensor, one outlier weight'); ax[0].plot(bits,pco,'g:v',ms=4,label='per-channel, one outlier weight')
ax[0].axhline(base,c='0.5',lw=0.8); ax[0].set_xlabel('weight bits'); ax[0].set_ylabel('test accuracy'); ax[0].invert_xaxis(); ax[0].legend(fontsize=7,loc='lower left')
sps=[0,.5,.8,.9,.95,.98]; a0=[];a1=[]
for sp in sps:
    n2=copy.deepcopy(net); allw=np.concatenate([np.abs(w).ravel() for w in n2.W]); thr=np.quantile(allw,sp); n2.mask=[(np.abs(w)>thr).astype(float) for w in n2.W]; n2.W=[w*m for w,m in zip(n2.W,n2.mask)]
    a0.append(n2.acc(Xte,yte)); n2.train(Xtr,ytr,np.random.default_rng(1),epochs=10,lr=0.01); a1.append(n2.acc(Xte,yte))
ax[1].plot(sps,a0,'k-o',ms=4,label='pruned only'); ax[1].plot(sps,a1,'r--s',ms=4,label='pruned and fine-tuned 10 epochs'); ax[1].set_xlabel('fraction of weights set to zero'); ax[1].set_ylabel('test accuracy'); ax[1].legend(fontsize=7,loc='lower left')
for a,l in zip(ax,'ab'): a.text(0.02,0.92,f'({l})',transform=a.transAxes)
print(base,pt,pc,po,pco,a0,a1)
figstyle.save(fig,'ch34_ml_compress',source_data=['sklearn load_digits 8x8, 60/40 split'],params=dict(seed=0))
