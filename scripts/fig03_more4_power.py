import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(21);n=200;K=6;ln=np.log
def mi_bins(x,y):
    # equal-frequency K x K bins from ranks, plug-in mutual information in bit, vectorised over rows
    rx=x.argsort(1).argsort(1)*K//n;ry=y.argsort(1).argsort(1)*K//n;idx=rx*K+ry;m=x.shape[0]
    c=np.zeros((m,K*K));np.add.at(c,(np.arange(m)[:,None],idx),1);p=c/n;px=p.reshape(m,K,K).sum(2);py=p.reshape(m,K,K).sum(1)
    with np.errstate(all='ignore'):t=np.where(p>0,p*np.log2(p/(px[:,:,None]*py[:,None,:]).reshape(m,K*K)),0)
    return t.sum(1)
pear=lambda x,y:np.abs(((x-x.mean(1,keepdims=True))*(y-y.mean(1,keepdims=True))).mean(1)/x.std(1)/y.std(1))
def gen(c,kind,m):
    x=rng.normal(size=(m,n));e=rng.normal(size=(m,n))
    y=c*x+e if kind=='lin' else c*(x**2-1)+e
    return x,y
M=2000;res={}
cs=np.array([0,.1,.2,.3,.45,.6,.8]);cq=np.array([0,.1,.2,.3,.45,.6,.8])
crit={}
for kind in ('lin','quad'):
    x,y=gen(0,kind,M);crit[kind]=(np.quantile(pear(x,y),.95),np.quantile(mi_bins(x,y),.95))
    # null with independent marginals is the c=0 case for both models (marginal of y differs slightly under alt; the rank-based MI null is exact, Pearson null is approx)
print(crit)
out={}
for kind,cc in (('lin',cs),('quad',cq)):
    pw=[]
    for c in cc:
        x,y=gen(c,kind,M);
        # Pearson critical value from permuting y within each row (exact null for this y law)
        yp=np.take_along_axis(y,rng.random(y.shape).argsort(1),1)
        cp=np.quantile(pear(x,yp),.95);ci=np.quantile(mi_bins(x,yp),.95)
        pw.append(((pear(x,y)>cp).mean(),(mi_bins(x,y)>ci).mean()))
    out[kind]=np.array(pw);print(kind,np.round(out[kind],3))
x,y=gen(.6,'quad',1);print('corr quad c=.6 (single big)',np.corrcoef(*(lambda a:(a[0].ravel(),a[1].ravel()))(gen(.6,'quad',2000)))[0,1])
xb,yb=gen(.6,'quad',1)
# population MI of the binned plug-in at large n (c=.6,quad)
fig,ax=plt.subplots(1,3,figsize=(9.6,3.1))
ax[0].plot(xb[0],yb[0],'k.',ms=3);ax[0].set_xlabel('$x$');ax[0].set_ylabel('$y$')
ax[1].plot(cs,out['lin'][:,0],'k-o',ms=3,label='Pearson $|r|$');ax[1].plot(cs,out['lin'][:,1],'r--s',ms=3,label='binned MI');ax[1].set_xlabel('slope $c$ in $y=cx+\\varepsilon$');ax[1].set_ylabel('power at level $0.05$');ax[1].legend(fontsize=8,loc='lower right')
ax[2].plot(cq,out['quad'][:,0],'k-o',ms=3,label='Pearson $|r|$');ax[2].plot(cq,out['quad'][:,1],'r--s',ms=3,label='binned MI');ax[2].set_xlabel('coefficient $c$ in $y=c(x^2-1)+\\varepsilon$');ax[2].set_ylabel('power at level $0.05$');ax[2].legend(fontsize=8,loc='center right')
fig.tight_layout();fs.save(fig,'ch03_more4_power',params=dict(n=n,K=K,M=M,seed=21))
