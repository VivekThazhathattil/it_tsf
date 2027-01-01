import numpy as np, figstyle as fs, matplotlib.pyplot as plt
tri=lambda x,a,b,c: np.maximum(np.minimum((x-a)/(b-a),(c-x)/(c-b)),0)
e=np.linspace(-20,20,801); u=np.linspace(-100,100,2001)
mfe={'N':(-20,-10,0),'Z':(-10,0,10),'P':(0,10,20)}; mfu={'N':(-100,-50,0),'Z':(-50,0,50),'P':(0,50,100)}
e0=3.0; w={k:float(tri(e0,*v)) for k,v in mfe.items()}
agg=np.max([np.minimum(w[k],tri(u,*mfu[k])) for k in 'NZP'],axis=0); cen=(u*agg).sum()/agg.sum()
sug=sum(w[k]*c for k,c in zip('NZP',[-50,0,50]))/sum(w.values())
fig,ax=plt.subplots(1,2,figsize=(9,3.2))
for (k,v),c,l in zip(mfe.items(),'rbk',['-','--','-.']): ax[0].plot(e,tri(e,*v),color=c,ls=l,label=k)
ax[0].axvline(e0,color='g',ls=':'); ax[0].set_xlabel('error $e$'); ax[0].set_ylabel('membership $\\mu(e)$'); ax[0].legend(title='set')
for (k,v),c,l in zip(mfu.items(),'rbk',['-','--','-.']): ax[1].plot(u,np.minimum(w[k],tri(u,*v)),color=c,ls=l,lw=0.8)
ax[1].fill_between(u,agg,color='c',alpha=0.3); ax[1].axvline(cen,color='m',ls=':'); ax[1].set_xlabel('control output $u$'); ax[1].set_ylabel('clipped membership')
fs.save(fig,'ch33_ml_fuzzy',params=dict(e0=e0))
print(w,'centroid',cen,'sugeno',sug)
for ee in [-10,-5,0,5,10]:
    ww={k:float(tri(ee,*v)) for k,v in mfe.items()}; ag=np.max([np.minimum(ww[k],tri(u,*mfu[k])) for k in 'NZP'],axis=0)
    print(ee,round((u*ag).sum()/max(ag.sum(),1e-12),2))
