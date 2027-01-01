import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from sklearn.datasets import make_swiss_roll, make_circles
from sklearn.decomposition import PCA, KernelPCA
from sklearn.manifold import Isomap, LocallyLinearEmbedding
S,t=make_swiss_roll(1500,random_state=0)
Zs={'PCA':PCA(2).fit_transform(S),'Isomap $k=10$':Isomap(n_neighbors=10).fit_transform(S),'LLE $k=12$':LocallyLinearEmbedding(n_neighbors=12,random_state=0).fit_transform(S),'Isomap $k=60$ (short circuit)':Isomap(n_neighbors=60).fit_transform(S)}
X,yc=make_circles(400,factor=0.3,noise=0.04,random_state=0); Zk=KernelPCA(2,kernel='rbf',gamma=2).fit_transform(X)
fig,ax=plt.subplots(1,5,figsize=(15,2.9))
for a,(k,Z) in zip(ax,Zs.items()):
    a.scatter(Z[:,0],Z[:,1],c=t,s=3,cmap='coolwarm'); a.set_title(k,fontsize=8) if False else a.set_xlabel(k)
ax[0].set_ylabel('second coordinate')
ax[4].scatter(Zk[yc==0,0],Zk[yc==0,1],c='b',s=5,marker='o'); ax[4].scatter(Zk[yc==1,0],Zk[yc==1,1],c='r',s=8,marker='+'); ax[4].set_xlabel('kernel PCA, circles')
for a in ax: a.set_xticks([]);a.set_yticks([])
fs.save(fig,'ch33_ml_manifold',params=dict(n=1500))
for k,Z in Zs.items(): print(k,max(abs(np.corrcoef(Z[:,j],t)[0,1]) for j in range(2)))
