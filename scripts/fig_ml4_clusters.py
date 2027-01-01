import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, numpy as np, matplotlib.pyplot as plt, warnings; warnings.filterwarnings('ignore')
from sklearn.cluster import DBSCAN, HDBSCAN
from sklearn.datasets import make_moons, make_blobs
from scipy.cluster.hierarchy import linkage, fcluster
# (a-d) linkage on moons; (e-f) DBSCAN vs HDBSCAN on varying-density data
Xm,_=make_moons(200,noise=0.06,random_state=0);rng=np.random.default_rng(1)
Xv=np.vstack([rng.normal([0,0],0.15,(300,2)),rng.normal([3,0],1.0,(300,2)),rng.normal([0,4],0.15,(300,2))])
fig,axs=plt.subplots(2,3,figsize=(7.2,5.0));cols=['k','r','b','c','m','g']
for ax,m in zip(axs.ravel()[:3],['single','complete','ward']):
    l=fcluster(linkage(Xm,m),2,'maxclust')
    for c,mk in zip([1,2],['o','s']): ax.plot(*Xm[l==c].T,mk,ms=3,color=cols[c-1],mfc='none')
    ax.set_title('')
    ax.annotate(m+' linkage',(0.5,-0.45),xycoords='axes fraction',ha='center',fontsize=8)
for ax,(nm,l) in zip(axs.ravel()[3:],[('DBSCAN $\\varepsilon=0.15$',DBSCAN(eps=0.15,min_samples=10).fit_predict(Xv)),('DBSCAN $\\varepsilon=0.6$',DBSCAN(eps=0.6,min_samples=10).fit_predict(Xv)),('HDBSCAN',HDBSCAN(min_cluster_size=30).fit_predict(Xv))]):
    for c in sorted(set(l)):
        if c==-1: ax.plot(*Xv[l==c].T,'x',ms=3,color='0.6')
        else: ax.plot(*Xv[l==c].T,'o',ms=2,color=cols[c%6])
    ax.annotate(nm,(0.5,-0.45),xycoords='axes fraction',ha='center',fontsize=8)
for ax in axs.ravel(): ax.set_xlabel('$x_1$');ax.set_ylabel('$x_2$')
fig.subplots_adjust(hspace=0.8,wspace=0.35,bottom=0.12);fs.save(fig,'ch33_ml_clusters',params={'moons':'200 pts noise .06','vd':'3x300 gaussians'})
