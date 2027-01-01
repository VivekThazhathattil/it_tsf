"""ml9: Sobel threshold vs Canny edges on a noisy disk (numpy/scipy only)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.ndimage as ndi, figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(0); N=128; yy,xx=np.mgrid[:N,:N]; disk=(((xx-64)**2+(yy-64)**2)<30**2).astype(float)
truth=ndi.binary_dilation(disk>0)&~ndi.binary_erosion(disk>0)
def sobel(im): return ndi.sobel(im,axis=1,mode='nearest')/8, ndi.sobel(im,axis=0,mode='nearest')/8
def canny(im,sigma,lo=.1,hi=.3):
    g=ndi.gaussian_filter(im,sigma); gx,gy=sobel(g); m=np.hypot(gx,gy); th=np.arctan2(gy,gx); Y,X=np.mgrid[:N,:N].astype(float)
    dx,dy=np.cos(th),np.sin(th); m1=ndi.map_coordinates(m,[Y+dy,X+dx],order=1,mode='nearest'); m2=ndi.map_coordinates(m,[Y-dy,X-dx],order=1,mode='nearest')
    nms=(m>=m1)&(m>=m2); mm=m/m.max(); strong=nms&(mm>hi); weak=nms&(mm>lo); lab,_=ndi.label(weak,structure=np.ones((3,3)))
    k=np.unique(lab[strong]); k=k[k>0]; return np.isin(lab,k)
im=disk+0.2*rng.standard_normal(disk.shape); gx,gy=sobel(im); m=np.hypot(gx,gy)
panels=[(im,'noisy image, noise $0.2$'),(m>0.25*m.max(),'Sobel, threshold'),(canny(im,0.7),r'Canny $\sigma=0.7$'),(canny(im,1.5),r'Canny $\sigma=1.5$')]
fig,ax=plt.subplots(1,4,figsize=(7.6,2.1))
for a,(p,t) in zip(ax,panels): a.imshow(p,cmap='gray_r',interpolation='nearest'); a.set_xticks([]); a.set_yticks([]); a.set_xlabel(t,fontsize=8)
fs.save(fig,'ch34_ml_edges',params=dict(noise=0.2,N=N))
