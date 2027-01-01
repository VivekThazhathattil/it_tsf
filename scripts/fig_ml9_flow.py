"""ml9: local Lucas-Kanade flow on a vortex-advected pattern, and PIV window-size bias."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.ndimage as ndi, figstyle as fs, matplotlib.pyplot as plt
N=96; yy,xx=np.mgrid[:N,:N].astype(float)
def blobs(sh=(0,0)):
    im=np.zeros((N,N))
    for cx,cy in np.random.default_rng(5).uniform(10,86,(60,2)): im+=np.exp(-((xx-cx-sh[0])**2+(yy-cy-sh[1])**2)/(2*2.5**2))
    return im
dx,dy=xx-N/2,yy-N/2; om=3*np.exp(-(dx**2+dy**2+1)/(2*18**2)); u=-om*dy/(N/2); v=om*dx/(N/2)
F0=ndi.gaussian_filter(blobs(),0.5); F1=ndi.map_coordinates(F0,[yy-v,xx-u],order=3,mode='nearest')
def lk_local(I0,I1,w=7):
    gx=ndi.sobel(I0,axis=1)/8; gy=ndi.sobel(I0,axis=0)/8; gt=I1-I0; S=lambda a: ndi.uniform_filter(a,w)
    a,b,c=S(gx*gx),S(gx*gy),S(gy*gy); p,q=-S(gx*gt),-S(gy*gt); det=a*c-b*b+1e-9; return (c*p-b*q)/det,(a*q-b*p)/det
ul,vl=lk_local(F0,F1)
def piv(w0,w1):
    c=np.fft.fftshift(np.fft.ifft2(np.conj(np.fft.fft2(w0-w0.mean()))*np.fft.fft2(w1-w1.mean())).real); n=c.shape[0]//2; j,i=np.unravel_index(c.argmax(),c.shape)
    f=lambda a: 0.5*(np.log(a[0])-np.log(a[2]))/(np.log(a[0])+np.log(a[2])-2*np.log(a[1]))
    return i-n+f(c[j,i-1:i+2]), j-n+f(c[j-1:j+2,i])
P0=blobs(); P1=ndi.shift(P0,(-0.7,1.3),order=3); ws=[16,24,32,48,64]; ex=[]
for w in ws:
    s=48-w//2; h=np.outer(np.hanning(w),np.hanning(w)); ex.append(piv(P0[s:s+w,s:s+w]*h,P1[s:s+w,s:s+w]*h)[0])
fig,ax=plt.subplots(1,3,figsize=(8,2.6))
st=6; sl=(slice(12,-12,st),slice(12,-12,st))
ax[0].quiver(xx[sl],yy[sl],u[sl],v[sl],color='k',angles='xy',scale_units='xy',scale=0.25); ax[0].set_title('')
ax[1].quiver(xx[sl],yy[sl],ul[sl],vl[sl],color='r',angles='xy',scale_units='xy',scale=0.25)
for a,t in zip(ax[:2],['true displacement','local Lucas--Kanade, $7\\times7$']): a.set_aspect('equal'); a.invert_yaxis(); a.set_xlabel(t+'\n$x$ (px)'); a.set_ylabel('$y$ (px)')
ax[2].plot(ws,ex,'ro-',label='PIV estimate'); ax[2].axhline(1.3,color='k',ls='--',label='true shift'); ax[2].set_xlabel('window size (px)'); ax[2].set_ylabel('$\\Delta x$ (px)'); ax[2].legend()
fig.tight_layout(); fs.save(fig,'ch34_ml_flow',params=dict(N=N,true_shift=1.3))
