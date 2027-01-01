import numpy as np, figstyle as fs, matplotlib.pyplot as plt
h=lambda x: np.where((x<=0)|(x>=1),0,-x*np.log2(np.clip(x,1e-300,1))-(1-x)*np.log2(np.clip(1-x,1e-300,1)))
conv=lambda a,b:a*(1-b)+b*(1-a)
fig,(a1,a2)=plt.subplots(1,2,figsize=(8.2,3.4))
rho=0.9; s2=1-rho**2; D=np.linspace(0.02,1,300)
a1.plot(D,np.maximum(0.5*np.log2(1/D),0),'k-',label='no side information')
a1.plot(D,np.maximum(0.5*np.log2(s2/D),0),'r--',label=r'Wyner--Ziv $=\,$conditional $R_{X|Y}(D)$')
a1.set_xlabel(r'distortion $D$ (mean-square, $\sigma_X^2=1$)');a1.set_ylabel('rate (bits per sample)');a1.legend(fontsize=8);a1.set_xlim(0,1);a1.set_ylim(0,3)
a1.text(0.45,2.2,r'$\rho=0.9$: gap $=\frac{1}{2}\log_2\frac{1}{1-\rho^2}=1.198$ bits',fontsize=8)
p=0.1; d=np.linspace(0,p,2001); g=h(conv(p,d))-h(d)  # note: p*D = p(1-D)+(1-p)D
pts=np.c_[d,g]
# lower convex envelope with (p,0)
from scipy.spatial import ConvexHull
P=np.vstack([pts,[[p,0],[0,h(p)]]]); hull=ConvexHull(P)
# envelope: points on lower hull
Dw=np.linspace(0,p,400); 
# compute tangent from (p,0): minimise slope
sl=g[:-1]/(p-d[:-1]); k=np.argmin(sl); dc=d[k]
Rw=np.where(Dw<=dc,np.interp(Dw,d,g),g[k]*(p-Dw)/(p-dc))
a2.plot(d,g,'b-.',label=r'$g(D)=h(p*D)-h(D)$')
a2.plot(Dw,Rw,'r-',label='Wyner--Ziv $R(D)$ (convexified)')
a2.plot(Dw,np.maximum(h(p)-h(Dw),0),'k-',label=r'conditional $R_{X|Y}(D)=h(p)-h(D)$')
a2.plot(Dw,np.maximum(1-h(Dw),0),'g--',label=r'no side information $1-h(D)$')
a2.plot(p,0,'ko',ms=4)
a2.set_xlabel('Hamming distortion $D$');a2.set_ylabel('rate (bits per symbol)');a2.legend(fontsize=7);a2.set_xlim(0,0.11);a2.set_ylim(0,1.05)
fs.save(fig,'ch17_wz_curves',params=dict(rho=rho,p=p))
print('dc',dc,'R(dc)',g[k],'WZ(0)',Rw[0],'h(p)',h(p),'R_X|Y(0.05)',h(p)-h(0.05),'WZ(.05)',np.interp(0.05,Dw,Rw),'g(.05)',h(conv(p,0.05))-h(0.05))
