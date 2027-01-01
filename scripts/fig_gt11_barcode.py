import os, sys, json, numpy as np
W=os.path.join(os.path.dirname(os.path.abspath(__file__)),'gt11_work');sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,W)
import figstyle as fs, matplotlib.pyplot as plt
from ph import rips_persistence
P=np.load(os.path.join(W,'ph_cloud.npy'));bars,D=rips_persistence(P)
fig,ax=plt.subplots(1,3,figsize=(7.6,2.7),gridspec_kw={'width_ratios':[1.1,1.4,1]})
ax[0].scatter(P[:,0],P[:,1],s=12,c='k');ax[0].set_aspect('equal');ax[0].set_xlabel('$x$');ax[0].set_ylabel('$y$');ax[0].set_title('(a)',loc='left',fontsize=9)
emax=2.2;y=0
for b,d in sorted(bars[0],key=lambda x:(x[1],x[0])):
    ax[1].plot([b,min(d,emax)],[y,y],'b-',lw=1.2);
    if np.isinf(d):ax[1].plot(emax,y,'b>',ms=4)
    y+=1
y+=1
for b,d in sorted(bars[1],key=lambda x:x[0]):ax[1].plot([b,d],[y,y],'r-',lw=2);y+=1
ax[1].set_xlabel(r'scale $\varepsilon$');ax[1].set_yticks([]);ax[1].set_title('(b)',loc='left',fontsize=9);ax[1].set_xlim(0,emax+0.1)
for b,d in bars[0]:ax[2].plot(b,min(d,emax+0.1),'bo',ms=3)
for b,d in bars[1]:ax[2].plot(b,d,'r^',ms=5)
ax[2].plot([0,emax+0.1],[0,emax+0.1],'k:');ax[2].set_xlabel('birth');ax[2].set_ylabel('death');ax[2].set_title('(c)',loc='left',fontsize=9)
fs.save(fig,'ch36_gt_barcode',source_data=['scripts/gt11_work/ph_cloud.npy'],params={'Vietoris-Rips, own GF(2) reduction, dims 0 and 1'})
