import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
kh=np.linspace(0,np.pi,300)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
ax[0].plot(kh,kh,'k-',label='exact: $k h$')
ax[0].plot(kh,np.sin(kh),'r--',label='collocated, spacing $2h$: $\\sin kh$')
ax[0].plot(kh,2*np.sin(kh/2),'b-.',label='staggered, spacing $h$: $2\\sin(kh/2)$')
ax[0].set_xlabel('$kh$'); ax[0].set_ylabel('effective wavenumber $k_{\\rm eff}h$'); ax[0].legend(loc='upper left',fontsize=8)
# 1D Poisson-like pressure: grid j=0..15, p_j = cos(pi j) checkerboard vs smooth
j=np.arange(16); 
for pj,c,ls,lab in ((np.cos(2*np.pi*j/16),'k','-','smooth mode'),((-1.)**j,'r','--','checkerboard')):
    # collocated gradient (p_{j+1}-p_{j-1})/2 and staggered gradient p_{j+1}-p_j (periodic)
    gc=(np.roll(pj,-1)-np.roll(pj,1))/2; gs=np.roll(pj,-1)-pj
    ax[1].plot(j,gc,c+ls,marker='o',ms=3,label=lab+', collocated')
    ax[1].plot(j,gs,c+':' if c=='k' else 'b:',marker='s',ms=3,label=lab+', staggered')
ax[1].set_xlabel('grid index $j$'); ax[1].set_ylabel('numerical pressure gradient ($h=1$)'); ax[1].legend(fontsize=7,loc='lower center',ncol=2)
ax[1].set_ylim(-4.2,2.4)
fig.tight_layout(); fs.save(fig,'ch15_note_stagger',params=dict(n=16))
print('checkerboard grad collocated',np.abs((np.roll((-1.)**j,-1)-np.roll((-1.)**j,1))/2).max(),'staggered',np.abs(np.roll((-1.)**j,-1)-(-1.)**j).max())
print('k_eff/k at kh=pi/2: col',np.sin(np.pi/2)/(np.pi/2),'stag',2*np.sin(np.pi/4)/(np.pi/2))
