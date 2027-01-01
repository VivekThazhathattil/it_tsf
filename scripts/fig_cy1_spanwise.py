"""CY#14/#13: wavenumbers admissible in a spanwise-periodic box of width L, versus the wavenumbers of modes A and B."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
lamA,lamB=3.96,0.82; bA,bB=2*np.pi/lamA,2*np.pi/lamB
fig,ax=plt.subplots(1,2,figsize=(8.6,3.4))
for i,(L,c) in enumerate([(1,'r'),(2,'b'),(4,'g'),(8,'m')]):
    n=np.arange(1,int(10*L/(2*np.pi))+2); b=2*np.pi*n/L; b=b[b<=10]
    ax[0].plot(b,np.full_like(b,i),'o',color=c,ms=4)
ax[0].set_yticks(range(4)); ax[0].set_yticklabels(['$L=1D$','$2D$','$4D$','$8D$'])
ax[0].axvline(bA,color='k',ls='--'); ax[0].axvline(bB,color='k',ls='-.')
ax[0].text(bA+0.1,3.45,'A',ha='left'); ax[0].text(bB+0.1,3.45,'B',ha='left')
ax[0].set_ylim(-0.5,3.8); ax[0].set_xlim(0,10); ax[0].set_xlabel(r'spanwise wavenumber $\beta D$')
Ls=np.linspace(0.5,16,2000)
for lam,c,ls,lab in [(lamA,'r','-','mode A'),(lamB,'b','--','mode B')]:
    err=[min(abs(L/np.maximum(np.round(L/lam),1)-lam)/lam,9) for L in Ls]
    ax[1].plot(Ls,np.array(err)*100,color=c,ls=ls,label=lab)
ax[1].set_ylim(0,60); ax[1].axvline(1,color='k',ls=':'); ax[1].set_xlabel('$L/D$'); ax[1].set_ylabel(r'nearest-wavelength error (\%)'); ax[1].legend()
fig.tight_layout(); fs.save(fig,'ch27_cy_spanwise',params=dict(lamA=lamA,lamB=lamB))
for L in [1,2,3.96,4,8]:
    for lam in (lamA,lamB):
        n=max(round(L/lam),1); print(L,lam,n,L/n,abs(L/n-lam)/lam*100)
