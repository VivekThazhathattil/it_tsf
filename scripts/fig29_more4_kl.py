"""Entropy deficit (relative entropy to the Gaussian of equal variance) of Burgers velocity increments versus separation."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, fig29_more4_lib as L
from fig29_more4_phases import shuffle, incr
def deficit(a,w=0.05):  # D = h_Gauss - h(p) in bits, plug-in histogram estimate with bin width w*sigma
    a=a.ravel(); s=a.std(); z=(a-a.mean())/s; nb=int((z.max()-z.min())/w)+1; c,_=np.histogram(z,bins=nb); p=c[c>0]/len(z)
    h=-np.sum(p*np.log(p))+np.log(w); return (0.5*np.log(2*np.pi*np.e)-h)/np.log(2)
if __name__=='__main__':
    x,S,nu=L.burgers_cached(); P=shuffle(S); dx=x[1]-x[0]; rng=np.random.default_rng(0)
    rs=np.unique(np.round(np.logspace(0,3.2,16)).astype(int)); Do=[];Dp=[];Dg=[]
    for r in rs: Do.append(deficit(incr(S,r))); Dp.append(deficit(incr(P,r))); Dg.append(deficit(rng.standard_normal(S.size)))
    Do,Dp,Dg=map(np.array,(Do,Dp,Dg)); 
    for r,a,b,c in zip(rs,Do,Dp,Dg): print('r',round(r*dx,4),'D bits sim',round(a,3),'shuf',round(b,3),'gauss sample',round(c,3))
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    ax[0].semilogx(rs*dx,Do,'ko-',ms=4,label='simulation'); ax[0].semilogx(rs*dx,Dp,'r^--',ms=4,label='phases randomised'); ax[0].semilogx(rs*dx,Dg,'b:',label='Gaussian sample (estimator bias)')
    ax[0].set_xlabel(r'separation $r$'); ax[0].set_ylabel(r'entropy deficit $D$ (bits)'); ax[0].legend(fontsize=8,loc='upper right')
    z=np.linspace(-14,14,500)
    for r,c,ls in ((8,'k','-'),(160,'r','--'),(1600,'b','-.')):
        a=incr(S,r).ravel(); a=(a-a.mean())/a.std(); h,e=np.histogram(a,bins=np.linspace(-14,14,281),density=True); ax[1].semilogy(0.5*(e[1:]+e[:-1]),np.maximum(h,1e-6),c+ls,label=r'$r=%.3f$'%(r*dx))
    ax[1].semilogy(z,np.exp(-z**2/2)/np.sqrt(2*np.pi),color='g',ls=':',label='Gaussian'); ax[1].set_ylim(1e-6,2e2); ax[1].set_xlim(-14,8); ax[1].set_xlabel(r'$\delta u/\sigma_r$'); ax[1].set_ylabel('PDF'); ax[1].legend(fontsize=8,loc='upper left')
    ax[0].text(.03,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.9,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch29_more4_kl',params=dict(bin_width_sigma=0.05))
