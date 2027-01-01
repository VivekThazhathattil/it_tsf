"""Hydraulic jump (mass+momentum) versus normal shock of a gamma=2 gas (mass+momentum+energy)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
Fr=np.linspace(1.0001,6,400)
def jump(F): return 0.5*(np.sqrt(1+8*F**2)-1)
def shock(M,g=2.): return (g+1)*M**2/((g-1)*M**2+2)
def head_loss(F): h=jump(F); return (h-1)**3/(4*h)/(1+F**2/2)   # (E1-E2)/E1, E=h+u^2/2g, lengths in h1: E1=1+F^2/2
def ent_gas(M,g=2.,cv=1.): p=1+2*g/(g+1)*(M**2-1); r=shock(M,g); return cv*np.log(p/r**g)
if __name__=='__main__':
    for F in (1.5,2,4,6): h=jump(F); print('Fr',F,'h2/h1',h,'gas rho2/rho1',shock(F),'Fr2',F/h**1.5,'loss frac',head_loss(F),'loss/h1',(h-1)**3/(4*h))
    print('limit gas',3,' strong jump h2/h1 at Fr=50',jump(50))
    # numeric check of jump by solving mass+momentum, and showing energy conserved fails
    F=4.; h=np.linspace(1.0001,10,200000); f=(h**2-1)/2-F**2*(1/1*(1/h)-1)*(-1)  # placeholder
    mom=0.5*h**2+F**2/h-(0.5+F**2); hs=h[np.argmin(abs(mom[1:]))+1] if False else None
    from scipy.optimize import brentq
    h2=brentq(lambda h:0.5*h**2+F**2/h-(0.5+F**2),1.5,10); print('numeric h2 at Fr=4',h2,'closed',jump(4.))
    E2=h2+F**2/(2*h2**2); E1=1+F**2/2; print('E1,E2 (units h1) ',E1,E2,'loss',E1-E2,'formula',(h2-1)**3/(4*h2))
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    ax[0].plot(Fr,jump(Fr),'k-',label=r'hydraulic jump $h_2/h_1$'); ax[0].plot(Fr,shock(Fr),'r--',label=r'normal shock $\rho_2/\rho_1$, $\gamma=2$'); ax[0].plot(Fr,1+(Fr-1)*4/3*0+ (Fr**2-1)*0,'w-',lw=0)
    ax[0].axhline(3,color='grey',lw=.6,ls=':'); ax[0].set_xlabel(r'upstream $\mathrm{Fr}_1$ or $M_1$'); ax[0].set_ylabel(r'depth ratio or density ratio'); ax[0].legend(loc='upper left')
    x=Fr-1; ax[1].loglog(x,head_loss(Fr),'k-',label=r'jump: $(E_1-E_2)/E_1$'); 
    ax[1].loglog(x,ent_gas(Fr)/ent_gas(Fr)[-1]*head_loss(Fr)[-1],'r--',label=r'shock: $\Delta s$ (scaled to match at $\mathrm{Fr}_1=6$)')
    xx=np.array([2e-3,0.5]); ax[1].loglog(xx,1.0*xx**3*(head_loss(1+xx[0])/xx[0]**3),color='grey',ls=':',lw=.9); ax[1].text(0.02,3e-7,r'$\propto(\mathrm{Fr}_1-1)^3$',color='0.4')
    ax[1].set_xlabel(r'$\mathrm{Fr}_1-1$ (or $M_1-1$)'); ax[1].set_ylabel(r'dissipated fraction / entropy rise'); ax[1].legend(fontsize=8,loc='lower right')
    ax[0].text(.9,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch28_more4_jump',params=dict(gamma_analogue=2))
