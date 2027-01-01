"""Sound speed of a bubbly liquid (Wood's formula) and bubble (Minnaert) resonance."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
p=1.013e5; rl=998.; cl=1480.; rg=1.2; gam=1.4
def wood(al,k=1.0):
    rho=al*rg+(1-al)*rl; comp=al/(k*p)+(1-al)/(rl*cl**2); return np.sqrt(1/(rho*comp))
if __name__=='__main__':
    al=np.logspace(-6,np.log10(0.999),400); fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
    ax[0].loglog(al,wood(al),'k-',label='isothermal bubbles'); ax[0].loglog(al,wood(al,gam),'r--',label='adiabatic bubbles ($\\kappa=1.4$)')
    ax[0].axhline(cl,color='b',ls='-.',lw=1); ax[0].axhline(343,color='c',ls=':',lw=1.2)
    ax[0].text(0.5,cl*0.9,'water 1480 m/s',color='b',fontsize=8,ha='right'); ax[0].text(0.5,343*0.75,'air 343 m/s',color='c',fontsize=8,ha='right')
    ax[0].set_xlabel(r'gas volume fraction $\alpha$'); ax[0].set_ylabel(r'sound speed $c$ (m/s)'); ax[0].legend(fontsize=8,loc='lower left')
    R=np.logspace(-5,-2,100); f0=np.sqrt(3*gam*p/rl)/(2*np.pi*R); ax[1].loglog(R*1e3,f0,'k-'); ax[1].set_xlabel('bubble radius $R$ (mm)'); ax[1].set_ylabel('resonance frequency $f_0$ (Hz)')
    fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch28_more3_bubbly',params=dict(p=p,rl=rl,cl=cl))
    for a in (1e-4,1e-3,1e-2,0.1,0.5,0.9): print(a,wood(a),wood(a,gam))
    print('min',wood(al).min(),al[np.argmin(wood(al))],'f0 R=1mm',np.sqrt(3*gam*p/rl)/(2*np.pi*1e-3),'R=1e-5',np.sqrt(3*gam*p/rl)/(2*np.pi*1e-5))
    print('Mach at U=5 m/s alpha=0.1',5/wood(0.1,gam))
