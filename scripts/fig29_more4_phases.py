"""Burgers turbulence versus its phase-randomised surrogate: identical spectrum, different higher-order statistics."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, fig29_more4_lib as L
def shuffle(S,seed=7):
    rng=np.random.default_rng(seed); out=[]
    for u in S:
        uh=np.fft.rfft(u); ph=np.exp(2j*np.pi*rng.random(len(uh))); ph[0]=1; ph[-1]=1; out.append(np.fft.irfft(abs(uh)*ph,len(u)))
    return np.array(out)
def incr(S,r): return np.roll(S,-r,axis=1)-S
if __name__=='__main__':
    x,S,nu=L.burgers_cached(); P=shuffle(S); N=S.shape[1]; dx=x[1]-x[0]
    ux=np.gradient(S,dx,axis=1); eps=nu*np.mean(ux**2); uxp=np.gradient(P,dx,axis=1)
    print('eps',eps,'sigma original, shuffled',S.std(),P.std())
    ES=np.mean(abs(np.fft.rfft(S,axis=1))**2,0); EP=np.mean(abs(np.fft.rfft(P,axis=1))**2,0); print('spectra max rel diff',np.max(abs(ES-EP)[1:250]/ES[1:250]))
    sk=lambda a:np.mean(a**3)/np.mean(a**2)**1.5; fl=lambda a:np.mean(a**4)/np.mean(a**2)**2
    print('u_x skewness',sk(ux),sk(uxp),'flatness',fl(ux),fl(uxp)); print('u_x min/max orig',ux.min(),ux.max(),'shuf',uxp.min(),uxp.max())
    rs=np.unique(np.round(np.logspace(0,3.2,30)).astype(int)); Fo=[];Fp=[];S3o=[];S3p=[]
    for r in rs: a=incr(S,r); b=incr(P,r); Fo.append(fl(a)); Fp.append(fl(b)); S3o.append(np.mean(a**3)/(eps*r*dx)); S3p.append(np.mean(b**3)/(eps*r*dx))
    Fo,Fp,S3o,S3p=map(np.array,(Fo,Fp,S3o,S3p)); i=np.argmin(abs(rs*dx-0.1)); print('at r=%.3f: F orig %.1f shuf %.2f; S3/(eps r) orig %.2f shuf %.3f'%(rs[i]*dx,Fo[i],Fp[i],S3o[i],S3p[i]))
    print('min S3/(eps r) orig',S3o.min(),'at r',rs[S3o.argmin()]*dx,'shuffled range',S3p.min(),S3p.max())
    fig,ax=plt.subplots(1,3,figsize=(12.4,3.4))
    ax[0].plot(x,S[-1],'k-',label='simulation'); ax[0].plot(x,P[-1]-2.5,'r-',lw=1,label='phases randomised (shifted down)'); ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel(r'$u$'); ax[0].legend(fontsize=7,loc='upper right',bbox_to_anchor=(1,1.0)); ax[0].set_ylim(-5.2,3.0)
    k=np.arange(len(ES)); ax[1].loglog(k[1:],ES[1:]/N**2,'k-',label='simulation'); ax[1].loglog(k[1:],EP[1:]/N**2,'r--',label='phases randomised'); ax[1].loglog(k[3:60],3e-1*k[3:60]**-2.,color='grey',ls=':'); ax[1].text(15,2e-3,r'$k^{-2}$',color='0.4')
    ax[1].set_xlabel(r'wavenumber $k$'); ax[1].set_ylabel(r'$\langle|\hat u_k|^2\rangle$'); ax[1].legend(fontsize=8,loc='lower left'); ax[1].set_ylim(1e-14,1)
    ax[2].loglog(rs*dx,Fo,'k-',label='simulation'); ax[2].loglog(rs*dx,Fp,'r--',label='phases randomised'); ax[2].axhline(3,color='grey',ls=':',lw=.8); ax[2].set_xlabel(r'separation $r$'); ax[2].set_ylabel(r'flatness $F(r)=\langle\delta u^4\rangle/\langle\delta u^2\rangle^2$'); ax[2].legend(fontsize=8,loc='upper right')
    for a,t in zip(ax,'(a)','(b)','(c)') if False else zip(ax,('(a)','(b)','(c)')): a.text(.88 if a is ax[1] else .03,.9,t,transform=a.transAxes)
    fig.tight_layout(); fs.save(fig,'ch29_more4_phases',params=dict(N=N,nu=nu,snapshots=len(S)))
