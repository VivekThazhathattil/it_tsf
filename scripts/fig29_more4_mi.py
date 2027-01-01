"""Mutual information between u(x) and u(x+r): Gaussian formula -0.5 log2(1-f^2) vs histogram estimate, for a Gaussian record with Pope-model spectrum and for Burgers turbulence."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, fig29_more4_lib as L
from scipy.integrate import trapezoid as tz
def mi_hist(a,b,nb=150,lim=4.):
    s=a.std(); H,_,_=np.histogram2d(a/s,b/s,bins=nb,range=[[-lim,lim]]*2); p=H/H.sum(); px=p.sum(1,keepdims=True); py=p.sum(0,keepdims=True); m=p>0
    return np.sum(p[m]*np.log2(p[m]/(px@py)[m]))
def gauss_record(E11,kk,N,dx,seed=0):
    rng=np.random.default_rng(seed); k=2*np.pi*np.fft.rfftfreq(N,dx); dk=k[1]-k[0]; e=np.interp(k,kk,E11,right=0.); e[0]=0
    X=(N/2)*np.sqrt(e*dk)*(rng.standard_normal(len(k))+1j*rng.standard_normal(len(k))); return np.fft.irfft(X,N)
if __name__=='__main__':
    E,kt=L.pope(400.); E11=L.E11_of(E); kk=L.kk; up2=tz(E11,kk); print('u2 from E11',up2,'2kt/3',2*kt/3)
    f=lambda r: tz(E11*np.cos(kk*r),kk)/up2
    N=2**20; dx=0.5; u=gauss_record(E11,kk,N,dx); print('record std',u.std(),'target',np.sqrt(up2))
    rs=np.array([3,6,12,25,50,100,200,400,800,1600,3200]); meas=[];form=[];fm=[]
    for r in rs:
        n=int(round(r/dx)); fr=np.mean(u[:-n]*u[n:])/u.var(); fm.append(fr); meas.append(mi_hist(u[:-n],u[n:])); form.append(-0.5*np.log2(1-f(r)**2))
        print('r/eta',r,'f exact',f(r),'f record',fr,'MI formula',form[-1],'MI hist',meas[-1])
    rr=np.logspace(np.log10(2),np.log10(4000),200); MI=np.array([-0.5*np.log2(1-f(r)**2) for r in rr])
    for lev in (1.,0.1,0.01): i=np.where(MI<lev)[0][0]; print('MI=',lev,'bits at r/eta=',rr[i],' (L=%.0f eta)'%(1.13*kt**1.5))
    rng=np.random.default_rng(5); a=u[:-100]; print('pure-bias floor (independent shuffled partner):',mi_hist(a,rng.permutation(a)),'expected',149**2/(2*len(a)*np.log(2)))
    curves={}
    for Rl in (100.,200.,400.,800.):
        E_,kt_=L.pope(Rl); E11_=L.E11_of(E_); u2=tz(E11_,kk:=L.kk); g=lambda r: tz(E11_*np.cos(kk*r),kk)/u2
        r_=np.logspace(np.log10(2),np.log10(2e4),120); curves[Rl]=(r_,np.array([-0.5*np.log2(1-min(g(r),0.999999999)**2) for r in r_]))
        i=np.where(curves[Rl][1]<1.)[0][0]; print('Re_lambda',Rl,'r(1 bit)/eta',r_[i],'L/eta',1.13*kt_**1.5)
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    ax[0].semilogx(rr,MI,'k-',label=r'Gaussian formula'); ax[0].semilogx(rs,meas,'ro',mfc='none',label='histogram estimate'); ax[0].set_xlabel(r'separation $r/\eta$'); ax[0].set_ylabel(r'mutual information $I(r)$ (bits)'); ax[0].set_ylim(0,8); ax[0].legend(fontsize=8)
    for (Rl,(r_,m_)),c,ls in zip(curves.items(),'krbc',('-','--','-.',':')): ax[1].semilogx(r_,m_,c+ls,label=r'$Re_\lambda=%d$'%Rl)
    ax[1].set_xlabel(r'separation $r/\eta$'); ax[1].set_ylabel(r'$I(r)$ (bits), Gaussian model'); ax[1].set_ylim(0,8); ax[1].legend(fontsize=8)
    ax[0].text(.85,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch29_more4_mi',params=dict(Re_lambda=400,N=N,dx_eta=dx,bins=150))
