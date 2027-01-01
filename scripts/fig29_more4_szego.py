"""Kolmogorov-Szego: linear one-step prediction error of a sampled Gaussian turbulent record from its spectrum; Levinson-Durbin check and bits per sample."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, fig29_more4_lib as L
from scipy.integrate import trapezoid as tz
from scipy.linalg import solve_toeplitz
from fig29_more4_mi import gauss_record
def s_theta(E11,kk,D,th):  # two-sided spectral density of the sequence sampled at spacing D (aliases summed)
    out=0
    for m in range(-6,7): out=out+np.interp(abs(th+2*np.pi*m)/D,kk,E11,right=0.)/(2*D)
    return out
def szego(E11,kk,D,n=20001,noise=0.):  # noise: variance of additive white measurement noise (absolute, same units as E11 integral)
    th=np.linspace(-np.pi,np.pi,n); s=np.maximum(s_theta(E11,kk,D,th),1e-300)+noise/(2*np.pi); return 2*np.pi*np.exp(tz(np.log(s),th)/(2*np.pi)),tz(s,th)
def ar_error(gam,p):  # exact prediction error variance of the best order-p linear predictor from autocovariances gam[0..p]
    if p==0: return gam[0]
    a=solve_toeplitz(gam[:p],gam[1:p+1]); return gam[0]-a@gam[1:p+1]
if __name__=='__main__':
    E,kt=L.pope(400.); E11=L.E11_of(E); kk=L.kk; Ds=np.array([1,2,4,8,16,32,64,128,256]); G=[];Gn=[]
    for D in Ds:
        pe,var=szego(E11,kk,D); G.append(10*np.log10(var/pe)); print('Delta/eta',D,'var',var,'sigma_pe^2',pe,'gain dB',G[-1],'sigma_pe/sigma',np.sqrt(pe/var))
    for D in Ds:
        pe,var=szego(E11,kk,D,noise=1e-4*103.3); Gn.append(10*np.log10(var/pe)); print('with noise 1e-4 sigma^2: Delta',D,'gain dB',Gn[-1])
    G=np.array(G); Gn=np.array(Gn)
    # AR(p) with exact autocovariance from the spectrum, for two spacings
    ps=np.array([1,2,4,8,16,32,64]); res={}
    for D in (2.,16.):
        th=np.linspace(-np.pi,np.pi,2**16,endpoint=False); s=s_theta(E11,kk,D,th); gam=np.real(np.fft.fft(s)*(2*np.pi/len(th)))[:200]  # gamma_n = int s e^{i n th} dth
        gam=np.array([tz(s*np.cos(n*th),th)+0 for n in range(0,70)]); var=gam[0]; res[D]=np.array([ar_error(gam,p)/var for p in ps]); print('D',D,'AR(p)/var',res[D],'Szego/var',szego(E11,kk,D)[0]/szego(E11,kk,D)[1])
    # empirical check with a record
    N=2**20; dx=0.5; u=gauss_record(E11,kk,N,dx); emp={}
    for D,n in ((2.,4),(16.,32)):
        v=u[::n]; v=v-v.mean(); h=len(v)//2; tr,te=v[:h],v[h:]
        for p in (2,8,32):
            X=np.column_stack([tr[p-j-1:len(tr)-j-1] for j in range(p)]); y=tr[p:]; a=np.linalg.lstsq(X,y,rcond=None)[0]
            Xt=np.column_stack([te[p-j-1:len(te)-j-1] for j in range(p)]); r=te[p:]-Xt@a; emp[(D,p)]=r.var()/te.var(); print('record: D',D,'p',p,'held-out error/var',emp[(D,p)])
    q=1/100.; v=1.; 
    for D in (2.,16.):
        pe,var=szego(E11,kk,D); print('D',D,'bits/sample without prediction',0.5*np.log2(2*np.pi*np.e*var/(q**2*var)),'with',0.5*np.log2(2*np.pi*np.e*pe/(q**2*var)))
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    ax[0].semilogx(Ds,G,'ko-',ms=4,label='noiseless record'); ax[0].semilogx(Ds,Gn,'rs--',ms=4,label=r'white noise $10^{-4}\sigma^2$ added'); ax[0].legend(fontsize=8,loc='upper right'); ax[0].set_xlabel(r'sampling spacing $\Delta/\eta$'); ax[0].set_ylabel(r'prediction gain $\sigma^2/\sigma_{pe}^2$ (dB)')
    for D,c,mk,ls in ((2.,'k','o','-'),(16.,'r','s','--')):
        ax[1].loglog(ps,res[D],c+ls,label=r'$\Delta=%d\,\eta$ (exact AR$(p)$)'%D); ax[1].axhline(szego(E11,kk,D)[0]/szego(E11,kk,D)[1],color=c,ls=':',lw=1)
        ax[1].plot([2,8,32],[emp[(D,p)] for p in (2,8,32)],c+mk,mfc='none',label=r'record, $\Delta=%d\,\eta$'%D)
    ax[1].set_xlabel(r'predictor order $p$'); ax[1].set_ylabel(r'$\sigma_{pe}^2(p)/\sigma^2$'); ax[1].legend(fontsize=7.5,loc='center right')
    ax[0].text(.85,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.03,.5,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch29_more4_szego',params=dict(Re_lambda=400,N=N))
