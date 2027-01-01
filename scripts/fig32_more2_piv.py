"""ch32 more2: synthetic-image PIV: random error vs particles per window and vs displacement/window size (loss of pairs)."""
from figstyle import *
rng=np.random.default_rng(7); dp=2.5; sg=dp/4.   # particle image diameter 2.5 px -> gaussian sigma=dp/4 (e^-2 diameter dp)
def render(px,py,W):
    ax_=np.arange(W)[None,:]; gx=np.exp(-(ax_-px[:,None])**2/(2*sg**2)); gy=np.exp(-(ax_-py[:,None])**2/(2*sg**2)); return gy.T@gx
def trial(W,NI,dx,dy=0.):
    pad=int(np.ceil(abs(dx)))+3; S=W+2*pad; n=int(round(NI*S*S/W/W)); 
    px=rng.uniform(0,S,n);py=rng.uniform(0,S,n); I1=render(px,py,S); I2=render(px+dx,py+dy,S)
    a=I1[pad:pad+W,pad:pad+W];b=I2[pad:pad+W,pad:pad+W]; a=a-a.mean();b=b-b.mean()
    F=np.fft.fft2(a,s=(2*W,2*W));G=np.fft.fft2(b,s=(2*W,2*W)); R=np.fft.fftshift(np.fft.ifft2(np.conj(F)*G).real)
    iy,ix=np.unravel_index(np.argmax(R),R.shape)
    if 1<=ix<2*W-1 and 1<=iy<2*W-1:
        def g3(m,c,p): 
            if m<=0 or c<=0 or p<=0: return 0.
            return (np.log(m)-np.log(p))/(2*(np.log(m)+np.log(p)-2*np.log(c)))
        ox=g3(R[iy,ix-1],R[iy,ix],R[iy,ix+1]);oy=g3(R[iy,ix],R[iy,ix],R[iy,ix])
        return ix-W+ox
    return np.nan
def stats(W,NI,dx,nt=300):
    e=np.array([trial(W,NI,dx) for _ in range(nt)])-dx; ok=np.isfinite(e)&(abs(e)<W/2); 
    good=e[ok&(abs(e)<2)]; return good.std(),good.mean(),1-np.mean(ok&(abs(e)<2))
NIs=[2,4,6,8,12,16,24]; W=32;dx=7.3
rms=[];out=[]
for NI in NIs:
    sd,bi,bad=stats(W,NI,dx); rms.append(sd); out.append(bad); print('NI',NI,'rms',round(sd,3),'bias',round(bi,3),'outliers',round(bad,3))
ratios=[0.05,0.1,0.15,0.25,0.35,0.5]; rms2=[];out2=[]
for r in ratios:
    d=r*W; sd,bi,bad=stats(W,10,d+0.37); rms2.append(sd); out2.append(bad); print('d/W',r,'rms',round(sd,3),'bias',round(bi,3),'outliers',round(bad,3))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].loglog(NIs,rms,'ko-',label='rms error (valid vectors)');ax[0].set_xlabel(r'particle images per window $N_I$');ax[0].set_ylabel('rms displacement error (px)')
a2=ax[0].twinx();a2.plot(NIs,np.array(out)*100,'r^--');a2.set_ylabel('outliers (%)',color='r');a2.tick_params(axis='y',colors='r')
ax[1].semilogy(ratios,rms2,'ko-');ax[1].set_xlabel(r'displacement / window size, $d/W$');ax[1].set_ylabel('rms displacement error (px)')
a3=ax[1].twinx();a3.plot(ratios,np.array(out2)*100,'r^--');a3.set_ylabel('outliers (%)',color='r');a3.tick_params(axis='y',colors='r');ax[1].axvline(0.25,color='gray',ls=':')
fig.tight_layout();save(fig,'ch32_more2_piv',params=dict(W=W,dp=dp,NI=NIs,dx=dx,nt=300))
