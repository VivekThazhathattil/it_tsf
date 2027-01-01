import numpy as np
rng=np.random.default_rng(4); N=128; Kc=8
k1=np.fft.fftfreq(N,1/N); kx,ky=np.meshgrid(k1,k1,indexing='ij'); kk=np.hypot(kx,ky); kk0=np.where(kk==0,1,kk)
def field(amp_fn):
    ph=np.fft.fft2(rng.normal(size=(N,N))); return ph*amp_fn
# stream function with E(k) ~ k^-5/3 => |psi_k|^2 ~ k^{-5/3-3} per mode
amp=np.where(kk>0,kk0**(-(5/3+3)/2),0)*(kk<=40)
psih=field(amp); uh=1j*ky*psih; vh=-1j*kx*psih
ph2=lambda a: np.fft.ifft2(a).real
u,v=ph2(uh),ph2(vh); s=np.sqrt(np.mean(u**2+v**2)); uh/=s; vh/=s; psih/=s; u,v=ph2(uh),ph2(vh)
mask=(np.abs(kx)<=Kc)&(np.abs(ky)<=Kc); 
def spec(uh,vh):
    E=np.zeros(41); e=0.5*(np.abs(uh)**2+np.abs(vh)**2)/N**4
    for K in range(41): E[K]=e[(kk>=K-0.5)&(kk<K+0.5)].sum()
    return E
def div(uh,vh): return np.sqrt(np.mean(ph2(1j*kx*uh+1j*ky*vh)**2))
def vort(uh,vh): return np.sqrt(np.mean(ph2(1j*kx*vh-1j*ky*uh)**2))
Eref=spec(uh,vh)
rec={}
rec['spectral interpolation (zero padding)']=(uh*mask,vh*mask)
# texture: random phases with the right small-scale spectrum, per component (not div-free) or from a stream function (div-free)
hi=(~mask)&(kk<=40)
target_hi=np.zeros_like(kk)
tex_psi=field(amp)*hi; # amplitude matched below by scaling to the exact small-scale energy
def scale_to(uht,vht,E_target):
    e=spec(uht,vht); f=np.sqrt(E_target/e.sum()); return uht*f,vht*f
Ehi=Eref.sum()-spec(uh*mask,vh*mask).sum()
ut,vt=scale_to(1j*ky*tex_psi,-1j*kx*tex_psi,Ehi); rec['coarse + random-phase texture from a stream function']=(uh*mask+ut,vh*mask+vt)
ut2=field(amp*kk0**1.0*0+np.where(kk>0,kk0**(-(5/3+1)/2),0))*hi; vt2=field(np.where(kk>0,kk0**(-(5/3+1)/2),0))*hi
ut2,vt2=scale_to(ut2,vt2,Ehi); rec['coarse + random-phase texture per velocity component']=(uh*mask+ut2,vh*mask+vt2)
print('reference: div rms %.1e  vorticity rms %.3f  (velocity rms 1)'%(div(uh,vh),vort(uh,vh)))
for n,(a,b) in rec.items():
    mse=np.mean((ph2(a)-u)**2+(ph2(b)-v)**2)/np.mean(u**2+v**2); E=spec(a,b)
    print('%-58s rel MSE %.3f  energy in |k|>%d: %.2f of true  div rms %.3f  vort rms %.3f'%(n,mse,Kc,E[Kc+2:].sum()/Eref[Kc+2:].sum(),div(a,b),vort(a,b)))
