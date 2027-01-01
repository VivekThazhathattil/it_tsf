"""2D turbulence: (a) forced with large-scale drag (dual cascade), (b) decaying (coherent vortices). Data for ch29."""
import numpy as np, scipy.fft as sf, time
W=4
def make(N):
    k1=np.fft.fftfreq(N,1./N); KX,KY=np.meshgrid(k1,k1,indexing='ij'); K2=KX**2+KY**2; K2i=np.where(K2==0,1,K2)
    return k1,KX,KY,K2,K2i
def run(N,nsteps,dt,nu,nu8,alpha,eps_in,kf,seed,forced,ω0=None,snaps=(),avg_from=0):
    k1,KX,KY,K2,K2i=make(N); Kmag=np.sqrt(K2); mask=Kmag<N/3.; rng=np.random.default_rng(seed)
    ann=((Kmag>=kf-2)&(Kmag<=kf+2)).astype(float)
    c=np.sqrt(2*eps_in/(ann**2/K2i/N**2).sum()) if forced else 0
    wh=np.zeros((N,N),complex) if ω0 is None else sf.fft2(ω0,workers=W)/N**2*1.0
    lin=-(nu*K2+nu8*K2**4+alpha); E=np.exp(lin*dt)
    def nl(wh):
        psi=wh/K2i*(K2>0)   # omega=-lap psi? use psi_hat = omega_hat/k^2 (omega = -lap psi => psi=omega/k^2)
        u=sf.ifft2(1j*KY*psi,workers=W).real*N**2; v=sf.ifft2(-1j*KX*psi,workers=W).real*N**2
        wx=sf.ifft2(1j*KX*wh,workers=W).real*N**2; wy=sf.ifft2(1j*KY*wh,workers=W).real*N**2
        return -sf.fft2(u*wx+v*wy,workers=W)/N**2*mask
    out=dict(t=[],E=[],Z=[],spec=[],snaps={},Pi=[]); nacc=0; spec_acc=0; shell=np.rint(Kmag).astype(int); nsh=N//2
    for it in range(nsteps+1):
        if it%50==0:
            Eh=0.5*abs(wh)**2/K2i*(K2>0); out['t'].append(it*dt); out['E'].append(Eh.sum()); out['Z'].append(0.5*(abs(wh)**2).sum())
        if it>=avg_from and it%20==0:
            Eh=0.5*abs(wh)**2/K2i*(K2>0)
            spec_acc=spec_acc+np.bincount(shell.ravel(),weights=Eh.ravel(),minlength=nsh+1)[:nsh+1]; nacc+=1
        if it in snaps: out['snaps'][it]=sf.ifft2(wh,workers=W).real*N**2
        if it==nsteps: break
        n1=nl(wh); w1=E*(wh+dt*n1); n2=nl(w1); wh=E*wh+0.5*dt*(E*n1+n2)
        if forced: wh=wh+c*np.sqrt(dt)*ann*sf.fft2(rng.standard_normal((N,N)),workers=W)/N**2
        if it%1000==0: print(it,out['E'][-1],flush=True)
    out['spec']=spec_acc/max(nacc,1); return out
if __name__=='__main__':
    t0=time.time()
    N=512; kf=64; a=0.1; eps=1e-4; nu8=2.0/150**8; dt=0.05; nst=8000
    o=run(N,nst,dt,0.,nu8,a,eps,kf,1,True,snaps=(nst,),avg_from=5000)
    np.savez('C:/Users/tvivek/it_tsf/notes/ch29_2d_forced.npz',t=o['t'],E=o['E'],Z=o['Z'],spec=o['spec'],w=o['snaps'][nst],kf=kf,alpha=a,eps=eps)
    print('forced done',time.time()-t0,flush=True)
    N=256; rng=np.random.default_rng(3); k1,KX,KY,K2,K2i=make(N)
    wh=(rng.standard_normal((N,N))+0j); wh=sf.fft2(wh)/N**2; Km=np.sqrt(K2); wh=wh*np.exp(-(Km/12.)**2)*(Km>2)*(Km<40)
    w0=sf.ifft2(wh).real*N**2; w0*=1.0/np.sqrt((w0**2).mean())   # omega_rms=1
    nst=int(120/0.02); sn=(0,int(10/0.02),int(40/0.02),nst)
    o=run(N,nst,0.02,2e-5,0.,0.,0.,0,0,False,ω0=w0,snaps=sn)
    np.savez('C:/Users/tvivek/it_tsf/notes/ch29_2d_decay.npz',t=o['t'],E=o['E'],Z=o['Z'],**{f'w{i}':o['snaps'][s] for i,s in enumerate(sn)},snapt=np.array(sn)*0.02)
    print('decay done',time.time()-t0)
