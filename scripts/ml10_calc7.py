import numpy as np
# learned one-step stencil model of linear advection u_t + c u_x = 0 on a periodic grid; exact step = Fourier shift by c*Dt
rng=np.random.default_rng(7); N=128; k=np.fft.fftfreq(N,1/N); shift=0.37*(2*np.pi/N)   # shift = 0.37 grid cells per step
def exact(u,n=1): return np.fft.ifft(np.fft.fft(u)*np.exp(-1j*k*shift*n)).real
def ic():
    a=(rng.normal(size=N//2+1)+1j*rng.normal(size=N//2+1))/(1+np.arange(N//2+1))**1.0; a[0]=0; a[-1]=0
    u=np.fft.irfft(a*N); return u/u.std()
def fit(noise,width,nt=400,reps=1):
    A=[];y=[]
    for _ in range(nt):
        u=ic(); un=exact(u); 
        for r in range(reps):
            ui=u+noise*rng.normal(size=N); A.append(np.stack([np.roll(ui,s) for s in range(width//2,-(width//2)-1,-1)],1)); y.append(un)
    A=np.vstack(A); y=np.concatenate(y); return np.linalg.lstsq(A,y,rcond=None)[0]
def amp(w):
    th=2*np.pi*np.arange(N)/N; sh=np.arange(len(w)//2,-(len(w)//2)-1,-1)
    return np.abs(sum(wi*np.exp(-1j*s*th) for wi,s in zip(w,sh)))
def roll(w,u,n):
    sh=np.arange(len(w)//2,-(len(w)//2)-1,-1)
    for _ in range(n): u=sum(wi*np.roll(u,s) for wi,s in zip(w,sh))
    return u
width=5
tests=[ic() for _ in range(20)]
for noise in (0,1e-3,1e-2,1e-1):
    w=fit(noise,width,reps=3 if noise>0 else 1); g=amp(w)
    res=[]
    for n in (10,100,1000):
        e=[np.linalg.norm(roll(w,u,n)-exact(u,n))/np.linalg.norm(u) for u in tests]; res.append(np.median(e))
    print('train noise %.0e: one-step rel err %.1e; max|g(k)|=%.6f at k=%d (min %.3f); rollout rel err at 10,100,1000 steps: %s'%(noise,np.median([np.linalg.norm(roll(w,u,1)-exact(u))/np.linalg.norm(u) for u in tests]),g.max(),np.argmax(g[:N//2]),g[:N//2].min(),' '.join('%.2e'%r for r in res)))
