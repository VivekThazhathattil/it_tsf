import numpy as np
N=512; L=40.; x=np.arange(N)*L/N; s=1.0; nt=400
def snaps(D): # pulse travels distance D*s in nt snapshots
    xc=np.linspace(0,D*s,nt)+8; return np.exp(-(x[:,None]-xc[None,:])**2/(2*s*s))
print('travelling Gaussian pulse (width s=1): POD modes needed vs distance travelled D (in pulse widths)')
for D in (0,1,2,4,8,16):
    X=snaps(D) ; sv=np.linalg.svd(X,compute_uv=False); e=np.cumsum(sv**2)/np.sum(sv**2)
    print(' D=%2d  r(99%%)=%2d  r(99.9%%)=%2d  r(99.99%%)=%3d   1-energy of 5 modes: %.1e'%(D,np.searchsorted(e,0.99)+1,np.searchsorted(e,0.999)+1,np.searchsorted(e,0.9999)+1,1-e[4]))
X=snaps(16); U,S_,Vt=np.linalg.svd(X,full_matrices=False)
for r in (1,5,10,20,40): print(' D=16, r=%2d modes: rel recon error %.3f'%(r,np.linalg.norm(X-U[:,:r]@np.diag(S_[:r])@Vt[:r])/np.linalg.norm(X)))
# Kolmogorov n-width lower-bound intuition: distance between snapshots at different positions saturates (orthogonality) once separation > ~4 widths
xc=lambda a: np.exp(-(x-a)**2/(2*s*s)); print('overlap cos angle between pulses separated by 0,1,2,4 widths:',[round(float(xc(8)@xc(8+d)/np.linalg.norm(xc(8))/np.linalg.norm(xc(8+d))),4) for d in (0,1,2,4)])
