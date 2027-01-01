"""Figures for batch c2b: Venn diagram (ch29) and Fourier-Galerkin vs FD2 error (ch15). Prints the numbers quoted in notes/onenote/c2b.tex."""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,figstyle as fs,matplotlib.pyplot as plt
from matplotlib.patches import Circle
C,LS=fs.C,fs.LS
# ---------- ch29 Venn diagram of elementary processes
fig,ax=plt.subplots(figsize=(7.4,6.6));ax.set_aspect('equal');ax.axis('off');R=2.3
for (x,y),col,lab,(lx,ly) in [((-1.3,0.9),'k','inertial (survives $\\nu\\to0$)',(-2.6,3.45)),((1.3,0.9),'r','needs viscosity',(2.7,3.45)),((0,-1.4),'b','needs three dimensions',(0,-3.95))]:
    ax.add_patch(Circle((x,y),R,fill=False,ec=col,lw=1.4,ls={'k':'-','r':'--','b':'-.'}[col]));ax.text(lx,ly,lab,color=col,ha='center',fontsize=11)
T=lambda x,y,s:ax.text(x,y,s,ha='center',va='center',fontsize=8.5)
T(-2.3,1.2,'advection\nstraining');T(2.3,1.2,'viscous\ndissipation\nvorticity\ndiffusion');T(0,1.75,'2D advection\n+ diffusion');T(-1.25,-0.35,'stretching\ntilting\ntwisting\ncascade');T(1.4,-0.35,'reconnec-\ntion');T(0,0.15,'Burgers\nvortex')
ax.set_xlim(-4.2,4.2);ax.set_ylim(-4.2,3.8)
fs.save(fig,'ch29_c2b_venn',params=dict(note='schematic classification'))
# ---------- ch15 Fourier-Galerkin vs FD2 for the heat equation
M=1024;xg=2*np.pi*np.arange(M)/M;u0=np.exp(np.cos(xg));al2,t2=1.,0.05
def spec(N,t):
    uh_=np.fft.fft(u0)/M;k=np.fft.fftfreq(M,1/M);m=np.abs(k)<=N/2-1  # modes -N/2..N/2-1 (drop Nyquist for symmetry)
    return np.real(np.fft.ifft(uh_*m*np.exp(-al2*k**2*t)*M))
ref=spec(M,t2);rows=[]
for N in (4,8,16,32,64):
    es=np.abs(spec(N,t2)-ref).max()
    h=2*np.pi/N;xs=np.arange(N)*h;v=np.exp(np.cos(xs));kk=np.fft.fftfreq(N,1/N);lam=-al2*(2/h)**2*np.sin(kk*h/2)**2
    vt=np.real(np.fft.ifft(np.fft.fft(v)*np.exp(lam*t2)));ef=np.abs(np.interp(xg,np.r_[xs,2*np.pi],np.r_[vt,vt[0]])-ref).max()
    # compare at grid points only (avoid interpolation error): use nodes
    refn=ref[::M//N] if M%N==0 else None
    efn=np.abs(vt-refn).max() if refn is not None else np.nan
    rows.append((N,es,efn))
print('galerkin N, err spectral, err FD2 (at nodes):');[print(r) for r in rows]
fig,a=plt.subplots(figsize=(4.8,3.2));R=np.array([r for r in rows if not np.isnan(r[2])])
a.loglog(R[:,0],np.maximum(R[:,1],1e-16),'k-o',label='Fourier--Galerkin (floor $10^{-16}$: round-off)');a.loglog(R[:,0],R[:,2],'r--s',label='second-order FD');a.set_xlabel('number of modes / grid points $N$');a.set_ylabel('max error at $t=0.05$');a.legend(loc='upper right',fontsize=8);a.set_ylim(5e-17,1e5)
fig.tight_layout();fs.save(fig,'ch15_c2b_galerkin',params=dict(alpha=al2,t=t2,u0='exp(cos x)'))
