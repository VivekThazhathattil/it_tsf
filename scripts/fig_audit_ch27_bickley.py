import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, scipy.linalg as sl, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
n,L=401,12;y=np.linspace(-L,L,n);h=y[1]-y[0]
D2=(np.diag(np.ones(n-1),1)-2*np.eye(n)+np.diag(np.ones(n-1),-1))/h**2
U=1/np.cosh(y)**2;Upp=4*U-6*U**2
def modes(al):
    A=D2-al**2*np.eye(n);B=np.diag(U)@A-np.diag(Upp)
    w,V=sl.eig(B[1:-1,1:-1],A[1:-1,1:-1]);ok=np.isfinite(w);w,V=w[ok],V[:,ok]
    out={}
    for name,par in (('sin',1),('var',-1)):   # par=1: phi even
        best=None
        for k in range(len(w)):
            v=V[:,k];sym=np.linalg.norm(v-par*v[::-1])/np.linalg.norm(v)
            if sym<1e-3 and (best is None or w[k].imag>w[best[0]].imag): best=(k,v)
        k,v=best;ph=np.zeros(n,complex);ph[1:-1]=v;out[name]=(al*w[k].imag,ph)
    return out
als=np.arange(0.1,1.21,0.05);g={'sin':[],'var':[]}
for al in als:
    m=modes(al)
    for k in g:g[k].append(max(m[k][0],0))
fig,ax=plt.subplots(1,2,figsize=(7.4,2.9))
ax[0].plot(als,g['sin'],'k-',label='sinuous ($\\phi$ even)');ax[0].plot(als,g['var'],'r--',label='varicose ($\\phi$ odd)')
ax[0].set_xlabel('wavenumber $\\alpha$ (units of $1/b$)');ax[0].set_ylabel('growth rate $\\sigma=\\alpha c_i$ (units of $U_0/b$)')
ax[0].set_xlim(0,1.2);ax[0].set_ylim(0,0.18);ax[0].set_xticks([0,0.5,0.9,1.2]);ax[0].set_yticks([0,0.05,0.1,0.16,0.18]);ax[0].legend(frameon=False,fontsize=8,loc=(0.45,0.3))
for name,al,st,c in (('sin',0.9,'k-','k'),('var',0.5,'r--','r')):
    ph=modes(al)[name][1];i=np.argmax(abs(ph));ph=ph/ph[i]*abs(ph[i])/abs(ph).max()*np.exp(-1j*np.angle(ph[i]/abs(ph[i])+0)) if False else ph/ph[i]
    ph=ph/np.abs(ph).max()
    ax[1].plot(ph.real,y,st,label={'sin':'sinuous, $\\alpha=0.9$','var':'varicose, $\\alpha=0.5$'}[name])
ax[1].plot(U,y,'b:',label='base flow $U(y)$')
ax[1].set_ylim(-4,4);ax[1].set_xlabel('$\\mathrm{Re}\\,\\hat v(y)$ (normalised) and $U(y)/U_0$');ax[1].set_ylabel('$y/b$')
ax[1].set_yticks([-4,0,4]);ax[1].set_xticks([-1,0,1]);ax[1].axhline(0,color='0.7',lw=0.5);ax[1].set_xlim(-1.1,3.0);ax[1].legend(frameon=False,fontsize=7,loc='center right')
fig.tight_layout()
fig.savefig('figures/ch27_bickley.pdf',metadata={'Title':'ch27 Bickley jet sinuous and varicose growth rates','Subject':'script: scripts/fig_audit_ch27_bickley.py; created '+datetime.datetime.now().isoformat()+'; params: U=sech^2 y, Rayleigh FD n=401, L=12','Creator':'matplotlib'})
print(max(g['sin']),max(g['var']))
