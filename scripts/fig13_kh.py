from figstyle import *
import scipy.linalg as sl
# Rayleigh equation (U-c)(phi''-a^2 phi)-U'' phi=0 for U=tanh(y): growth rate of the Kelvin-Helmholtz mode
N=600;Ly=14;y=np.linspace(-Ly,Ly,N);h=y[1]-y[0];U=np.tanh(y);Upp=-2*np.tanh(y)/np.cosh(y)**2
D2=(np.diag(-2*np.ones(N))+np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1))/h**2
def grow(a):
    B=D2-a*a*np.eye(N);Am=np.diag(U)@B-np.diag(Upp)
    w,v=sl.eig(Am[1:-1,1:-1],B[1:-1,1:-1]);i=np.argmax(w.imag);return w[i],v[:,i]
al=np.linspace(0.03,1.0,50);wi=[a*grow(a)[0].imag for a in al]
j=int(np.argmax(wi));print('max omega_i',wi[j],'at alpha',al[j])
c,v=grow(al[j]);phi=np.zeros(N,complex);phi[1:-1]=v
fig,ax=plt.subplots(1,3,figsize=(7.4,2.6))
ax[0].plot(U,y,'k-');ax[0].set_xlabel(r'$U/U_1$');ax[0].set_ylabel(r'$y/b$');ax[0].set_ylim(-4,4);ax[0].set_xlim(-1,1)
ax[1].plot(al,wi,'r-');ax[1].plot(al[j],wi[j],'ko',ms=4);ax[1].set_xlabel(r'$\alpha b$');ax[1].set_ylabel(r'$\omega_i b/U_1$');ax[1].set_xlim(0,1);ax[1].set_ylim(0,0.2)
ax[1].axvline(1,color='b',ls=':')
ph=phi/phi[np.argmax(abs(phi))]
ax[2].plot(abs(ph),y,'k-',label=r'$|\hat\phi|$');ax[2].plot(ph.real,y,'r--',label=r'$\Re\hat\phi$');ax[2].plot(ph.imag,y,'b-.',label=r'$\Im\hat\phi$')
ax[2].set_ylim(-4,4);ax[2].set_xlabel(r'$\hat\phi(y)$');ax[2].set_ylabel(r'$y/b$');ax[2].legend(fontsize=7)
fig.tight_layout();save(fig,'ch13_kh_growth',params=dict(N=N,Ly=Ly,profile='tanh'))
