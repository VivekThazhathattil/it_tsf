import numpy as np, matplotlib.pyplot as plt, figstyle, scipy.linalg as sl
# Rayleigh eq for U=tanh y: (U-c)(phi''-a^2 phi)-U'' phi=0, phi->0 at |y|->inf; finite differences on [-L,L]
N=600;L=12.; y=np.linspace(-L,L,N+2)[1:-1]; h=y[1]-y[0]
D2=(np.diag(-2*np.ones(N))+np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1))/h**2
U=np.tanh(y); Upp=-2*np.tanh(y)/np.cosh(y)**2
def growth(a):
    # U(D2-a^2)phi - U'' phi = c (D2-a^2) phi  -> generalized eig
    A=np.diag(U)@(D2-a**2*np.eye(N))-np.diag(Upp); B=D2-a**2*np.eye(N)
    w=sl.eigvals(A,B); w=w[np.isfinite(w)]; return a*w.imag.max()
al=np.linspace(0.02,1.1,55); gr=np.array([growth(a) for a in al])
i=gr.argmax(); print('max omega_i',gr[i],'at alpha',al[i])
from scipy.optimize import minimize_scalar
m=minimize_scalar(lambda a:-growth(a),bounds=(0.35,0.55),method='bounded'); print('refined',-m.fun,m.x, 'neutral alpha=1 growth',growth(1.0),'growth(0.95)',growth(0.95))
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
ax[0].plot(al,gr,'k-',label='Rayleigh equation, $U=\\tanh y$'); ax[0].plot(al,al,'r--',label='vortex sheet, $\\omega_i=\\alpha\\,\\Delta U/2$')
ax[0].set_ylim(0,1.1); ax[0].set_xlabel('wavenumber $\\alpha$'); ax[0].set_ylabel('growth rate $\\omega_i=\\alpha c_i$'); ax[0].legend(loc='upper left',fontsize=8)
yy=np.linspace(-3,3,300); ax[1].plot(np.tanh(yy),yy,'k-',label='$U$'); ax[1].plot(-2*np.tanh(yy)/np.cosh(yy)**2,yy,'r--',label="$U''$")
ax[1].axhline(0,color='b',ls=':',lw=0.8); ax[1].set_xlabel('$U(y)$, $U\'\'(y)$'); ax[1].set_ylabel('$y$'); ax[1].legend(loc='lower right')
fig.subplots_adjust(wspace=0.35); figstyle.save(fig,'ch25_more2_rayleigh',params=dict(N=N,L=L))
