"""Audit figure ch10: longitudinal f(r) and transverse g(r)=f+r f'/2 correlation coefficients of isotropic turbulence (model f)."""
from figstyle import *
L=1.0; a=np.pi/(4*L**2); r=np.linspace(0,4,801)
f=np.exp(-a*r**2); g=(1-a*r**2)*f
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(r,f,'k-',label=r'$f(r)$ longitudinal'); ax.plot(r,g,'r--',label=r'$g(r)=f+\frac{1}{2}\,r f^{\prime}$ transverse')
lam=np.sqrt(2/ (2*a)) # f=1-r^2/lambda_f^2 -> lambda_f^2=1/a
lf=1/np.sqrt(a); rr=np.linspace(0,1.6,100); ax.plot(rr,1-rr**2/lf**2,'b:',label=r'parabola $1-r^2/\lambda_f^2$')
ax.axhline(0,color='gray',lw=0.6); ax.axvline(L,color='c',lw=0.8,ls='-.'); ax.text(L+0.05,0.8,r'$L=\int_0^\infty f\,\mathrm{d}r$',color='c',fontsize=9)
ax.set_xlim(0,4); ax.set_ylim(-0.3,1.05); ax.set_xticks([0,1,2,3,4]); ax.set_yticks([-0.2,0,0.5,1])
ax.set_xlabel(r'$r/L$ (separation over integral scale)'); ax.set_ylabel(r'correlation coefficient'); ax.legend(loc='upper right')
save(fig,'ch10_audit_fg',params=dict(model='f=exp(-pi r^2/(4L^2))',L=L,note='int_0^inf g dr = L/2'))
print('int f',np.trapz(f,r),'int g',np.trapz(g,r),'lambda_f/L',lf)
