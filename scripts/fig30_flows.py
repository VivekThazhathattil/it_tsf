import numpy as np, figstyle as fs, matplotlib.pyplot as plt
# ---- Stuart vortices ----
x=np.linspace(-2*np.pi,2*np.pi,400); y=np.linspace(-2.5,2.5,300); X,Y=np.meshgrid(x,y)
fig,ax=plt.subplots(1,2,figsize=(9,3.2))
for a,A,t in [(ax[0],0.0,0),(ax[1],0.5,1)]:
    psi=np.log(np.cosh(Y)+A*np.cos(X))
    a.contour(X,Y,psi,levels=np.linspace(psi.min(),psi.max(),13),colors='k',linewidths=0.6)
    if A>0:
        # vorticity of Stuart solution: w = (1-A^2)/(cosh y + A cos x)^2
        w=(1-A**2)/(np.cosh(Y)+A*np.cos(X))**2; cs=a.contourf(X,Y,w,levels=[0.5*w.max(),w.max()],colors=['0.8'],alpha=0.7)
    a.set_xlabel(r'$x/h$ (streamwise)');a.set_ylabel(r'$y/h$'); a.set_aspect('equal')
fs.save(fig,'ch30_stuart',params=dict(A=[0,0.5],formula='psi=ln(cosh y + A cos x)'))
print('max vort A=.5',(1-.25)/(1-0.5)**2)
# ---- resolvent toy ----
fig,ax=plt.subplots(figsize=(5.2,3.3))
w=np.logspace(-4,1,400)
for Re,ls,c in [(100,'-','k'),(1000,'--','r'),(10000,'-.','b')]:
    nu=1/Re; sv=[]
    for om in w:
        L=np.array([[-nu,0],[-1.0,-nu]],dtype=complex)  # lift-up: u' = -nu u - v ; v' = -nu v  (shear s=1)
        R=np.linalg.inv(-1j*om*np.eye(2)-L); sv.append(np.linalg.svd(R,compute_uv=False)[0])
    ax.loglog(w,sv,ls=ls,color=c,label=r'$Re=%d$'%Re)
    print(Re,sv[0],Re**2)
ax.set_xlabel(r'frequency $\omega$ (in units of shear $s$)');ax.set_ylabel(r'largest gain $\sigma_1(\omega)$');ax.legend()
fs.save(fig,'ch30_resolvent_toy',params=dict(model='2x2 lift-up'))
# ---- cylinder Strouhal ----
fig,ax=plt.subplots(figsize=(5.2,3.3)); Re=np.linspace(49,178,100)
ax.plot(Re,-3.3265/Re+0.1816+1.6e-4*Re,'k-',label='Williamson 1989 (laminar shedding)')
Re2=np.logspace(np.log10(300),5,50); ax.semilogx(Re2*0+Re2,0.2+0*Re2,'r--',label=r'$St\approx0.2$ plateau (approx.)')
ax.set_xscale('log');ax.set_xlabel(r'$Re=U_\infty d/\nu$');ax.set_ylabel(r'$St=fd/U_\infty$');ax.axvline(47,color='b',ls=':');ax.text(48,0.05,r'onset $Re\approx47$',color='b',rotation=90,fontsize=8);ax.legend(loc='lower right');ax.set_ylim(0,0.25)
fs.save(fig,'ch30_strouhal',params=dict(formula='Williamson 1989 St=-3.3265/Re+0.1816+1.6e-4 Re'))
