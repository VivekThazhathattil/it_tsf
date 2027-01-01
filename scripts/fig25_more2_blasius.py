import numpy as np, matplotlib.pyplot as plt, figstyle
# flat plate as degenerate Joukowski ellipse: z=zeta+c^2/zeta, circle |zeta|=c (flat plate chord 4c); rho=U=1
c=1.0;U=1.;rho=1.
def FM(alpha,Gam=None):
    # Kutta: Gamma=4 pi U c sin(alpha)
    G=4*np.pi*U*c*np.sin(alpha) if Gam is None else Gam
    t=np.linspace(0,2*np.pi,20001)[:-1]; Rc=1.7*c; zeta=Rc*np.exp(1j*t); dz=1j*zeta*(t[1]-t[0]) # dzeta
    # complex potential in zeta (circle radius c, stream at angle alpha, clockwise circulation G): 
    # w=U(e^{-i a} zeta + e^{i a}c^2/zeta) + i G/(2 pi) ln zeta
    dw=U*(np.exp(-1j*alpha)-np.exp(1j*alpha)*c**2/zeta**2)+1j*G/(2*np.pi*zeta)
    dzdzeta=1-c**2/zeta**2
    with np.errstate(all='ignore'):
        # at trailing edge zeta=c, dzdzeta=0; Kutta makes dw vanish there too; integrand (dw)^2/dzdzeta
        f1=np.where(np.abs(dzdzeta)<1e-12,0,dw**2/dzdzeta)
        z=zeta+c**2/zeta; f2=np.where(np.abs(dzdzeta)<1e-12,0,z*dw**2/dzdzeta)
    I1=np.sum(f1*dz); I2=np.sum(f2*dz)
    Fc=1j*rho/2*I1; M=-0.5*rho*np.real(I2)
    return Fc.real,-Fc.imag,M,G
for a in np.radians([2.,5.,10.]):
    Fx,Fy,M,G=FM(a); print('alpha',np.degrees(a),'Fx',Fx,'Fy (in stream-fixed frame x,y; stream at angle a)',Fy,'M',M,'rho U G',G,'pi/4 rho U^2 (4c)^2 sin cos',np.pi/4*16*np.sin(a)*np.cos(a))
al=np.radians(np.linspace(-2,12,40))
res=np.array([FM(a) for a in al])
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
ax[0].plot(np.degrees(al),np.sign(res[:,1])*np.hypot(res[:,0],res[:,1])/(0.5*rho*U**2*4*c),'k-',label='contour integral')
ax[0].plot(np.degrees(al),2*np.pi*np.sin(al),'r--',label='$2\\pi\\sin\\alpha$')
ax[0].set_xlabel('angle of attack $\\alpha$ (deg)'); ax[0].set_ylabel('lift coefficient'); ax[0].legend()
ax[1].plot(np.degrees(al),-res[:,2]/(0.5*rho*U**2*(4*c)**2),'k-',label='contour integral')
ax[1].plot(np.degrees(al),np.pi/2*np.sin(al)*np.cos(al),'r--',label='$(\\pi/2)\\sin\\alpha\\cos\\alpha$')
ax[1].set_xlabel('angle of attack $\\alpha$ (deg)'); ax[1].set_ylabel('nose-up moment coeff.'); ax[1].legend()
fig.subplots_adjust(wspace=0.4)
figstyle.save(fig,'ch25_more2_blasius')
