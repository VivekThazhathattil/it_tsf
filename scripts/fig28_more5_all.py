import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import fsolve, brentq
g=9.81
# ---- Q1 sound speeds
R=287.; T=293.15; gam=1.4
cia=np.sqrt(R*T); ca=np.sqrt(gam*R*T); print('Q1 iso',cia,'ad',ca,'ratio',ca/cia,'sqrt1.4',np.sqrt(1.4),'Newton err',1-cia/ca)
chi=2.1e-5
print(' dT for p=1 Pa,20 Pa:',(gam-1)/gam*T/101325*1,(gam-1)/gam*T/101325*20)
f=np.logspace(1,11,300); w=2*np.pi*f; dT=np.sqrt(2*chi/w); lam=ca/f
print(' delta_T at 1 kHz mm',np.sqrt(2*chi/(2*np.pi*1e3))*1e3,' lam 1kHz',ca/1e3,' ratio chi*w/c^2 at 1kHz',chi*2*np.pi*1e3/ca**2,' f where dT=lam',np.pi*ca**2/chi, 'f where chi k^2=omega', ca**2/chi/(2*np.pi))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2)); gg=np.linspace(1,1.7,100)
ax[0].plot(gg,1/np.sqrt(gg),'k-'); ax[0].axvline(1.4,c='r',ls='--'); ax[0].set_xlabel('ratio of specific heats $\\gamma$'); ax[0].set_ylabel('$c_{iso}/c_{ad}=\\gamma^{-1/2}$'); ax[0].text(1.42,0.9,'air: 0.845',color='r',fontsize=8)
ax[1].loglog(f,lam,'k-',label='wavelength $\\lambda$'); ax[1].loglog(f,dT,'r--',label='thermal depth $\\delta_T$'); ax[1].set_xlabel('frequency (Hz)'); ax[1].set_ylabel('length (m)'); ax[1].legend(fontsize=8,loc='lower left'); ax[1].axvline(20e3,c='0.6',ls=':')
fig.tight_layout(); fs.save(fig,'ch28_more5_sound',params=dict(T=T,chi=chi))
# ---- Q2 reflected shock
def inc(Ms,gam=1.4,p1=101325.,T1=293.15,R=287.):
    c1=np.sqrt(gam*R*T1); rho1=p1/(R*T1)
    pr=1+2*gam/(gam+1)*(Ms**2-1); rr=(gam+1)*Ms**2/((gam-1)*Ms**2+2); u2=2/(gam+1)*c1*(Ms-1/Ms)
    return c1,rho1,pr*p1,rr*rho1,u2
def refl(Ms,gam=1.4,p1=101325.,T1=293.15,R=287.):
    c1,rho1,p2,rho2,u2=inc(Ms,gam,p1,T1,R); e2=p2/((gam-1)*rho2); h2=gam*p2/((gam-1)*rho2)
    def F(v):
        Wr,rho5,p5=v; ui=u2+Wr
        return [rho2*ui-rho5*Wr,(p2+rho2*ui**2)-(p5+rho5*Wr**2),(h2+0.5*ui**2)-(gam*p5/((gam-1)*rho5)+0.5*Wr**2)]
    Wr,rho5,p5=fsolve(F,[u2*0.8,3*rho2,3*p2],xtol=1e-12); c2=np.sqrt(gam*p2/rho2)
    return dict(Wr=Wr,p5=p5,rho5=rho5,Mr=(u2+Wr)/c2,p2=p2,u2=u2,c1=c1,T5=p5/(rho5*R),T2=p2/(rho2*R),rho2=rho2,p1=p1)
def Mr_formula(Ms,gam=1.4):
    rhs=Ms/(Ms**2-1)*np.sqrt(1+2*(gam-1)/(gam+1)**2*(Ms**2-1)*(gam+1/Ms**2)); return brentq(lambda M:M/(M**2-1)-rhs,1.0001,50)
r=refl(2.0); print('Q2 Ms=2',{k:round(float(v),4) for k,v in r.items()}, 'Mr formula',Mr_formula(2.0),'p5/p1',r['p5']/r['p1'],'p5/p2',r['p5']/r['p2'],'T5/T1',r['T5']/293.15,'T5',r['T5'],'T2',r['T2'])
W=2*r['c1']; print(' incident shock speed',W,'u2',r['u2'],' reflected lab speed -',r['Wr'],' L=3 m: t_arr ms',3/W*1e3,' reflected reaches x: t after reflection to 1 m', 1/r['Wr']*1e3)
tab=[]
for Ms in [1.05,1.1,1.5,2,3,5,10,100]:
    q=refl(Ms); tab.append((Ms,q['Mr'],Mr_formula(Ms),q['p2']/q['p1'],q['p5']/q['p1'],q['p5']/q['p2'],q['T5']/293.15)); print('  Ms %.2f Mr %.4f (formula %.4f) p2/p1 %.3f p5/p1 %.3f p5/p2 %.4f T5/T1 %.3f'%tab[-1])
Msv=np.linspace(1.01,8,200); P5=[refl(m)['p5']/101325. for m in Msv]; P2=[inc(m)[2]/101325. for m in Msv]
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(Msv,P5,'k-',label='$p_5/p_1$ (after reflection)'); ax[0].plot(Msv,P2,'r--',label='$p_2/p_1$ (incident)'); ax[0].plot(Msv,2*np.array(P2)-1,'b-.',label='acoustic doubling'); ax[0].set_xlabel('incident shock Mach number $M_s$'); ax[0].set_ylabel('pressure ratio'); ax[0].legend(fontsize=8,loc='upper left')
ax[1].plot(Msv,np.array(P5)/np.array(P2),'k-'); ax[1].axhline(2,c='b',ls='-.'); ax[1].axhline(8,c='r',ls='--'); ax[1].set_xlabel('$M_s$'); ax[1].set_ylabel('$p_5/p_2$ (reflection factor)'); ax[1].set_ylim(1.8,8.5)
fig.tight_layout(); fs.save(fig,'ch28_more5_reflect',params=dict(gamma=1.4))
# ---- Q3 dam break
h0=2.0; c0=np.sqrt(g*h0)
print('Q3 c0',c0,'front',2*c0,'h(0)',4*h0/9,'u(0)',2*c0/3,'q',8/27*h0*c0)
def ritter(x,t):
    xi=x/t; h=np.where(xi<-c0,h0,np.where(xi<2*c0,(2*c0-xi)**2/(9*g),0.)); u=np.where(xi<-c0,0,np.where(xi<2*c0,2/3*(c0+xi),0.)); return h,u
def stoker(h1,h0=h0):
    c0=np.sqrt(g*h0)
    fm=lambda hm:2*(c0-np.sqrt(g*hm))-(hm-h1)*np.sqrt(g*(hm+h1)/(2*hm*h1))
    hm=brentq(fm,h1*1.0001,h0); um=2*(c0-np.sqrt(g*hm)); S=hm*um/(hm-h1); return hm,um,S
h1=0.2; hm,um,S=stoker(h1); print(' Stoker h1=0.2: hm',hm,'um',um,'bore S',S,'Fr bore',S/np.sqrt(g*h1),' hm/h0',hm/h0, ' ritter limit check h1=1e-4:',stoker(1e-4))
for r_ in [0.01,0.1,0.2,0.5]: print('   h1/h0',r_,stoker(r_*h0))
def exact_wet(x,t,h1):
    hm,um,S=stoker(h1); cm=np.sqrt(g*hm); xi=x/t; hr=(2*c0-xi)**2/(9*g)
    h=np.where(xi<-c0,h0,np.where(xi<um-cm,hr,np.where(xi<S,hm,h1))); return h,um-cm
# HLL finite volume
def hll(h1,T,N=4000,Lx=40.):
    x=np.linspace(-Lx/2,Lx/2,N,endpoint=False)+Lx/N/2; dx=Lx/N; h=np.where(x<0,h0,h1); q=np.zeros(N); t=0
    while t<T:
        u=q/h; c=np.sqrt(g*h); dt=min(0.4*dx/np.max(np.abs(u)+c),T-t)
        hl,hr=h[:-1],h[1:]; ul,ur=u[:-1],u[1:]; cl,cr=c[:-1],c[1:]
        SL=np.minimum(ul-cl,ur-cr); SR=np.maximum(ul+cl,ur+cr)
        Fl=np.array([hl*ul,hl*ul**2+0.5*g*hl**2]); Fr=np.array([hr*ur,hr*ur**2+0.5*g*hr**2]); Ul=np.array([hl,hl*ul]); Ur=np.array([hr,hr*ur])
        F=np.where(SL>=0,Fl,np.where(SR<=0,Fr,(SR*Fl-SL*Fr+SL*SR*(Ur-Ul))/(SR-SL)))
        h[1:-1]-=dt/dx*(F[0,1:]-F[0,:-1]); q[1:-1]-=dt/dx*(F[1,1:]-F[1,:-1]); h[0],h[-1]=h[1],h[-2]; q[0],q[-1]=q[1],q[-2]; t+=dt
    return x,h
Tt=2.0; xh,hh=hll(h1,Tt); he,_=exact_wet(xh,Tt,h1)
print(' HLL vs exact wet: L1 error',np.mean(np.abs(hh-he)),'max h in numerical plateau',hh[(xh>1)&(xh<7)].mean(),'exact hm',hm,'bore position num', xh[np.where(hh>(hm+h1)/2)[0][-1]],' exact',S*Tt)
xd,hd=hll(1e-3,Tt); hr_,_=ritter(xd,Tt); print(' dry-ish HLL (h1=1e-3) L1 err',np.mean(np.abs(hd-hr_)),'front num',xd[np.where(hd>0.05)[0][-1]],'exact',2*c0*Tt)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2)); xx=np.linspace(-20,20,2000)
ax[0].plot(xx,ritter(xx,Tt)[0],'k-',label='exact (dry bed)'); ax[0].plot(xd[::40],hd[::40],'ro',ms=2.5,label='finite volume'); ax[0].set_xlim(-15,25); ax[0].set_xlabel('$x$ (m)'); ax[0].set_ylabel('depth $h$ (m)'); ax[0].legend(fontsize=8)
ax[1].plot(xx,exact_wet(xx,Tt,h1)[0],'k-',label='exact (wet bed)'); ax[1].plot(xh[::40],hh[::40],'ro',ms=2.5,label='finite volume'); ax[1].set_xlim(-15,25); ax[1].set_xlabel('$x$ (m)'); ax[1].set_ylabel('depth $h$ (m)'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch28_more5_dam',params=dict(h0=h0,h1=h1,t=Tt))
# ---- Q4 Ro Ek Ta
Om=7.292e-5
sys=[('synoptic atmosphere',10.,1e6,1e4,1.5e-5,2*Om*np.sin(np.radians(45))),('ocean mesoscale eddy',0.1,1e5,4e3,1e-6,2*Om*np.sin(np.radians(35))),('lab turntable',0.01,0.1,0.1,1e-6,2.0),('tea cup stirred',0.1,0.04,0.06,1e-6,2*7.0)]
rows=[]
for nm,U,L,H,nu,f in sys:
    Ro=U/(f*L); Ek=nu/(f*H**2); Re=U*L/nu; Ta=(f*H**2/nu)**2; print('Q4',nm,'f %.3g Ro %.3g Ek %.3g Re %.3g Ta %.3g'%(f,Ro,Ek,Re,Ta),' Ro/Ek (L/H)^2',Ro/Ek*(L/H)**2)
    rows.append((nm,Ro,Ek,Re))
for nu_e in [1e-2,1.0]:
    print(' eddy ocean Ek',nu_e/(sys[1][5]*4e3**2),' eddy atmos Ek',nu_e/(sys[0][5]*1e4**2),'nu_e',nu_e)
N=1e-2; print(' Rd ocean',N*4e3/sys[1][5]/1e3,'km (N=1e-2/s assumed? )'); print(' Rd atm N=0.01',0.01*1e4/sys[0][5]/1e3,'km')
fig,ax=plt.subplots(figsize=(5.4,3.8)); sy=['o','s','^','d']; cl=['k','r','b','c']
for (nm,Ro,Ek,Re),m,c in zip(rows,sy,cl): ax.loglog(Ek,Ro,m,c=c,label=nm)
ee=np.logspace(-11,-3,10)
for Rv,ls in [(1e2,'-'),(1e4,'--'),(1e6,'-.'),(1e8,':')]: ax.loglog(ee,Rv*ee,c='0.5',ls=ls,lw=0.8,label='$Re\\,(H/L)^2=10^{%d}$'%np.log10(Rv))
ax.set_xlabel('Ekman number $E_k=\\nu/(fH^2)$'); ax.set_ylabel('Rossby number $Ro=U/(fL)$'); ax.legend(fontsize=7,loc='upper right',ncol=2); ax.set_xlim(1e-11,1e-3); ax.set_ylim(1e-4,1e1)
fig.tight_layout(); fs.save(fig,'ch28_more5_numbers',params={})
