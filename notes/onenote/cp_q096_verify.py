import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
# A wake local slope with virtual origin
x0=10
for x in (20,30,50,100,300): print('wake slope x/D=%d p=%.3f'%(x,0.5*x/(x-x0)))
# B round jet constant eddy viscosity profile
x,r,A,k,nu,s=sp.symbols('x r A k nu s',positive=True)
u=A/x/(1+k*r**2/x**2)**2
ux=sp.diff(u,x)
v=-sp.integrate(sp.simplify(s*ux.subs(r,s)),(s,0,r))/r
res=sp.simplify(u*ux+v*sp.diff(u,r)-nu*(sp.diff(u,r,2)+sp.diff(u,r)/r))
print('residual',res); sol=sp.solve(sp.numer(sp.together(res)),nu); print('nu=',sol)
a2=np.sqrt(2)-1; print('Lorentz tail at 2 r_half: %.4f  Gaussian %.4f'%((1+4*a2)**-2,np.exp(-4*np.log(2))))
print('at 1.5 r1/2', (1+2.25*a2)**-2, np.exp(-2.25*np.log(2)))
# C MTT stratified, jet and plume (alpha=0.1), N=1
al=0.1
def zmax(M0,F0):
    def f(z,y):
        Q,P,F=y; M=np.sqrt(max(P,1e-300)); return [2*al*np.sqrt(np.pi*M),2*F*Q,-Q]
    ev=lambda z,y:y[1]-1e-8; ev.terminal=True
    z0=1e-6 if M0>0 else 0.05
    if M0>0: y0=[2*al*np.sqrt(np.pi*M0)*z0,M0**2,F0]
    else: y0=[ (6/5*al)**2*np.pi*z0**(5/3)*(25*F0/(48*np.pi*al**2))**(1/3),(np.pi*(6/5*al)**2)**2*(25*F0/(48*np.pi*al**2))**(2/3)*z0**(8/3),F0]
    s=solve_ivp(f,[z0,100],y0,events=ev,rtol=1e-10,atol=1e-14,max_step=0.01)
    return s.t[-1],s
zj,_=zmax(1.0,0.0); print('jet zmax/(M0^1/4 N^-1/2)=',zj)
zp,sp_=zmax(0,1.0); print('plume zmax/(F^1/4 N^-3/4)=',zp)
# D Froude
D=0.05;U=2;gp=9.81*0.25; Fr=U/np.sqrt(gp*D); print('g\'',gp,'Fr',Fr,'Ri',1/Fr**2,'LM/D',(np.pi/4)**0.25*Fr,'LM',(np.pi/4)**0.25*Fr*D)
M0=np.pi*D**2/4*U**2;B0=gp*np.pi*D**2/4*U;print('LM direct',M0**.75/B0**.5)
# E alpha conversions
S=0.094;bG=S/np.sqrt(np.log(2));bT=np.sqrt(2)*bG;print('bG',bG,'bT',bT,'alphaT',bT/2,'alphaG',bT/2/np.sqrt(2))
print('Q/Q0 coef',4*bG**2*5.8,'dQ/dx coef',2*np.pi*bG*(bT/2/np.sqrt(2))*5.8*4/np.pi)
print('plume b_T/z for alpha .1/.12',1.2*.1,1.2*.12,'jet', 2*bT/2)
# F threshold
for e in (0.1,0.01): print('eps',e,'b_eps/b',np.sqrt(np.log(1/e)),'Q frac',1-e)
print('ratio',np.sqrt(np.log(100))/np.sqrt(np.log(10)))
print('inflow at r=x /Uc',0.295*np.pi/4/(2*np.pi)/5.8)
# G Gaussian plume with lambda
b,F,al_,lam,z=sp.symbols('beta F alpha lambda z',positive=True)
Aa=(3*(1+lam**2)*F/(2*sp.pi*(6*al_/5)**2))**sp.Rational(1,3)
print('A_G lam=1',sp.simplify(Aa.subs(lam,1)**3), 'ratio lam1.2/1',((1+1.44)/2)**(1/3),'alpha 20% ->',1.2**(-2/3))
Cc=2*Aa**2/(3*lam**2)
beta=6*al_/5
Qp=sp.Rational(5,3)*sp.pi*beta**2*Aa-2*sp.pi*beta*al_*Aa; print(sp.simplify(Qp))
# H crossflow, rot, bubbles
print('rot',27**.25*(1e-4)**-.75,'plume strat length',27**.25*0.01**-.75)
print('lm:', 'Mjet',(1.0)**.5)
print('bubble z',(2.55*0.1**(1/3)/0.2)**3, 2.55*0.1**(1/3))
print('nonBous', (0.5)**.5)
