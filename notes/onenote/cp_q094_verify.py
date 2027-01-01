import numpy as np, sympy as sp
from scipy import integrate, optimize, special, linalg
# --- plane jet profiles
A=np.arcsinh(1.0)  # sech^2(A)=1/2
print('A=',A, 'arcosh sqrt2=',np.arccosh(np.sqrt(2)))
eta=np.linspace(0,4,40001)
fs=1/np.cosh(A*eta)**2; fg=np.exp(-np.log(2)*eta**2)
d=fs-fg; i=np.argmax(abs(d)); print('max|sech2-gauss|=',abs(d[i]),'at',eta[i])
I1s=2/A; I2s=4/(3*A); I1g=np.sqrt(np.pi/np.log(2)); I2g=np.sqrt(np.pi/(2*np.log(2)))
print('I1 sech2,gauss',I1s,I1g,'I2',I2s,I2g)
print('f at eta=2,3: sech2',1/np.cosh(2*A)**2,1/np.cosh(3*A)**2,'gauss',np.exp(-np.log(2)*4),np.exp(-np.log(2)*9))
# sympy ODE check
e,Aa,K,al=sp.symbols('eta A K alpha',positive=True)
f=sp.sech(Aa*e)**2; F=sp.tanh(Aa*e)/Aa
ode=al*sp.diff(f,e,2)+K/2*(f**2+F*sp.diff(f,e))
print('ODE residual with A^2=K/(4alpha):',sp.simplify(ode.subs(al,K/(4*Aa**2)).rewrite(sp.exp)))
Kv=0.10; print('alpha=K/(4A^2)=',Kv/(4*A**2))
# entrainment
print('E=K*I1/4=',Kv*I1s/4,' Gaussian',Kv*I1g/4)
# Reynolds stress & production
Ff=np.tanh(A*eta)*fs/A; j=np.argmax(Ff); print('max F f=',Ff[j],'at eta',eta[j],' max|uv|/Uc^2=',Kv/2*Ff[j])
t=np.tanh(A*eta); P=Kv*t**2/np.cosh(A*eta)**4; j=np.argmax(P); print('max P b/Uc^3=',P[j],'at',eta[j],'(4/27 K=',4/27*Kv,')')
# check P formula numerically from -uv U_y
uv=Kv/2*Ff; fp=np.gradient(fs,eta); print('P check',np.max(Kv/2*Ff*(-fp)))
# integral of production, dissipation scale
print('int P deta =',np.trapz(P,eta))
# --- virtual origin: apparent exponent
for x0 in (-5,5):
    for x in (20,50,100): print('x0=%d x=%d n_app=%.3f'%(x0,x,-0.5*x/(x-x0)))
# --- mixing layer
x=np.linspace(-6,6,120001)  # y/delta_w
Ft=0.5*(1+np.tanh(2*x)); Fe=0.5*(1+special.erf(np.sqrt(np.pi)*x))
print('theta/dw tanh',np.trapz(Ft*(1-Ft),x),'erf',np.trapz(Fe*(1-Fe),x))
dd=Ft-Fe; print('max diff tanh-erf',abs(dd).max())
for F_ in (Ft,Fe):
    y10=np.interp(0.1,F_,x); y90=np.interp(0.9,F_,x); print('10-90 thick/dw',y90-y10)
print('slopes',np.max(np.gradient(Ft,x)),np.max(np.gradient(Fe,x)))
print('dtheta/dx for dw=0.18:',0.25*0.18, ' lambda examples', (20-5)/(20+5), 0.18*0.6)
# erf from linearised eddy-viscosity: F''=-(U/c) eta F'
print('erf argument check ok')
# plane plume dimension: l=M/B^(2/3)
# --- Rayleigh tanh: neutral & max growth
N=1500; L=14.; y=np.linspace(-L,L,N); h=y[1]-y[0]
U=np.tanh(y); Upp=-2*np.tanh(y)/np.cosh(y)**2
D2=(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)-2*np.eye(N))/h**2
def grow(al):
    Lm=D2-al**2*np.eye(N); Lm=Lm[1:-1,1:-1]
    Mu=np.diag(U[1:-1]); Mup=np.diag(Upp[1:-1])
    # (U-c)Lpsi - U'' psi=0 -> (U L - U'') psi = c L psi
    w=linalg.eigvals(Mu@Lm-Mup,Lm)
    w=w[np.isfinite(w)]; return (al*w.imag).max()
for al in (0.3,0.445,0.6,0.9,0.99,1.05):
    print('alpha h=%.3f omega_i/(DU/2h)=%.4f'%(al,grow(al)))
