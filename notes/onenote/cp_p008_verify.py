import numpy as np
from scipy import special as sp, integrate as si
C=1.5
# P185
for r in (2.0,1.0):
    print('P185 kr/kc=',r,'frac',sp.gammainc(2/3,(np.pi**2/12)*r**2))
# direct integral check
a=np.pi**2/12
f=lambda t:t**(-1/3)*np.exp(-t)
print(si.quad(f,0,a*4)[0]/si.quad(f,0,np.inf)[0])
# P187
kcL=(15*C/2)**1.5; print('kcL',kcL,'D/lEI',6*np.pi/(0.43*kcL))
I0=si.quad(lambda x:(1-np.exp(-x))*x**(-4/3),0,np.inf)[0]; print('I0',I0,3*sp.gamma(2/3))
kcLg=np.pi*(5*C*I0/96**(1/3))**1.5; print('gauss kcL',kcLg,'D/L',np.pi/kcLg)
# direct check: <kr>/k for Gaussian at D/L from formula
D_L=np.pi/kcLg
val=C*si.quad(lambda x:(1-np.exp(-D_L**2*x**2/12))*x**(-5/3),0,np.inf,limit=500)[0]
print('direct kr/k',val)
# P188
print('P188',(kcLg/kcL)**3,(2*kcLg/kcL)**3)
# P189
print('P189',2**4.5, (0.1/0.2)**(-4.5))
# P191
print('af sharp',1.5*np.pi**(4/3),si.quad(lambda s:2*s**(1/3),0,np.pi)[0])
print('af gauss',12**(2/3)*sp.gamma(2/3),si.quad(lambda s:2*s**(1/3)*np.exp(-s**2/12),0,np.inf)[0])
# P192
print('af cauchy',2*(12/np.pi)**(4/3)*sp.gamma(4/3),si.quad(lambda s:2*s**(1/3)*np.exp(-np.pi*s/12),0,np.inf)[0])
b0=(2*sp.gamma(4/3)*C)**0.75; print('beta0',b0,2*np.pi/3,'coef',np.pi/(12*b0))
# check S2 formula numerically, eta=1, Delta=3, eps=1
eta,D,b=1.0,3.0,2*np.pi/3
num=2*C*si.quad(lambda k:k**(1/3)*np.exp(-np.pi*k*D/12-b*k*eta),0,np.inf)[0]
print('S2 num',num,'formula',2*sp.gamma(4/3)*(np.pi/12+b*eta/D)**(-4/3)*C/D**(4/3),'approx',(eta+D/8)**(-4/3))
# P193
print('af pao',18*np.pi**(-2/3),si.quad(lambda s:2*s**(1/3)*np.exp(-np.pi**(2/3)/12*s**(4/3)),0,np.inf)[0])
c=np.pi**(2/3)/(18*C); print('pao coef',c,'1/c^(3/4)',c**-0.75)
S2=2*C*si.quad(lambda k:k**(1/3)*np.exp(-1.5*C*(k*eta)**(4/3)-np.pi**(2/3)/12*(k*D)**(4/3)),0,np.inf)[0]
print('pao S2',S2,1/(eta**(4/3)+c*D**(4/3)))
# P194
D=1.0;kc=np.pi/D;print('P194',si.quad(lambda k:C*k**(-5/3),kc,np.inf)[0],1.5*C*(D/np.pi)**(2/3))
# P200
print('P200 eps_f/eps at D/eta=8,32:',[(1+x/8)**(-4/3) for x in (8,32)])
# P201
x=np.linspace(1e-3,0.5,5);
print('P201',[( (np.sin(t/2)/(t/2)-(1-t**2/24+t**4/1920)),(np.exp(-t**2/24)-(1-t**2/24+t**4/1152))) for t in (0.5,1.0)])
print('1/1920',1/1920,'1/1152',1/1152, 'at kD=2',np.sin(1)/1,np.exp(-4/24))
# P210
rng=np.random.default_rng(1);S=np.exp(0.5*rng.standard_normal(4_000_000)*1.0) # var ln S^2 =1 => sd lnS=0.5
rho=-np.mean(S**3)/np.sqrt(np.mean(S**4)*np.mean(S**2)); print('P210',rho,-np.exp(-1/8))
# P211
for L0L in (2*np.pi,8*0.43):
    k0L=2*np.pi/L0L;N=4*np.pi/3*(kcL/k0L)**3;print('P211 L0/L',L0L,'k0L',k0L,'N',N,N**(1/3))
# P190 MC
v=rng.standard_normal((2_000_000,3));v/=np.linalg.norm(v,axis=1)[:,None]
for r in (1.5,3.0):
    kc_over=1/r
    print('P190',r,np.mean(v[:,0]**2+v[:,1]**2<kc_over**2),1-np.sqrt(1-kc_over**2), np.mean(abs(v[:,0])<kc_over),kc_over)
print('--- extra checks')
N=1024;x=2*np.pi*np.arange(N)/N;k=np.fft.fftfreq(N,1/N)
u=rng.standard_normal(N);U=np.fft.fft(u)
u=np.fft.ifft(U*np.exp(-(k/60)**2)).real;U=np.fft.fft(u)
v=np.fft.ifft(U*(-1j*np.sign(k))).real   # Hilbert partner: odd cross-spectrum
def filt(f,G):return np.fft.ifft(np.fft.fft(f)*G).real
kc=30;Gs=(abs(k)<kc).astype(float);Gg=np.exp(-(k*(np.pi/kc))**2/24)
for nm,G in (('sharp',Gs),('gauss',Gg)):
    dub=filt(np.gradient(u,x[1]) if False else np.fft.ifft(1j*k*np.fft.fft(u)).real,G)
    vp=v-filt(v,G); up=u-filt(u,G)
    print(nm,'<d(ubar)/dx v\'>',np.mean(dub*vp),' <d(ubar)/dx u\'>',np.mean(dub*up),' <ubar u\'>',np.mean(filt(u,G)*up))
# P186
h=2*np.pi/N*4;Dh=(np.roll(u,-2)-np.roll(u,2))/h  # h=4 grid spacings, shifts of h/2=2 pts
ratio=np.fft.fft(Dh)/(1j*k*np.fft.fft(u)+1e-300)
kk=np.array([3,17,40]);print('P186',[ (ratio[i].real, np.sin(k[i]*h/2)/(k[i]*h/2)) for i in kk])
# P183 projection: LS onto 5 polynomial basis, apply twice
xs=np.linspace(0,1,400);Phi=np.stack([xs**n for n in range(5)],1)
def P(f):return Phi@np.linalg.lstsq(Phi,f,rcond=None)[0]
f=np.sin(7*xs)+rng.standard_normal(400)*.1;print('P183 |P(Pf)-Pf|',abs(P(P(f))-P(f)).max(),'resid proj',abs(P(f-P(f))).max())
# P181
print('P181',np.exp(-(k[5]*1.0)**2/24)*np.exp(-(k[5]*2.0)**2/24)-np.exp(-(k[5]**2)*5/24))
