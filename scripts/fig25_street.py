import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
a=1.0; h=0.281*a; Gm=1.0
def cot(z): return np.cos(z)/np.sin(z)
# complex velocity of row of vortices strength G spacing a: u-iv=(G/(2 i a)) * pi... use exact: (G*pi/(2 i a))? derive: w=(G/2 pi i) ln sin(pi z/a) -> w'=(G/(2 i a)) cot(pi z/a)
zu=0+1j*h/2; zl=a/2-1j*h/2
def vel(z):
    f=(-Gm/(2j*a))*cot(np.pi*(z-zu)/a)+(Gm/(2j*a))*cot(np.pi*(z-zl)/a)
    return np.conj(f)
# velocity of upper vortex from the lower row only
z0=zu; f=(Gm/(2j*a))*cot(np.pi*(zu-zl)/a); Vs=np.conj(f); print('street speed',Vs,'theory',Gm/(2*a)*np.tanh(np.pi*h/a))
x=np.linspace(-1.6,1.6,400); y=np.linspace(-0.9,0.9,300); X,Y=np.meshgrid(x,y); Z=X+1j*Y
W=vel(Z)-Vs
fig,ax=plt.subplots(figsize=(6.4,3.0))
ax.streamplot(X,Y,W.real,W.imag,color='b',linewidth=0.6,density=1.5,arrowsize=0.6)
for n in range(-2,3):
    ax.plot(n*a,h/2,'ro',ms=5,mfc='w'); ax.plot(n*a+a/2,-h/2,'ko',ms=5)
ax.set_aspect('equal'); ax.set_xlim(-1.6,1.6); ax.set_ylim(-0.9,0.9); ax.set_xlabel('$x/a$'); ax.set_ylabel('$y/a$')
fs.save(fig,'ch25_street',params=dict(h_over_a=h/a))
# Strouhal vs Re (Roshko 1954 laminar-street correlation) with plateau note
Re=np.linspace(50,150,100); St=0.212*(1-21.2/Re)
fig,ax=plt.subplots(figsize=(4.6,3.1))
ax.plot(Re,St,'k-',label='Roshko (1954), $50<\\Re<150$')
Rw=np.linspace(49,178,100); ax.plot(Rw,0.1816-3.3265/Rw+1.6e-4*Rw,'r--',label='Williamson (1989), parallel shedding')
ax.axhline(0.2,color='b',ls=':',label='$St\\approx0.2$ ($300<\\Re<10^5$)')
ax.set_xlabel('$\\Re_D$'); ax.set_ylabel('$St=fD/U$'); ax.set_xlim(40,190); ax.set_ylim(0.1,0.22); ax.legend(fontsize=8,loc='lower right')
fs.save(fig,'ch25_strouhal')
print(0.212*(1-21.2/100), 0.1816-3.3265/100+1.6e-4*100)
