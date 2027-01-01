"""Quantisation-noise floor of a hot-wire record against the 1D dissipation-range spectrum (Pao model, grid-turbulence numbers)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
U=10.; up=0.15; nu=1.5e-5; eps=0.219375; C=1.5; eta=(nu**3/eps)**.25; a=1.5*C
E=lambda k:C*eps**(2/3)*k**(-5/3)*np.exp(-a*(k*eta)**(4/3))
def E11(k1):
    k=k1*np.logspace(0,np.log10(max(12/(eta*k1),10)),4000); return np.trapezoid(E(k)/k*(1-k1**2/k**2)*k,np.log(k))
def noise(b,fs_,R=5*up): q=2*R/2**b; kN=np.pi*fs_/U; return q**2/12/kN
if __name__=='__main__':
    fsamp=10e3; kN=np.pi*fsamp/U; print('eta',eta,'kN*eta',kN*eta)
    for ke in (0.1,0.3,0.5,1.0): print('k1 eta',ke,'E11',E11(ke/eta))
    for b in (8,10,12,14,16): print(b,'noise',noise(b,fsamp),'ratio to E11(k eta=1)',noise(b,fsamp)/E11(1/eta),'SNR dB (sine full scale)',6.02*b+1.76)
    ke=np.logspace(-2,0.05,60); e11=np.array([E11(v/eta) for v in ke]); fig,ax=plt.subplots(figsize=(5.2,3.4))
    ax.loglog(ke,e11,'k-',label=r'$E_{11}$ (model)')
    for b,ls,c in ((8,'--','r'),(10,'-.','b'),(12,':','c'),(14,(0,(5,1,1,1,1,1)),'m')): ax.axhline(noise(b,fsamp),color=c,ls=ls,label=r'noise floor, $b=%d$ bits'%b)
    ax.axvline(kN*eta,color='g',ls='-',lw=.8); ax.text(kN*eta*0.92,3e-12,r'Nyquist',rotation=90,color='g',fontsize=8,ha='right',va='center')
    ax.set_xlabel(r'$k_1\eta$'); ax.set_ylabel(r'$E_{11}$ (m$^3$/s$^2$)'); ax.legend(fontsize=6.5,loc='upper center'); ax.set_ylim(1e-13,1e-2)
    fs.save(fig,'ch29_more3_adc',params=dict(U=U,fs=fsamp,range='+-5u'))
    print('pi e/6 dB',10*np.log10(np.pi*np.e/6))
    # reverse water-filling rate for a Gaussian process with this spectrum (spectrum flat below k=1/L, truncated at Nyquist)
    L=up**3/eps; f=np.linspace(1,fsamp/2,3000); k=2*np.pi*f/U; G=np.array([E11(max(v,1/L)) for v in k])*2*np.pi/U; S=G/2  # two-sided PSD (m^2/s^2 per Hz)
    for b in (8,10,12):
        th=(2*5*up/2**b)**2/12/fsamp; D=2*np.trapezoid(np.minimum(S,th),f); Rbits=2*np.trapezoid(np.maximum(0,0.5*np.log2(S/th)),f); print('b',b,'theta',th,'rate bits/s',Rbits,'quantiser b*fs',b*fsamp,'frac f active',np.mean(S>th))
