import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp
# Q2000: power-law integrals and log-law+wake profile
for n in (5,7,9):
    ds=quad(lambda e:1-e**(1/n),0,1)[0]; th=quad(lambda e:e**(1/n)*(1-e**(1/n)),0,1)[0]
    print('n',n,ds,1/(n+1),th,n/((n+1)*(n+2)),ds/th)
k=0.41;B=5.0
def yp_of_up(u): # Spalding
    ku=k*u; return u+np.exp(-k*B)*(np.exp(ku)-1-ku-ku**2/2-ku**3/6)
def prof(dp,Pi=0.55):
    Up=np.log(dp)/k+B+2*Pi/k
    def up(yp,eta):
        u=brentq(lambda u:yp_of_up(u)-yp,0,60)
        return u+Pi/k*(2*np.sin(np.pi*eta/2)**2 - 0) # wake added, W(1)=2
    f=lambda eta:min(up(eta*dp,eta)/Up,1.0) if eta>1e-9 else 0
    ds=quad(lambda e:1-f(e),0,1,limit=200)[0]; th=quad(lambda e:f(e)*(1-f(e)),0,1,limit=200)[0]
    return Up,2/Up**2,ds,th,ds/th
for dp in (500,1000,5000):
    Up,cf,ds,th,H=prof(dp); print('dplus',dp,'U+',Up,'cf',cf,'d*/d',ds,'th/d',th,'H',H, 'Re_theta',th*dp*Up)
# Q2007: Cf(Re_theta) from 1/7 + Blasius
print('coef',0.045*(7/72)**0.25)
def run(H,a=0.5,Re=1e6,N=1):  # Ue=U0(1-a x/L); theta in units L; Re=U0 L/nu
    def rhs(x,t):
        Ue=1-a*x; dUe=-a
        Ret=Re*Ue*t[0]; cf=0.0251*Ret**-0.25
        return [cf/2-(2+H)*t[0]/Ue*dUe]
    s=solve_ivp(rhs,[1e-4,0.8],[1e-5],rtol=1e-8,dense_output=True); return s
for H in (1.286,1.5,2.0):
    s=run(H);print('H',H,'theta(0.8L)/L',s.y[0,-1],'Re_theta',1e6*(1-.5*.8)*s.y[0,-1])
# Q2013 ks from f
f=0.03;ksD=3.7*10**(-1/(2*np.sqrt(f)));print('ks/D',ksD,'ks mm',ksD*100, 'ks+',ksD*0.1*10*np.sqrt(f/8)/1e-6)
# Q2015
for ks in (10,30,70,100,300):print('dU+',ks,np.log(ks)/k+5-8.5)
y=np.linspace(5,30,200); 
for d in (0.0,0.3,0.5):
    U=np.log((y-d*1)/1)/k+8.5; p=np.polyfit(np.log(y),U,1); print('d',d,'slope',p[0],'kappa_app',1/p[0])
Ubs=20.;print('Cf ratio',(Ubs/(Ubs-7.7))**2)
# Q2016
fb=lambda Re:0.3164*Re**-0.25
def prandtl(Re): return brentq(lambda f:1/np.sqrt(f)-(2*np.log10(Re*np.sqrt(f))-0.8),1e-4,0.2)
for Re in (4e3,1e4,1e5,1e6,1e7,1e8):print(Re,fb(Re),prandtl(Re),fb(Re)/prandtl(Re)-1)
c=0.3164/8*(49/60)**2*(49/30)**-0.25;print('coef tau',c, 6.667**(8/7),(1/np.sqrt(0.0225))**(8/7),1/np.sqrt(c))
# Q2017 Colebrook
def cole(Re,e):return brentq(lambda f:1/np.sqrt(f)+2*np.log10(e/3.7+2.51/(Re*np.sqrt(f))),1e-4,0.2)
for Re in (1e4,1e5,1e6,1e7):print('cole',Re,cole(Re,2e-3), 'rough',1/(2*np.log10(3.7/2e-3))**2)
print('ks+ from dU 8',np.exp(k*(8+3.5)), np.exp(k*(8+3.5))*1e-6/0.5*1e3,'mm')
