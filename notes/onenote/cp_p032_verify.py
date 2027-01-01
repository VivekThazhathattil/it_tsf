import numpy as np, sympy as sp
from scipy.optimize import brentq
g=1.4; R=287.; cp=g*R/(g-1)
def thmax_f(M):
    th=lambda b: np.arctan(2/np.tan(b)*(M*M*np.sin(b)**2-1)/(M*M*(g+np.cos(2*b))+2))
    bs=np.linspace(np.arcsin(1/M)+1e-6,np.pi/2,20001); t=th(bs); i=t.argmax(); return t[i],bs[i]
def thbeta(M,th,weak=True):
    f=lambda b: np.arctan(2/np.tan(b)*(M*M*np.sin(b)**2-1)/(M*M*(g+np.cos(2*b))+2))-th
    t,bm=thmax_f(M)
    return brentq(f,np.arcsin(1/M)+1e-9,bm) if weak else brentq(f,bm,np.pi/2-1e-9)
def ns(M):
    p=(2*g*M*M-(g-1))/(g+1); r=(g+1)*M*M/((g-1)*M*M+2); M2=np.sqrt(((g-1)*M*M+2)/(2*g*M*M-(g-1))); return p,r,M2
def nu(M): return np.sqrt((g+1)/(g-1))*np.arctan(np.sqrt((g-1)/(g+1)*(M*M-1)))-np.arctan(np.sqrt(M*M-1))
def Mnu(v): return brentq(lambda M: nu(M)-v,1.0000001,50)
def p0r(M): return (1+(g-1)/2*M*M)**(g/(g-1))
print('P702')
rho=1.2; us=np.sqrt(0.1/rho); QH=200/(rho*1005); print(us,QH, -us**3*300/(0.4*9.81*QH))
print('P703', np.sqrt(np.pi)/2, np.trapz(np.exp(-np.linspace(0,8,80001)**2),np.linspace(0,8,80001)))
print('P706')
m,G=sp.symbols('m gamma',positive=True); M2=1+m
e=sp.log((2*G*M2-(G-1))/(G+1)*(((G-1)*M2+2)/((G+1)*M2))**G)
print(sp.simplify(sp.series(e,m,0,4).removeO().coeff(m,3)), 2*G*(G-1)/(3*(G+1)**2))
print(sp.series(e,m,0,3))
print('P707', np.sqrt(2*1005*300), np.sqrt(2*g/(g-1))*np.sqrt(g*R*300))
print('P708')
u1,T1,p1,u2,p2=250,300.,200e3,300,150e3
T01=T1+u1**2/(2*1005); T2=T01-u2**2/(2*1005)
M1=u1/np.sqrt(g*R*T1); Mb=u2/np.sqrt(g*R*T2)
p01=p1*p0r(M1); p02=p2*p0r(Mb); print(T01,T2,M1,Mb,p01,p02,p01-p02, R*np.log(p01/p02))
# with cp=1004.5 and 1005 check
print('P709')
p1=101.325e3;T1=288.15; pr=700/101.325; M1=np.sqrt(((g+1)*pr+(g-1))/(2*g)); c1=np.sqrt(g*R*T1)
p,r,_=ns(M1); print(pr,M1,M1*c1, M1*c1*(1-1/r), r, T1*pr/r)
print('P710')
for M in [1.5,2,3,5,10,100,1e4]: print(M,np.degrees(thmax_f(M)[0]))
print('M for 40deg', brentq(lambda M: thmax_f(M)[0]-np.radians(40),2,20))
print('M for 30deg', brentq(lambda M: thmax_f(M)[0]-np.radians(30),1.5,20))
print('P711')
M=2;th=np.radians(20);b=thbeta(M,th);Mn1=M*np.sin(b);p,r,Mn2=ns(Mn1);M2=Mn2/np.sin(b-th)
print(np.degrees(b),Mn1,p,r,M2,p0r(M2)/p0r(M)*p/ (p0r(Mn1)/p0r(Mn1)) )
T2r=p/r; print('T2/T1',T2r)
# total pressure ratio
p02p01=((g+1)*Mn1**2/((g-1)*Mn1**2+2))**(g/(g-1))*((g+1)/(2*g*Mn1**2-(g-1)))**(1/(g-1)); print('p02/p01',p02p01)
d=(g+1)*M**2*th/(4*(M**2-1)); bw=np.arcsin(1/M)+d; print('weak lin beta',np.degrees(bw), np.degrees(np.arcsin(1/M)))
print('nu',np.degrees(nu(2)),np.degrees(nu(2))-20, Mnu(nu(2)-th))
Mw=Mnu(nu(2)-th); print('Mw',Mw,'p2/p1 isentropic',p0r(M)/p0r(Mw))
# linear pressure
print('lin p2/p1', 1+g*M**2*th/np.sqrt(M**2-1))
# weak-shock beta via p jump: M1 sin b chosen s.t. p2/p1 isentropic? skip
print('P712')
a=np.radians(10);M=2;p1=101325;b=thbeta(M,a);Mn1=M*np.sin(b);pp,_,_=ns(Mn1);
Mp=Mnu(nu(2)+a);pe=p0r(M)/p0r(Mp);print(np.degrees(b),pp,Mp,pe)
q=0.5*g*p1*M*M;dp=(pp-pe)*p1;L=dp*3*np.cos(a);D=dp*3*np.sin(a);print(q,dp,L,D,L/(q*3),D/(q*3),'Ack',4*a/np.sqrt(3),4*a*a/np.sqrt(3),'Lack',4*a/np.sqrt(3)*q*3,4*a*a/np.sqrt(3)*q*3)
print('P714')
for M in [0.5,2.0,0.3,3.0]:
    F=(1-M*M)/(g*M*M)+(g+1)/(2*g)*np.log((g+1)*M*M/(2+(g-1)*M*M))
    T0r=(g+1)*M*M*(2+(g-1)*M*M)/(1+g*M*M)**2
    print(M,F,1/T0r-1, 'q/cpT0',1/T0r-1)
# check Fanno by integration
from scipy.integrate import solve_ivp
def fan(M0):
    f=lambda x,M: g*M**3*(1+(g-1)/2*M*M)/(2*(1-M*M))   # d M/d(4fx/D)... with 4f/D->1: dM/dx
    ev=lambda x,M: M[0]-(1-1e-6) if M0<1 else M[0]-(1+1e-6)
    ev.terminal=True
    s=solve_ivp(lambda x,M:[g*M[0]**3*(1+(g-1)/2*M[0]**2)/(2*(1-M[0]**2))],[0,5],[M0],events=ev,rtol=1e-10,atol=1e-12)
    return s.t[-1]
print('fanno int',fan(0.5),fan(2.0))
print('P715')
x=np.linspace(0,1,200001);yp=np.pi*np.cos(np.pi*x);print(np.trapz(yp,x),np.trapz(yp**2,x)*2/np.sqrt(3),np.pi**2/np.sqrt(3))
print('M2 normal shock for 700kPa done')
