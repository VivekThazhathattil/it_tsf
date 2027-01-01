import numpy as np
from scipy.integrate import solve_bvp, quad
from scipy.optimize import brentq, fsolve
from scipy.special import kv, gamma
def jh(al,Re,guess=None):
    R=al*Re
    f=lambda x,y:np.vstack([y[1],y[2],-2*R*y[0]*y[1]-4*al**2*y[1]])
    bc=lambda a,b:np.array([a[0]-1,a[1],b[0]])
    x=np.linspace(0,1,201)
    y=guess if guess is not None else np.vstack([1-x**2,-2*x,-2+0*x])
    return solve_bvp(f,bc,x,y,tol=1e-7,max_nodes=100000)
al=np.radians(15)
def cont(al,Res):
    g=None;out={}
    for Re in Res:
        s=jh(al,Re,g);assert s.success;g=s.sol(np.linspace(0,1,201))if False else None
        out[Re]=s;g=np.vstack([s.sol(s.x)]) ;g=None
    return out
# continuation from Re=0
def run(al,Res):
    out={};prev=None
    for Re in Res:
        if prev is None: s=jh(al,Re)
        else:
            x=prev.x;y=prev.y
            R=al*Re
            f=lambda x,y:np.vstack([y[1],y[2],-2*R*y[0]*y[1]-4*al**2*y[1]])
            bc=lambda a,b:np.array([a[0]-1,a[1],b[0]])
            s=solve_bvp(f,bc,x,y,tol=1e-7,max_nodes=100000)
        assert s.success,(Re,s.message);out[Re]=s;prev=s
    return out
up=run(al,[0,10,20,30,35,38,38.5,40,60])
dn=run(al,[0,-10,-30,-60,-100,-150,-200])
print("alpha=15deg wall shear F'(1) and F''(1) (inflection test):")
for Re,s in {**dn,**up}.items(): print(Re,round(s.sol(1)[1],4),round(s.sol(1)[2],4),"Fmin",round(s.sol(np.linspace(0,1,2001))[0].min(),4),"F''max",round(s.sol(np.linspace(0,1,2001))[2].max(),4))
# stokes
eta=np.linspace(0,1,11);FS=(np.cos(2*al*eta)-np.cos(2*al))/(1-np.cos(2*al));print("Stokes F'(1)",-2*al*np.sin(2*al)/(1-np.cos(2*al)),"num",up[0].sol(1)[1],"max dev from 1-eta^2",np.abs(FS-(1-eta**2)).max())
# separation Re_c via quadrature D=0
def Rc(al):
    def g(R):
        C=R/3+2*al**2;P=lambda F:2*F*(C-R*F**2/3-2*al**2*F)
        return quad(lambda t:2*t/np.sqrt(P(1-t*t)),0,1,limit=200)[0]-1
    return brentq(g,1,30)
for a in [1,5,10,15,30]:
    ar=np.radians(a);R=Rc(ar);print("alpha",a,"R_c=alpha Re_c",round(R,3),"Re_c",round(R/ar,2))
print("alpha->0 R_c",1.5*(0.5*gamma(.25)*gamma(.5)/gamma(.75))**2)
# first integral check: Re=-100, D=F'(1)^2/2
s=dn[-100];R=al*(-100);D=s.sol(1)[1]**2/2;C=R/3+2*al**2-D
P=lambda F:2*(C*F+D-R*F**3/3-2*al**2*F**2)
print("quadrature residual (should be 0):",quad(lambda t:2*t/np.sqrt(P(1-t*t)),0,1,limit=400)[0]-1)
# small alpha limit
for a,Re in [(0.01,100),(0.01,1000),(0.01,3000)]:
    s=jh(a,Re);x=np.linspace(0,1,101);print("alpha",a,"Re",Re,"alphaRe",a*Re,"max|F-(1-eta^2)|",np.abs(s.sol(x)[0]-(1-x**2)).max())
# FD convergence, Re=0 exact and Re=-50 reference
def fd(N,R,al):
    h=1/N
    def res(z):
        F=z[:N+1];C=z[N+1];r=np.empty(N+2)
        Fe=np.concatenate([[F[1]],F,[0]])
        for i in range(N): r[i]=(Fe[i]-2*Fe[i+1]+Fe[i+2])/h**2+R*F[i]**2+4*al**2*F[i]-C
        r[N]=F[0]-1;r[N+1]=F[N];return r
    z0=np.concatenate([1-np.linspace(0,1,N+1)**2,[0]]);z=fsolve(res,z0,xtol=1e-13);return z[:N+1]
ref=run(al,[0,-10,-30,-50])[-50]
for R,name in [(0,'Re=0 exact'),(al*-50,'Re=-50 ref')]:
    errs=[]
    for N in [10,20,40,80]:
        F=fd(N,R,al);x=np.linspace(0,1,N+1)
        ex=(np.cos(2*al*x)-np.cos(2*al))/(1-np.cos(2*al)) if R==0 else ref.sol(x)[0]
        errs.append(np.abs(F-ex).max())
    print(name,errs,"ratios",[errs[i]/errs[i+1] for i in range(3)])
# stokes flux/pressure check
A=1/(np.sin(2*al)-2*al*np.cos(2*al));print("flux check",quad(lambda t:A*(np.cos(2*t)-np.cos(2*al)),-al,al)[0])
# Hiemenz
f=lambda x,y:np.vstack([y[1],y[2],-y[0]*y[2]-1+y[1]**2]);bc=lambda a,b:np.array([a[0],a[1],b[1]-1])
x=np.linspace(0,8,400);s=solve_bvp(f,bc,x,np.vstack([x-1+np.exp(-x),1-np.exp(-x),np.exp(-x)]),tol=1e-9)
print("Hiemenz f''(0)",s.sol(0)[2],"eta99",brentq(lambda e:s.sol(e)[1]-0.99,0.5,6))
# Ekman
Om=7.292e-5;f45=2*Om*np.sin(np.pi/4);f30=2*Om*0.5
print("f45",f45,"f30",f30,"M",0.1/(1025*f45),"inertial period h",2*np.pi/f45/3600,"beta45",2*Om*np.cos(np.pi/4)/6.371e6)
nu=0.05;d=np.sqrt(2*nu/f45);T=0.1/1025
B=T*d/(nu*(1+1j))
from scipy.integrate import quad as q
z=np.linspace(-12*d,0,200001);V=B*np.exp((1+1j)*z/d)  # decays for z->-inf
print("M complex",np.trapezoid(V,z),"expected -iT/f",-1j*T/f45,"delta",d,"surface V",V[-1])
# bottom
print("bottom transport", q(lambda zz:np.exp(-zz)*np.sin(zz),0,60)[0],q(lambda zz:-np.exp(-zz)*np.cos(zz),0,60)[0])
# pumping
tau0=0.1;L=3e6;curl=tau0*np.pi/L;print("curl",curl,"w",curl/(1025*f30),"m/yr",curl/(1025*f30)*3.156e7)
# K=kappa u* z
kap=0.4;us=0.3;ff=1e-4
for z0 in [0.01,0.1,1.0]:
    a=1j*ff/(kap*us);W=lambda z:kv(0,2*np.sqrt(a*z))
    h=1e-6*z0;dW=(W(z0+h)-W(z0-h))/(2*h);print("z0",z0,"turning angle deg",np.degrees(np.angle(dW/W(z0)*(-1))) ,"raw",np.degrees(np.angle(dW/(-W(z0)))))
print("deltaE examples: air nu=1.5e-5",np.sqrt(2*1.5e-5/1e-4),"K=5",np.sqrt(2*5/1e-4),"ocean K=.05",np.sqrt(2*.05/1e-4),"blasius",5*np.sqrt(1.5e-5*1/5))
print("neutral 0.4u*/f",0.4*0.3/1e-4,"U/f",5/1e-4)
