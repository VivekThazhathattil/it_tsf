import numpy as np, sympy as sp
from scipy.integrate import quad
g=1.4
# Q1444
print("water nozzle V2",2*(0.1/0.04)**2)
for M in [0.3,0.5]: print(M,"rho/rho0",(1+.2*M*M)**-2.5)
AA=lambda M:(1/M)*((2/(g+1))*(1+.2*M*M))**3
print("A/A*",AA(0.5),AA(2.0),AA(0.3))
# Q1445
rho=1000
A=np.pi/4*0.05**2; print("jet F",rho*A*20**2, "mdot",rho*A*20)
Q=0.02; A1=np.pi/4*.1**2; A2=np.pi/4*.04**2; V1=Q/A1; V2=Q/A2; md=rho*Q
p1=rho/2*(V2**2-V1**2); print("V1,V2,p1",V1,V2,p1, "p1A1",p1*A1,"md(V2-V1)",md*(V2-V1),"Fx on fluid",md*(V2-V1)-p1*A1)
# diffuser
A1=np.pi/4*.05**2;A2=np.pi/4*.1**2;V1=8;V2=V1*A1/A2;dp=rho/2*(V1**2-V2**2);md=rho*A1*V1
print("diff V2,dp",V2,dp,"md",md,"Fx fluid",md*(V2-V1)-0+0, "F_R=md(V2-V1)-p1A1+p2A2 with p1=0:",md*(V2-V1)+dp*A2)
# angle: jet on plate at 90 deg tested above. Q1446
cp=1005;R=287
T0=300;p0=300e3;p2=200e3;T2=T0*(p2/p0)**(R/cp);V=np.sqrt(2*cp*(T0-T2));a=np.sqrt(g*R*T2);print("T2",T2,"V2",V,"M",V/a)
T1=300;V1=200;T0=T1+V1**2/(2*cp);p01=100e3*(T0/T1)**(cp/R);print("T0",T0,"p0",p01,"M1",V1/np.sqrt(g*R*T1))
print("incomp", 100e3+0.5*1.177*V1**2, "rho",100e3/(R*300))
# Q1447
print("turbine",cp*200,2*cp*200)
# Q1449
A1=.01;A2=.005;A3=.005;V1=4;m1=rho*A1*V1;m2=15;V2=m2/(rho*A2);m3=m1-m2;V3=m3/(rho*A3)
p1,p2,p3=100e3,80e3,60e3
Fx=m2*V2-m1*V1-(p1*A1-p2*A2);Fy=m3*V3+p3*A3
print("m1,m2,m3,V2,V3",m1,m2,m3,V2,V3,"FR on fluid",Fx,Fy,"on pipe",-Fx,-Fy,np.hypot(Fx,Fy))
# Q1450
A=np.pi/4*.05**2;print("Qideal",A*np.sqrt(2*50e3/rho),"Qact",0.61*A*np.sqrt(2*50e3/rho))
print("hL",0.15*64/(2*9.81)); print("nozzle eta .95 V2",np.sqrt(.95)*256.0)
# Q1451
print("hammer",rho*1200*2)
# Q1452
for n in [None]: pass
Rr=1
f=lambda s:s  # laminar
lam_beta=quad(lambda r:(2*(1-r*r))**2*2*r,0,1)[0]; lam_alpha=quad(lambda r:(2*(1-r*r))**3*2*r,0,1)[0];print("lam",lam_beta,lam_alpha)
nn=7;u=lambda r:(1-r)**(1/nn);Vm=quad(lambda r:u(r)*2*r,0,1)[0]
print("turb beta",quad(lambda r:(u(r)/Vm)**2*2*r,0,1)[0],"alpha",quad(lambda r:(u(r)/Vm)**3*2*r,0,1)[0],"Vm",Vm)
Re=10*1/1.5e-5;ds=1.7208/np.sqrt(Re);print("Re",Re,"delta*",ds*1e3,"mm blockage",2*ds/0.05)
# Q1453
x,y=sp.symbols('x y');u1,u2=2*x*y,x**2;print(sp.diff(u2,x)-sp.diff(u1,y))
t,=sp.symbols('t',real=True)
print(sp.integrate((2*t*0)*1+0,(t,0,1)))
# path (0,0)->(x,0)->(x,y): int u1 dx at y=0 =0 ; int u2 dy at x= x^2 y
