import numpy as np
from scipy.integrate import quad
rho=1000;g=9.81
A=np.pi*0.1**2/4;print('Q1397',rho*A*10*0.5,rho*10*0.5,rho*A*2**2)
print('Q1398 hammer',1000*1200*2,'jet',rho*np.pi*0.05**2/4*144)
mdot=50;print('rocket',mdot*2500,(60e3-101e3)*0.5,mdot*2500+(60e3-101e3)*0.5)
b=lambda n:quad(lambda x:(1-x)**(2*n)*x,0,1)[0]*2/ (2*quad(lambda x:(1-x)**n*x,0,1)[0])**2
print('beta 1/7',b(1/7))
nu=1.5e-5;U=10;th=0.664*np.sqrt(nu*1/U);print('theta',th,1.2*U**2*th,1.328/np.sqrt(U/nu)*0.5*1.2*U**2)
print('Q1404',50000/(rho*g),100/2/g)
D=0.1;L=100;f=0.02;u=2;K=5;hf=f*L/D*u**2/2/g;hm=K*u**2/2/g;hp=20+hf+hm;Q=u*np.pi*D**2/4;print('Q1409',hf,hm,hp,Q,rho*g*Q*hp)
A1=np.pi*0.1**2/4;A2=np.pi*0.05**2/4;Q=0.02;u1=Q/A1;u2=Q/A2;p1=.5*rho*(u2**2-u1**2);md=rho*Q
print('Q1415',u1,u2,p1,md*(u2-u1),p1*A1,md*(u2-u1)-p1*A1)
A=np.pi*0.04**2/4;print('Q1396',rho*A*(20-5)**2)
m=rho*np.pi*0.05**2/4*12;print('Q1414',m,m*12*(1-np.cos(np.pi/3)),m*12*np.sin(np.pi/3))
