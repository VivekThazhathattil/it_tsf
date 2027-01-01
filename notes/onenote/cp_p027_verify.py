import numpy as np
from scipy.integrate import solve_ivp, dblquad, tplquad, quad
a=1.3
U=lambda x,y,z:(2*x*y**2+2*x*z**2,x**2*y,x**2*z)
# P618 volume integral of div u = 2r^2, surface integral of u.n
vol=tplquad(lambda ph,th,r:2*r**2*r**2*np.sin(th),0,a,0,np.pi,0,2*np.pi)[0]
def un(th,ph):
    x,y,z=a*np.sin(th)*np.cos(ph),a*np.sin(th)*np.sin(ph),a*np.cos(th);u,v,w=U(x,y,z)
    return (x*u+y*v+z*w)/a*a**2*np.sin(th)
surf=dblquad(lambda ph,th:un(th,ph),0,np.pi,0,2*np.pi)[0]
print('P618',vol,surf,8*np.pi*a**5/5)
# P620 line integral
t=np.linspace(0,2*np.pi,200001);X=1+2*np.cos(t);Y=6+2*np.sin(t)
f=(3*X+Y)*(-2*np.sin(t))+(2*X-3*Y)*(2*np.cos(t));print('P620',np.trapz(f,t),4*np.pi)
A=np.pi*0.04**2;F=1000*A*25**2;print('P630',A,F,F/(20*A),0.5*1000*25**2,F/(20*A)/(0.5*1000*25**2))
R,g,Ao,h1,h2=0.5,9.81,1e-4,0.4,0.1
fn=lambda t,h:[-Ao*np.sqrt(2*g*h[0])/(np.pi*(2*R*h[0]-h[0]**2))]
ev=lambda t,h:h[0]-h2;ev.terminal=True
s=solve_ivp(fn,[0,1e5],[h1],events=ev,rtol=1e-11,atol=1e-13)
form=2*np.pi/(Ao*np.sqrt(2*g))*(2*R/3*(h1**1.5-h2**1.5)-0.2*(h1**2.5-h2**2.5))
print('P633',s.t_events[0][0],form)
# P624 residual rho_t + rho u_x by finite differences
w=2.0;rho=lambda t:2-np.cos(w*t);uf=lambda x,t:3-x*w*np.sin(w*t)/rho(t)
x0,t0,e=0.7,0.9,1e-6
print('P624',(rho(t0+e)-rho(t0-e))/(2*e)+rho(t0)*(uf(x0+e,t0)-uf(x0-e,t0))/(2*e))
# P628 identity on random tensor
e_=np.random.rand(3,3);e_=(e_+e_.T)/2;tr=np.trace(e_);d=e_-np.eye(3)*tr/3
print('P628',2*np.sum(e_*e_)-2/3*tr**2,2*np.sum(d*d))
