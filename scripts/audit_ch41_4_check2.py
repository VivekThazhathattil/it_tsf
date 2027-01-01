import numpy as np, math
from numpy.polynomial import legendre as Lg
def R(z,o): return sum(z**k/math.factorial(k) for k in range(o+1))
def maxc(ev,o):
    lo,hi=0,5
    for _ in range(50):
        m=(lo+hi)/2
        if np.all(abs(R(m*ev,o))<=1+1e-12): lo=m
        else: hi=m
    return lo
def mats(p):
    n=p+1;E=np.eye(n)
    M=np.diag([2/(2*i+1) for i in range(n)])
    Kd=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            # int_{-1}^{1} phi_i' phi_j
            c=Lg.legint(Lg.legmul(Lg.legder(E[i]),E[j]));Kd[i,j]=Lg.legval(1,c)-Lg.legval(-1,c)
    Pm=np.array([Lg.legval(-1,E[i]) for i in range(n)]);Pp=np.array([Lg.legval(1,E[i]) for i in range(n)])
    return M,Kd,Pm,Pp
for p in range(6):
    M,Kd,Pm,Pp=mats(p);evs=[]
    for th in np.linspace(0,2*np.pi,361):
        # M u' = int phi_i' u - phi_i(1)u^-(1) + phi_i(-1)u^-_{left}(1)   (c=1,h=2)
        B=Kd.T*0
        # int phi_i' u_j = Kd[i,j]?  Kd[i,j]=int phi_i' phi_j -> matrix acting on coefficients
        B=Kd-np.outer(Pp,Pp)+np.exp(-1j*th)*np.outer(Pm,Pp)
        evs.append(np.linalg.eigvals(np.linalg.solve(M,B)))
    ev=np.concatenate(evs)  # units c/(h/2) -> in units c/h multiply by 2... eigen with h=2: lambda*h/c = 2*ev... ev in c per unit length of reference, h=2
    ev=ev*2  # lambda*h/c
    print(p,"rho h/c=%.2f"%abs(ev).max(), "maxC=%.3f"%maxc(ev,max(p+1,1) if p>0 else 1) if p<4 else "")
# WENO linear upwind biased orders 1,3,5 with RK3
def sym(o,th):
    w=np.exp(-1j*th)
    if o==1: return -(1-w)
    if o==3: return -(1/6*(1/w)*(-1)*0 + 0) if False else -(( -1/6*w**2+ 1*w**0*0)) if False else -(1/6*(2/w+3-6*w+w**2)) if False else -( (1/(6))*(2*np.exp(1j*th)+3-6*w+w**2))
    if o==5: return -(1/60*(-3*np.exp(2j*th)+30*np.exp(1j*th)+20-60*w+15*w**2-2*w**3))
th=np.linspace(0,np.pi*2,2001)
for o in [1,3,5]:
    ev=sym(o,th);print("upwind",o,"maxC=%.3f"%maxc(ev,3))
