import sympy as sp
t,x,r,y0=sp.symbols('t x r y0',positive=True); y=sp.Function('y')
# Q64
for f,sol in [(lambda u:u**2,1/(1/y0-t)),(lambda u:-u**3,1/sp.sqrt(2*t+1/y0**2))]:
    print(sp.simplify(sp.diff(sol,t)-f(sol)))
# Q68
C=sp.symbols('C',positive=True); s=((C-t)/2)**2; print(sp.simplify(sp.diff(s,t)+sp.sqrt(s)).subs(t,C/2))
# Q70/72
rr=sp.symbols('rr'); print(sp.solve(rr**2-3*rr+2,rr), sp.simplify(sp.Matrix([[sp.exp(x),sp.exp(2*x)],[sp.exp(x),2*sp.exp(2*x)]]).det()))
print(sp.dsolve(y(x).diff(x,2)-3*y(x).diff(x)+2*y(x)))
