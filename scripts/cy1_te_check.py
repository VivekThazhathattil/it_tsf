"""Gaussian transfer entropy TE_{x->y} is invariant to the amplitude (energy) of the driver x: linear VAR demo for CY#9."""
import numpy as np
rng=np.random.default_rng(1); N=200000
def te(x,y):
    Y=y[1:]; A=np.c_[y[:-1]]; B=np.c_[y[:-1],x[:-1]]
    r=lambda M: np.var(Y-M@np.linalg.lstsq(M,Y,rcond=None)[0])
    return 0.5*np.log(r(A)/r(B))
for amp in [1,0.1,0.01]:
    x=np.zeros(N); y=np.zeros(N); ex=rng.standard_normal(N); ey=rng.standard_normal(N)
    for t in range(N-1):
        x[t+1]=0.9*x[t]+amp*ex[t]            # driver, variance ~ amp^2/0.19
        y[t+1]=0.5*y[t]+(0.5/amp)*x[t]*0.3+0.3*ey[t]  # coupling scaled so that the x->y link is amp-independent
    print(f"amp={amp}: var(x)={x.var():.3g}, var(y)={y.var():.3g}, TE x->y={te(x,y):.4f} nat, TE y->x={te(y,x):.4f}")
# energetic but uncoupled driver (common-frequency not needed): TE = 0 although var(x) is largest
x=np.zeros(N); y=np.zeros(N); ex=rng.standard_normal(N); ey=rng.standard_normal(N)
for t in range(N-1):
    x[t+1]=0.9*x[t]+ex[t]; y[t+1]=0.5*y[t]+0.3*ey[t]
print(f"uncoupled: var(x)={x.var():.3g}, var(y)={y.var():.3g}, TE x->y={te(x,y):.4f}")
# weakly energetic but strongly coupled driver
x=np.zeros(N); y=np.zeros(N)
for t in range(N-1):
    x[t+1]=0.9*x[t]+0.05*ex[t]; y[t+1]=0.5*y[t]+3.0*x[t]+0.3*ey[t]
print(f"weak driver: var(x)={x.var():.3g}, var(y)={y.var():.3g}, TE x->y={te(x,y):.4f}")
