import numpy as np
def fem1d(n, D=lambda x: 1.0, f=lambda x: 0*x, g=1.0, h=1.0):
    x = np.linspace(0, 1, n + 1); K = np.zeros((n + 1, n + 1)); F = np.zeros(n + 1)
    gp = np.array([-1, 1]) / np.sqrt(3); gw = np.array([1.0, 1.0])
    for e in range(n):
        xa, xb = x[e], x[e + 1]; he = xb - xa
        xq = 0.5 * (xa + xb) + 0.5 * he * gp
        dN = np.array([-1, 1]) / he
        for q in range(2):
            w = 0.5 * he * gw[q]; N = np.array([(xb - xq[q]) / he, (xq[q] - xa) / he])
            K[e:e + 2, e:e + 2] += w * D(xq[q]) * np.outer(dN, dN); F[e:e + 2] += w * N * f(xq[q])
    F[n] += -D(1.0) * h
    u = np.zeros(n + 1); u[0] = g
    F[1:] -= K[1:, 0] * g
    u[1:] = np.linalg.solve(K[1:, 1:], F[1:])
    return x, u
if __name__ == '__main__':
    x, u = fem1d(4); print(u, 1 - x)
    f = lambda x: x
    ex = lambda x: 1 - x - x ** 3 / 6 + 0*x  # u''=-x, u'(1)=-1 => u'=-x^2/2-1/2 -> u=1-x/2-x^3/6 ?
    # derive: u' = -x^2/2 + C, u'(1)=-1 => C=-1/2; u = 1 - x^3/6 - x/2
    ex = lambda x: 1 - x**3/6 - x/2
    for n in [2, 4, 8]:
        x, u = fem1d(n, f=f); print(n, np.abs(u - ex(x)).max())
    # variable D, check convergence to exact: D=1+x, f chosen so that u=cos(x)
    D = lambda x: 1 + x
    uex = lambda x: np.cos(x)
    fx = lambda x: -(-(1 + x) * np.cos(x) - np.sin(x)) if False else (1 + x) * np.cos(x) + np.sin(x)
    # (D u')' = -(1+x)cos x - sin x ; f = -(Du')' 
    g0 = 1.0; hh = -(-np.sin(1.0))  # -u'(1)=sin 1
    def run(n):
        import numpy as np
        xx = np.linspace(0, 1, n + 1)
        return fem1d(n, D=D, f=fx, g=1.0, h=np.sin(1.0) / D(1.0) * 1.0)
    for n in [4, 8, 16, 32]:
        # flux condition in code: F[n] += -D(1)*h  with -u'(1)=h  => h = sin(1)
        x, u = fem1d(n, D=D, f=fx, g=1.0, h=np.sin(1.0))
        xf = np.linspace(0, 1, 2001); uh = np.interp(xf, x, u)
        print(n, 'max nodal err', np.abs(u - uex(x)).max(), 'max err', np.abs(uh - uex(xf)).max())
