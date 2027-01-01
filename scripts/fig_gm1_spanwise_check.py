"""gm1 (GM2): symbolic check of the spanwise-Fourier form of the convective term and of the k=0 mean-mode forcing."""
import sympy as sp
x, y, E = sp.symbols('x y E'); K = range(-2, 3)
F = {c: {k: sp.Function(f'{c}{k+2}')(x, y) for k in K} for c in 'uvw'}
fld = {c: sum(F[c][k]*E**k for k in K) for c in 'uvw'}           # E = exp(i z)
dz = lambda g: sp.I*E*sp.diff(g, E)
ok = True
for comp in 'uvw':
    g = fld[comp]; N = sp.expand(fld['u']*sp.diff(g, x)+fld['v']*sp.diff(g, y)+fld['w']*dz(g))
    for m in K:
        direct = N.coeff(E, m)
        conv = sum(F['u'][p]*sp.diff(F[comp][m-p], x)+F['v'][p]*sp.diff(F[comp][m-p], y)+sp.I*(m-p)*F['w'][p]*F[comp][m-p] for p in K if (m-p) in K)
        d = sp.simplify(sp.expand(direct-conv)); ok &= (d == 0)
print('convective term = convolution form for all components, modes |m|<=2:', ok)
# k=0 mode with reality u_{-p}=conj(u_p): forcing of mean flow = -d_j <u_i' u_j'>_z  (check for u-equation, modes p=+-1)
up, vp, wp = [sp.Function(n)(x, y) for n in ('up', 'vp', 'wp')]; cu, cv, cw = [sp.Function(n)(x, y) for n in ('cu', 'cv', 'cw')]  # cu = conj(up)
N0 = (up*sp.diff(cu, x)+vp*sp.diff(cu, y)-sp.I*wp*cu)+(cu*sp.diff(up, x)+cv*sp.diff(up, y)+sp.I*cw*up)   # p=+1 and p=-1 terms
# divergence-free: d_x up + d_y vp + i p wp =0 -> d_x cu + d_y cv - i cw = 0 ; then N0 = d_x(up cu*2?) check against flux form
flux = sp.diff(up*cu+cu*up, x)+sp.diff(vp*cu+cv*up, y)
sub = {sp.diff(up, x): -sp.diff(vp, y)-sp.I*wp, sp.diff(cu, x): -sp.diff(cv, y)+sp.I*cw}
print('N0 - flux (after imposing continuity, should be 0):', sp.simplify(sp.expand((N0-flux).subs(sub))))
