import numpy as np, networkx as nx, itertools, math
from scipy.optimize import minimize, linprog, linear_sum_assignment
# Braess
N=4000.
def cost_paths(f1,f2,f3=0.):
    # paths: SAT (S-A x/100, A-T 45), SBT (S-B 45, B-T x/100), SABT (S-A x/100, A-B 0, B-T x/100)
    xSA=f1+f3;xBT=f2+f3
    return xSA/100+45, 45+xBT/100, xSA/100+xBT/100
print('no shortcut eq cost',cost_paths(2000,2000)[:2])
c=cost_paths(0,0,N);print('shortcut eq: all use SABT cost',c, 'deviator cost on SAT', c[0] if False else (N/100+45))
# system optimum with shortcut
def total(f):
    f1,f2,f3=f;c1,c2,c3=cost_paths(*f);return f1*c1+f2*c2+f3*c3
r=minimize(total,[1000,1000,2000],constraints=[{'type':'eq','fun':lambda f:sum(f)-N}],bounds=[(0,N)]*3);print('system optimum with shortcut',r.x,r.fun/N)
# Pigou
xs=np.linspace(0,1,100001);tot=(1-xs)*1+xs*xs;print('Pigou eq cost 1, opt',tot.min(),'at',xs[tot.argmin()],'PoA',1/tot.min())
# Rayleigh monotonicity: resistance network adding edge
G=nx.Graph([(0,1),(1,3),(0,2),(2,3)]);Rr=lambda G,s,t:(lambda L:(lambda p:p[s,s]+p[t,t]-2*p[s,t])(np.linalg.pinv(L)))(nx.laplacian_matrix(G).toarray().astype(float))
print('R before',Rr(G,0,3));G.add_edge(1,2);print('R after bridging edge',Rr(G,0,3))
# JW connections model, n=5
from networkx.generators.atlas import graph_atlas_g
atlas=[g for g in graph_atlas_g() if len(g)==5]
def welfare(G,d,c):
    tot=0
    for u in G:
        dist=nx.single_source_shortest_path_length(G,u)
        tot+=sum(d**l for v,l in dist.items() if v!=u)-c*G.degree(u)
    return tot
def kind(g):
    degs=sorted(dict(g.degree()).values())
    if g.number_of_edges()==0:return 'empty'
    if g.number_of_edges()==10:return 'complete'
    if degs==[1,1,1,1,4]:return 'star'
    return 'other(m=%d,degs=%s)'%(g.number_of_edges(),degs)
n=5
for d in (0.5,0.8):
    th1=d-d*d;th2=d+(n-2)*d*d/2;print('delta',d,'thresholds',th1,th2)
    for c in (0.5*th1,0.99*th1,1.01*th1,0.5*(th1+th2),0.99*th2,1.01*th2):
        best=max(atlas,key=lambda g:welfare(g,d,c));print('  c=%.4f -> efficient: %s  W=%.4f'%(c,kind(best),welfare(best,d,c)))
# pairwise stability of star at delta=.5,c=.5 (n=5): leaf-leaf link benefit
d,c=0.5,0.5
star=nx.star_graph(4);u=lambda G,i:sum(d**l for v,l in nx.single_source_shortest_path_length(G,i).items() if v!=i)-c*G.degree(i)
s2=star.copy();s2.add_edge(1,2);print('star leaf utility',u(star,1),'after leaf-leaf link',u(s2,1),'; hub utility',u(star,0),'; hub cuts a spoke',u(star.subgraph([0,2,3,4]),0)+0)
