import numpy as np, time, threading, os, math, sys
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
def cpu(n=3_000_000):
    s=0
    for i in range(n): s+=i*i
    return s
def npw(_): a=np.random.default_rng(0).standard_normal((1500,1500)); return float((a@a).sum())
def clock(f): t0=time.perf_counter(); f(); return time.perf_counter()-t0
class Val:
    def __init__(s,v,ch=(),op=''): s.v=float(v); s.g=0.; s.ch=ch; s.bw=lambda:None
    def __add__(s,o): o=o if isinstance(o,Val) else Val(o); r=Val(s.v+o.v,(s,o)); 
    def __add__(s,o):
        o=o if isinstance(o,Val) else Val(o); r=Val(s.v+o.v,(s,o))
        def bw(): s.g+=r.g; o.g+=r.g
        r.bw=bw; return r
    def __mul__(s,o):
        o=o if isinstance(o,Val) else Val(o); r=Val(s.v*o.v,(s,o))
        def bw(): s.g+=o.v*r.g; o.g+=s.v*r.g
        r.bw=bw; return r
    def tanh(s):
        t=math.tanh(s.v); r=Val(t,(s,))
        def bw(): s.g+=(1-t*t)*r.g
        r.bw=bw; return r
    def backward(s):
        order=[];seen=set()
        def topo(n):
            if id(n) in seen: return
            seen.add(id(n)); [topo(c) for c in n.ch]; order.append(n)
        topo(s); s.g=1.
        for n in reversed(order): n.bw()
if __name__=='__main__':
    print('serial 4 tasks',clock(lambda:[cpu() for _ in range(4)]))
    with ThreadPoolExecutor(4) as ex: print('threads',clock(lambda:list(ex.map(lambda _:cpu(),range(4)))))
    with ProcessPoolExecutor(4) as ex: ex.map(cpu,[10]*4); print('procs',clock(lambda:list(ex.map(cpu,[3_000_000]*4))))
    print('numpy serial 4',clock(lambda:[npw(0) for _ in range(4)]))
    with ThreadPoolExecutor(4) as ex: print('numpy threads',clock(lambda:list(ex.map(npw,range(4)))))
    x=Val(0.5); w=Val(-1.3); b=Val(0.2); y=(x*w+b).tanh()*(x*x+w); y.backward()
    f=lambda x,w,b: math.tanh(x*w+b)*(x*x+w); e=1e-6
    print('autograd',x.g,w.g,b.g); print('numeric',(f(.5+e,-1.3,.2)-f(.5-e,-1.3,.2))/2/e,(f(.5,-1.3+e,.2)-f(.5,-1.3-e,.2))/2/e,(f(.5,-1.3,.2+e)-f(.5,-1.3,.2-e))/2/e)
    print(os.cpu_count())
