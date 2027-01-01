import re
F=r'C:\Users\tvivek\it_tsf\chapters\ch09_problems_ii.tex'
def _blk(t,tag):
    a=t.index('\\begin{qa}['+tag+']'); e=t.index('\\end{qa}',a); return a,e
def edit(fn):
    t=open(F,encoding='utf8').read(); t=fn(t); open(F,'w',encoding='utf8').write(t)
def intro(t,tag,text):
    a,e=_blk(t,tag); nl=t.index('\n',a)+1; return t[:nl]+text.strip('\n')+'\n\n'+t[nl:]
def outro(t,tag,text):
    a,e=_blk(t,tag); return t[:e].rstrip('\n')+'\n\n'+text.strip('\n')+'\n'+t[e:]
def rep(t,old,new,count=1):
    assert t.count(old)==count,(t.count(old),old[:60]); return t.replace(old,new)
