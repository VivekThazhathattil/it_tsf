import re
ones="zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen eighteen nineteen".split()
tens="_ _ twenty thirty forty fifty sixty seventy eighty ninety".split()
def n2w(n):
    if n<20:return ones[n]
    if n<100:return tens[n//10]+('' if n%10==0 else '-'+ones[n%10])
    if n<1000:return ones[n//100]+' hundred'+('' if n%100==0 else ' and '+n2w(n%100))
    return n2w(n//1000)+' thousand'+('' if n%1000==0 else ' '+n2w(n%1000))
def digits(s):return ' '.join(ones[int(c)] for c in s)
def norm(t):
    t=re.sub(r'\$(\d+)\.(\d\d)',lambda m:n2w(int(m[1]))+' dollars and '+n2w(int(m[2]))+' cents',t)
    t=re.sub(r'\b(\d{3})-(\d{4})\b',lambda m:digits(m[1])+', '+digits(m[2]),t)
    t=re.sub(r'\b(\d{1,2})/(\d{1,2})/(\d{4})\b',lambda m:'month %s day %s year %s'%(n2w(int(m[1])),n2w(int(m[2])),n2w(int(m[3]))),t)
    t=re.sub(r'\bDr\.',lambda m:'Doctor',t)
    t=re.sub(r'\b(\d+)\b',lambda m:n2w(int(m[1])),t)
    return t
for s in ['Call 555-0199 about $12.50 on 3/4/2025.','Dr. Lee lives at 221 Baker St.','The 1984 model costs 1984 dollars.']:print(norm(s))
