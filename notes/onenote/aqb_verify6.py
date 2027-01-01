import re
doc="""CREDIT AGREEMENT
1. Definitions
1.1 "Change of Control" means any person acquires more than 50% of the voting shares of the Borrower.
1.2 "Material Adverse Effect" means an effect that materially impairs the ability of the Borrower to pay.
7. Events of Default
7.1 An Event of Default occurs if a Change of Control occurs without the Lender's consent, and the default is not cured within 30 days.
7.2 An Event of Default occurs if a Material Adverse Effect occurs.
"""
def clauses(t):
    sec=None;out=[]
    for ln in t.splitlines()[1:]:
        m=re.match(r"(\d+)\.\s+(.*)",ln)
        if m: sec=m.group(0);continue
        m=re.match(r"(\d+\.\d+)\s",ln)
        if m: out.append((sec,m.group(1),ln))
    return out
defs={m.group(1):ln for ln in doc.splitlines() for m in [re.match(r'\d\.\d+ "([^"]+)"',ln)] if m}
def chunks(t,title="CREDIT AGREEMENT"):
    res=[]
    for sec,num,ln in clauses(t):
        used=[v for k,v in defs.items() if k in ln and not ln.startswith(v[:6])]
        res.append(f"[{title} > {sec} > clause {num}]\n"+ln+("".join("\nDEFINITION: "+u for u in used)))
    return res
for c in chunks(doc): print(c,"\n---")
