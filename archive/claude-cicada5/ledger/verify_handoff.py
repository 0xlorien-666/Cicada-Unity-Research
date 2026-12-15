"""Independent recheck of handoff sections 3,4,5 numbers (own loader, own arithmetic)."""
from lp import *; import sympy
P=lp2_pages()
print("LP2 pages:",len(P),"page 50 runes:",len(P[50]["runes"]))
secs={}
for n in range(56): secs.setdefault(P[n]["section"],[]).append(n)
tot=0;totF=0
for s,ns in secs.items():
    r=np.concatenate([P[n]["runes"] for n in ns]); tot+=len(r); totF+=(r==0).sum()
    print(f"{s:28s} pages {ns[0]}-{ns[-1]} runes {len(r):5d} GPsum {GP[r].sum():6d} F {int((r==0).sum())}")
print("unsolved total runes",tot,"F",totF)
p13=P[13]["runes"]
for nm,(a,b) in {"A":(18,38),"B":(39,45),"C":(46,68),"A+B+C":(18,68)}.items():
    s=p13[a-1:b]; print(f"p13 {nm} pos {a}-{b} n={len(s)} GPsum={GP[s].sum()} idxsum={s.sum()}")
print("B GP values",GP[p13[38:45]].tolist(), "F positions in A..C (1-based on page):",[i+1 for i in range(17,68) if p13[i]==0])
print("1595277641 =",sympy.factorint(1595277641))
p57=P[57]; print("p57 text:",repr(p57["text"][:400]))
