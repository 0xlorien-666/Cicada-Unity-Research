"""Which key-stream FAMILIES reproduce the LP2 doubled-rune signature (0.66% doubles, flat otherwise)?
Doubles occur iff dp_i + dk_i == 0 (mod 29), with dp = plaintext step, dk = key step. So the doubles rate of a
stream on English depends only on how its key STEPS line up with English letter steps.
Encrypt all solved LP plaintext (English, 2977 runes) with each stream (plain add, no interrupts) and measure:
doubles rate, and IoC of the ciphertext. Also measure across many random starting offsets."""
import sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
import io,contextlib,sympy
with contextlib.redirect_stdout(io.StringIO()):
    from streams import all_streams
    from arith_streams import ST as AST
P=np.concatenate([s["p"] for s in all_sections() if s["solved"]]); n=len(P)
dp=np.diff(P)%29; print("English plaintext: doubles %.4f | P(dp=v) top:"%(dp==0).mean(), sorted([(round((dp==v).mean(),3),v) for v in range(29)],reverse=True)[:5])
pr=np.array(list(sympy.primerange(2,400000)))
def rate(k):
    k=np.asarray(k)[:n]; c=(P[:len(k)]+k)%29; return (c[1:]==c[:-1]).mean()
rows=[]
LONG={"phi(prime) [p56 method]":(pr-1)%29,"primes":pr%29,"prime gaps":np.diff(pr)%29,"phi(prime)+5":(pr+4)%29}
for nm,k in LONG.items():
    rs=[rate(k[o:o+n]) for o in range(0,20000,500)]
    rows.append((np.mean(rs),np.std(rs),nm))
SS=all_streams()
lin=[rate(SS[k]) for k in SS if k.startswith("lin ")]
rows.append((np.mean(lin),np.std(lin),"all 841 linear a*i+b (mean)"))
for k,v in AST.items():
    if len(v)>=n: rows.append((rate(v),0,"AR "+k))
rng=np.random.default_rng(0)
rr=[rate(rng.integers(0,29,n)) for _ in range(200)]; rows.append((np.mean(rr),np.std(rr),"random key"))
# random key with 'no double' reroll rule applied with prob q
for q in (1.0,0.81):
    out=[]
    for _ in range(50):
        k=rng.integers(0,29,n*2); c=[];j=0;prev=-1
        for x in P:
            v=(x+k[j])%29; j+=1
            if v==prev and rng.random()<q: v=(x+k[j])%29; j+=1
            c.append(v); prev=v
        c=np.array(c); out.append((c[1:]==c[:-1]).mean())
    rows.append((np.mean(out),np.std(out),f"random key + reroll-if-double (applied w.p. {q})"))
print("\nTARGET (LP2 unsolved): 0.0066\n")
for m,s,nm in sorted(rows): print(f"  {m:.4f} ±{s:.4f}  {nm}")
