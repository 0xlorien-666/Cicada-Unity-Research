"""Key families re-expressed mod 28, through decode28, on the low-F art groups (Spirals, Cuneiform, Hollow)
- whole group (first 450 runes) and each page - and, as a comparison, on the other groups' first 450 runes.
Families: all linear a*i+b mod 28; primes / phi(primes) from start index 0..999; prime gaps; Fibonacci/Lucas;
digits of pi, e, sqrt5, golden ratio in base 28; squares, triangular, pentagonal; 2,540 words + Cicada words
in the 28-rune alphabet (F dropped from words); DIVINITY/CIRCUMFERENCE; cuneiform base-60 values mod 28."""
import sys,string,itertools,time; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/up/tools/cicada_tools-main')
from common import *
import sympy, mpmath
from gp import _eng_to_idx
from wordfreq import top_n_list
import secrets as CT
from decode28 import decode28
L=480; fam={}
for a in range(28):
    for b in range(28): fam[f"lin {a}i+{b}"]=(a*np.arange(L)+b)%28
pr=np.array(list(sympy.primerange(2,200000)))
for s0 in range(1000): fam[f"prime#{s0}"]=pr[s0:s0+L]%28; fam[f"phi(prime)#{s0}"]=(pr[s0:s0+L]-1)%28
fam["prime gaps"]=np.diff(pr)[:L]%28
def fib(a,b):
    o=[]
    for _ in range(L): o.append(a%28); a,b=b,a+b
    return np.array(o)
fam["fib"]=fib(0,1); fam["lucas"]=fib(2,1); fam["fib F5"]=fib(5,8)
n=np.arange(1,L+1); fam["squares"]=n*n%28; fam["triangular"]=(n*(n+1)//2)%28; fam["pentagonal"]=(n*(3*n-1)//2)%28
mpmath.mp.dps=900
for nm,x in [("pi",mpmath.pi),("e",mpmath.e),("sqrt5",mpmath.sqrt(5)),("golden",(1+mpmath.sqrt(5))/2)]:
    v=x-mpmath.floor(x); d=[]
    for _ in range(L): v*=28; q=int(mpmath.floor(v)); d.append(q); v-=q
    fam[f"{nm} base28"]=np.array(d)
THEME="DIVINITY CIRCUMFERENCE INSTAR EMERGENCE PARABLE PILGRIM PRIMUS CICADA KOAN WISDOM SACRED TOTIENT PRIMES MOBIUS HERMES POIMANDRES ADEPT ENLIGHTENMENT SHADOWS CONSUMPTION PRESERVATION ADHERENCE SPIRAL SPIRALS CUNEIFORM HOLLOW BRANCHES ROOTS MAYFLY WING TREE CROSS".split()
for w in list(dict.fromkeys(THEME+[w.upper() for w in top_n_list("en",6000) if w.isalpha() and 4<=len(w)<=13][:2500])):
    r=[x-1 for x in _eng_to_idx(w) if x!=0]
    if r: fam["word "+w]=np.resize(np.array(r),L)
for base in (60,59):
    lower=string.ascii_lowercase[:-2]
    if base==59: lower=''.join(c for c in lower if c!='f')
    for order in itertools.permutations([string.digits,string.ascii_uppercase,lower]):
        dig=''.join(order)
        try: vals=np.array([dig.index(a)*base+dig.index(b) for a,b in CT.CUNEIFORM_STREAM])
        except ValueError: continue
        fam[f"cuneiform b{base} {'<'.join(o[0] for o in order)}"]=np.resize(vals%28,L)
names=list(fam); K=np.array([fam[k] for k in names]); print("mod-28 keys:",len(names),flush=True)
def best(c,lim=450):
    c=c[:lim]; out=[]
    for sign in (1,-1):
        sc=decode28(c,K,sign); i=int(sc.argmax()); out.append((float(sc[i]),names[i],sign))
    return max(out)
if __name__=="__main__":
    t0=time.time()
    for s in all_sections():
        if s["solved"]: continue
        b=best(s["c"]); print(f"{s['name'][:22]:22s} best {b[0]:.3f} {b[1:]} [{time.time()-t0:.0f}s]",flush=True)
    for s in all_sections():
        if s["name"][:3] in ("008","013","015"):
            for i,pg in enumerate(s["pages"]):
                if len(pg)>=60: b=best(pg); print(f"  page {s['name'][:12]} p{i} n={len(pg)} best {b[0]:.3f} {b[1:]}",flush=True)
