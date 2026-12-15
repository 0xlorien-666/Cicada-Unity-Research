"""Arithmetic-function key streams (the 'Möbius' section name, Fourier/Gauss, partition, divisor functions).
Each stream k_n (mod 29), n from 1 (or 0); applied per SECTION and per PAGE (restart), with and without the
'skip F, don't advance key' rule, in 4 modes. Score: best 45-rune quadgram window (hit > -6.0).
Positive control: encrypt solved plaintext (Loss of Divinity) with mu(n) and with sigma(n) + F-skip, then search."""
from common import *
import sympy, math
from fast import qs
N=3200
def ramanujan_tau(M):
    # q*prod(1-q^n)^24 up to q^M
    a=np.zeros(M+1,dtype=object); a[0]=1
    for n in range(1,M+1):
        for _ in range(24):
            for k in range(M,n-1,-1): a[k]-=a[k-n]
    return [int(a[n-1]) for n in range(1,M+1)]
def streams():
    S={}; n=np.arange(1,N+1)
    S["mobius mu"]=[sympy.mobius(int(k)) for k in n]
    S["mertens M"]=list(np.cumsum(S["mobius mu"]))
    S["liouville"]=[(-1)**sympy.primeomega(int(k)) for k in n]; S["liouville sum"]=list(np.cumsum(S["liouville"]))
    S["sigma"]=[int(sympy.divisor_sigma(int(k))) for k in n]; S["tau(divisors)"]=[int(sympy.divisor_count(int(k))) for k in n]
    S["omega"]=[len(sympy.primefactors(int(k))) for k in n]; S["Omega"]=[int(sympy.primeomega(int(k))) for k in n]
    S["pi(n)"]=[int(sympy.primepi(int(k))) for k in n]; S["phi(n)"]=[int(sympy.totient(int(k))) for k in n]
    S["mangoldt base p"]=[ (list(sympy.factorint(int(k)))[0] if len(sympy.factorint(int(k)))==1 else 0) for k in n]
    S["legendre(n|29)"]=[ int(sympy.legendre_symbol(int(k)%29,29)) if k%29 else 0 for k in n]
    S["r2 sums of 2 squares"]=[sum(1 for a in range(-int(k**.5)-1,int(k**.5)+2) for b in (int(round(math.sqrt(max(k-a*a,0)))),) if b*b==k-a*a for sgn in ((1,) if b==0 else (1,-1))) for k in n]
    S["partitions p(n)"]=[int(sympy.npartitions(int(k))) for k in n[:800]]
    S["catalan"]=[int(sympy.catalan(int(k))) for k in n[:400]]
    S["bell"]=[int(sympy.bell(int(k))) for k in n[:300]]
    S["ramanujan tau"]=ramanujan_tau(300)
    S["collatz steps"]=[]
    for k in n:
        m=int(k); c=0
        while m!=1: m=m//2 if m%2==0 else 3*m+1; c+=1
        S["collatz steps"].append(c)
    S["digitsum10"]=[sum(map(int,str(k))) for k in n]; S["popcount"]=[bin(k).count("1") for k in n]
    S["sigma - n (aliquot)"]=[a-int(k) for a,k in zip(S["sigma"],n)]
    S["gauss sum sign idx"]=[ (k*k)%29 for k in n]           # quadratic phase
    return {k:np.array([int(v)%29 for v in vals]) for k,vals in S.items()}
ST=streams(); NAMES=list(ST)
def apply(c,k,skipF,mode):
    out=np.empty_like(c); j=0
    for i,x in enumerate(c):
        if skipF and x==0: out[i]=0; continue
        if j>=len(k): return None
        kk=k[j]; j+=1
        out[i]={"c-k":x-kk,"c+k":x+kk,"inv-k":28-x-kk,"inv+k":28-x+kk}[mode]%29
    return out
def search(units,label,thr=-6.0):
    hits=[];best=(-99,None)
    for uname,c in units:
        rows=[];meta=[]
        for nm in NAMES:
            for sk in (False,True):
                for m in ("c-k","c+k","inv-k","inv+k"):
                    for off in (0,1):
                        v=apply(c,ST[nm][off:],sk,m)
                        if v is not None and len(v)>=50: rows.append(v[:600]); meta.append((nm,sk,m,off))
        L=min(len(r) for r in rows); f,w=qs(np.array([r[:L] for r in rows]))
        i=int(w.argmax())
        if w[i]>best[0]: best=(float(w[i]),(uname,)+meta[i])
        hits+=[(uname,)+meta[j]+(float(w[j]),) for j in np.where(w>thr)[0]]
    print(f"{label}: units {len(units)} | best {best[0]:.2f} {best[1]} | hits {len(hits)}")
    return hits
SECS=all_sections()
lod=[s for s in SECS if s["name"].startswith("004")][0]["p"]
for nm in ("mobius mu","sigma"):
    syn=lod.copy(); j=0
    for i,x in enumerate(lod):
        if x==0: continue
        syn[i]=(x+ST[nm][j])%29; j+=1
    search([("synthetic LoD+"+nm,syn)],f"POSITIVE CONTROL ({nm}, F-skip)")
U=[]
for s in SECS:
    if s["solved"]: continue
    U.append((s["name"],s["c"]))
    U+= [(f"{s['name']} page{i}",pg) for i,pg in enumerate(s["pages"]) if len(pg)>=50]
H=search(U,"UNSOLVED sections + pages")
for h in sorted(H,key=lambda h:-h[-1])[:10]: print("  ",h)
