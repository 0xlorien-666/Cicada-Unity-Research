"""Re-run key families through the reroll+interrupt decoder (decode2), because the reroll rule - which matches
the doubled-rune statistics - blinds the earlier decoders (control: old -4.64 vs new -2.86 on the same text).
Families:
  A) the 913 earlier streams (linear/5-themed/primes/totients/fib/constants/number-theory functions)
  B) phi(prime) and prime mod 29 streams starting at ANY prime index 0..1499 (continuing p56's method)
  C) hash-derived streams: p56 SHA-512-looking hash (bytes, nibbles, base-29 digits), and hash chains
     (sha512/sha256/sha1/md5, iterated) seeded with that hash and with Cicada keywords.
Units: 9 unsolved sections (first 600 runes) for A+B+C; every page for A+C.
Controls: p56 and Welcome scored with the same decoder."""
import sys,io,contextlib,hashlib,time; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    from streams import all_streams
    from arith_streams import ST as AST
import sympy
from viterbi2 import decode2
L=700
fam={}
for k,v in all_streams().items(): fam[k]=np.array(v[:L])
for k,v in AST.items(): fam["AR "+k]=np.resize(v,L) if len(v)<L else v[:L]
fam["DIVINITY"]=np.resize([23,10,1,10,9,10,16,26],L)
H="36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4"
hb=bytes.fromhex(H)
def b29(b):
    x=int.from_bytes(b,"big"); d=[]
    while x: d.append(x%29); x//=29
    return d[::-1]
hashf={"sha512":hashlib.sha512,"sha256":hashlib.sha256,"sha1":hashlib.sha1,"md5":hashlib.md5}
HS={"p56hash bytes%29":[b%29 for b in hb],"p56hash nibbles":[int(ch,16) for ch in H],"p56hash base29":b29(hb)}
seeds={"p56hash":hb,**{w:w.encode() for w in ["DIVINITY","CIRCUMFERENCE","3301","INSTAR","EMERGENCE","PARABLE","LIBER PRIMUS","LIBERPRIMUS","CICADA","WELCOME","PILGRIM","KOAN","AN END","divinity","circumference","instar","emergence","parable","1033","1595277641","PRIMUS","INSTAR EMERGENCE"]}}
for sn,seed in seeds.items():
    for hn,hf in hashf.items():
        for enc in ("bytes","hex"):
            x=seed; outb=[]; outd=[]
            while len(outb)<L:
                x=hf(x).digest() if enc=="bytes" else hf(x).hexdigest().encode()
                raw=hf(x if False else x).digest() if False else (x if enc=="bytes" else bytes.fromhex(x.decode()))
                outb+= [b%29 for b in raw]; outd+=b29(raw)
            HS[f"chain {hn}({sn}) {enc} bytes%29"]=outb[:L]; HS[f"chain {hn}({sn}) {enc} base29"]=outd[:L]
for k,v in HS.items(): fam["H "+k]=np.resize(np.array(v)%29,L)
pr=np.array(list(sympy.primerange(2,200000)))
famB={}
for s0 in range(0,1500):
    famB[f"phi(prime) start#{s0}"]=(pr[s0:s0+L]-1)%29
    famB[f"prime start#{s0}"]=pr[s0:s0+L]%29
nA=list(fam); KA=np.array([fam[k] for k in nA]); nB=list(famB); KB=np.array([famB[k] for k in nB])
print("families: A+C",len(nA)," B",len(nB))
def best(c,K,names,top=1):
    c=c[:600]; out=[]
    for sign in (1,-1):
        for inv in (False,True):
            sc=decode2(c,K,sign,inv)
            for i in np.argsort(-sc)[:top]: out.append((float(sc[i]),names[i],sign,inv))
    return sorted(out,reverse=True)
SECS=all_sections(); t0=time.time()
for nm in ("016_an_end","001_welcome"):
    s=[x for x in SECS if x["name"]==nm][0]; print("CONTROL",nm,best(s["c"],KA,nA)[0])
res=[]
for s in SECS:
    if s["solved"]: continue
    a=best(s["c"],KA,nA)[0]; b=best(s["c"],KB,nB)[0]; res.append((max(a,b),s["name"]))
    print(f"{s['name'][:22]:22s} A+C best {a[0]:.3f} {a[1][:40]} | B best {b[0]:.3f} {b[1]}  [{time.time()-t0:.0f}s]")
pg=[]
for s in SECS:
    if s["solved"]: continue
    for i,c in enumerate(s["pages"]):
        if len(c)>=60: r=best(c,KA,nA)[0]; pg.append((r[0],f"{s['name']} p{i}",r[1],len(c)))
pg.sort(reverse=True); print("PAGES top 5:"); [print("  %.3f"%x[0],x[1:]) for x in pg[:5]]
