"""Liber AL III:73 'Paste the sheets from right to left and from top to bottom: then behold!' as a READING ORDER.
For each unsolved art group, arrange its pages as sheets pasted right-to-left (and, as a variant, left-to-right),
then read the composite row by row: line 1 of every sheet, line 2 of every sheet, ... (also each line mirrored).
Then run the key families through the interrupt + re-roll decoder on the re-ordered text (first 400 runes).
Positive control: Welcome's plaintext re-encrypted with DIVINITY *in pasted order* must be recovered."""
import sys,io,contextlib,time; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5/deep'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
from common import *
import sympy
from viterbi2 import decode2
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    from streams import all_streams
    from arith_streams import ST as AST
L=420; fam={k:np.array(v[:L]) for k,v in all_streams().items()}
for k,v in AST.items(): fam["AR "+k]=np.resize(v,L)
pr=np.array(list(sympy.primerange(2,100000)))
for s0 in range(300): fam[f"phi(prime)#{s0}"]=(pr[s0:s0+L]-1)%29; fam[f"prime#{s0}"]=pr[s0:s0+L]%29
fam["DIVINITY"]=np.resize([23,10,1,10,9,10,16,26],L)
names=list(fam); K=np.array([fam[k] for k in names])
def lines_of(d):
    return [[idx(l) for l in p["text"].split("\n") if len(idx(l))] for p in d["pages"]]
def pasted(pages,rtl=True,mirror=False):
    P=pages[::-1] if rtl else pages; out=[]
    for r in range(max(len(p) for p in P)):
        for p in P:
            if r<len(p): out.append(p[r][::-1] if mirror else p[r])
    return np.concatenate(out)
def best(c):
    c=c[:400]; out=[]
    for sign in (1,-1):
        for inv in (False,True):
            sc=decode2(c,K,sign,inv); i=int(sc.argmax()); out.append((float(sc[i]),names[i],sign,inv))
    return max(out)
D={d["_name"]:d for d in sections() if d["pages"]}
# control: Welcome plaintext laid out on its pages, encrypted in pasted order
from transposition_test import decrypt
w=D["001_welcome"]; pg=lines_of(w); c=np.concatenate([np.concatenate(p) for p in pg]); p=decrypt(w,c)
# rebuild plaintext pages with same shapes
k=0; ppages=[]
for page in pg:
    pp=[]
    for l in page: pp.append(p[k:k+len(l)]); k+=len(l)
    ppages.append(pp)
seq=pasted(ppages); key=np.resize([23,10,1,10,9,10,16,26],len(seq)); ctrl=(seq-key)%29   # sign: p = c + k
print("CONTROL pasted-order DIVINITY:",best(ctrl),flush=True)
t0=time.time()
for nm,d in D.items():
    if not any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])) or len(d["pages"])<2: continue
    pg=lines_of(d); res=[]
    for rtl in (True,False):
        for mir in (False,True): res.append((best(pasted(pg,rtl,mir)),rtl,mir))
    b=max(res); print(f"{nm[:22]:22s} best {b[0][0]:.3f} {b[0][1:]} rtl={b[1]} mirror={b[2]} [{time.time()-t0:.0f}s]",flush=True)
