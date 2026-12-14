"""Key-free test of how the key STEPS inside short words. For a 2-rune word, c2-c1 = (p2-p1) + (k2-k1).
English 2-letter words have very skewed p2-p1 (THE, OF, TO...), so if the key step k2-k1 is constant or
low-variety (progressive/Trithemius, slowly varying, small-step generators), c2-c1 is skewed too.
A uniform c2-c1 means key steps are essentially random. Same for consecutive runes inside longer words.
Controls: LP1 Welcome (Vigenere period 8), Koan 2 (period 13), p56 (totient stream), plaintext."""
import sys,re,io,contextlib,numpy as np
sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
with contextlib.redirect_stdout(io.StringIO()): from common import *
from scipy.stats import chisquare
def words(d): 
    txt="".join(p["text"] for p in d["pages"]); return [idx(w) for w in re.split("[^"+A+"]+",txt) if len(idx(w))]
def stats(W,label):
    d2=[(w[1]-w[0])%29 for w in W if len(w)==2]; din=[(w[i+1]-w[i])%29 for w in W if len(w)>=3 for i in range(len(w)-1)]
    def iocp(v):
        h=np.bincount(v,minlength=29); n=len(v); return (h*(h-1)).sum()/(n*(n-1)/29), chisquare(h).pvalue
    a=iocp(np.array(d2)); b=iocp(np.array(din))
    print(f"{label:28s} 2-rune words n={len(d2):4d}: step IoC {a[0]:.3f} p={a[1]:.2g} | within longer words n={len(din):5d}: IoC {b[0]:.3f} p={b[1]:.2g}")
D={d["_name"]:d for d in sections() if d["pages"]}
for nm in ("001_welcome","005_a_koan","016_an_end","004_the_loss_of_divinity"): stats(words(D[nm]),nm+(" (plain)" if nm.startswith("004") else ""))
LP2=[w for d in sections() if any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])) for w in words(d)]
stats(LP2,"LP2 unsolved (all)")

# Excluding step 0 (removed by the no-repeat rule): are the other 28 step values uniform?
din=np.array([(w[i+1]-w[i])%29 for w in LP2 for i in range(len(w)-1)]); nz=din[din!=0]
h=np.bincount(nz,minlength=29)[1:]; print("LP2 within-word steps 1..28 (no-repeat removed): chi2 p=%.3f ; step 0 share %.4f"%(chisquare(h).pvalue,(din==0).mean()))
# what a prime/totient-type stream would leave: simulate phi(prime) key on LP1 English words
import sympy
pr=np.array(list(sympy.primerange(2,200000))); k=(pr-1)%29
E=[w for d in sections() if d["pages"] for w in [] ]
plainW=[]
for nm in ("004_the_loss_of_divinity","002_some_wisdom","006_an_instruction","017_parable"):
    plainW+=words(D[nm])
flat=np.concatenate(plainW); c=(flat-k[1000:1000+len(flat)])%29; pos=0; Wc=[]
for w in plainW: Wc.append(c[pos:pos+len(w)]); pos+=len(w)
stats(Wc,"SIM: English + phi(prime) key")
