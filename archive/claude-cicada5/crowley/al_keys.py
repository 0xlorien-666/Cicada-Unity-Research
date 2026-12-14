"""Liber AL as a key, started at natural points (book start, every chapter and every verse start = 221 offsets),
as single layer and stacked with phi(primes)/primes (+/-), through the interrupt + re-roll decoder.
(Single-layer English running keys are already excluded statistically; the stacked forms are not.)
Also the AL II:76 letter/number string and AL I:46 numbers as short keys (for completeness; periods < 40 are
already excluded). Units: 9 unsolved sections (first 400 runes) and page 7."""
import re,sys,time; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5/deep'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
from common import *
import sympy
from gp import _eng_to_idx
from viterbi2 import decode2
from lp import lp2_pages
exec(open('al_gematria.py').read().split("T={")[0])   # reuse verse parser -> verses
L=420; starts=[]; stream=[]
for v in verses:
    starts.append(len(stream)); stream+= [x for w in re.findall(r"[A-Za-z]+",v[2]) for x in _eng_to_idx(w)]
stream=np.array(stream+[0]*L); pr=np.array(list(sympy.primerange(2,100000)))[:L]
T={"":0*pr,"+phi":(pr-1),"-phi":-(pr-1),"+prime":pr,"-prime":-pr}
fam={}
for si,o in enumerate(starts):
    for tn,t in T.items(): fam[f"AL verse#{si}{tn}"]=(stream[o:o+L]+t)%29
s76="4 6 3 8 A B K 2 4 A L G M O R 3 Y X 24 89 R P S T O V A L".split()
v76=[int(x)%29 if x.isdigit() else _eng_to_idx(x)[0] for x in s76]
fam["AL II:76"]=np.resize(v76,L); fam["AL I:46 61,8,80,418"]=np.resize(np.array([61,8,80,418])%29,L)
names=list(fam); K=np.array([fam[k] for k in names]); print("keys",len(K),"AL runes",len(stream)-L,flush=True)
def best(c):
    c=c[:400]; out=[]
    for sign in (1,-1):
        for inv in (False,True):
            sc=decode2(c,K,sign,inv); i=int(sc.argmax()); out.append((float(sc[i]),names[i],sign,inv))
    return max(out)
# control: LoD plaintext + AL(verse 40) + phi, with interrupts at plaintext F
p=[s for s in all_sections() if s["name"].startswith("004")][0]["p"][:400]; key=fam["AL verse#40+phi"]; c=p.copy(); j=0
for i,x in enumerate(p):
    if x==0: continue
    c[i]=(x-key[j])%29; j+=1
print("CONTROL (English + AL verse 40 + phi, with interrupts):",best(c),flush=True)
print("page 7:",best(lp2_pages()[7]["runes"]),flush=True); t0=time.time()
for s in all_sections():
    if not s["solved"]: b=best(s["c"]); print(f"{s['name'][:22]:22s} {b[0]:.3f} {b[1:]} [{time.time()-t0:.0f}s]",flush=True)
