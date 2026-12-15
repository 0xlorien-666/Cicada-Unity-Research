"""Page 56's red heading 'AN END' falls out of phi(2),phi(3),... directly. Try the same on page 54's red heading
(9 runes AMNGDIATHXIM): every family/start/direction from hollow_totient.py (45k keys), both signs, with and
without Atbash; keep decrypts that split entirely into common English words (<= 3 words, top-5000 vocabulary +
Cicada heading words). Control: page 56 heading must give AN END."""
import sys,re,io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    exec(open('hollow_totient.py').read().split("t0=time.time()")[0])
sys.path.insert(0,'/home/claude/cicada5'); from gp import _eng_to_idx
from wordfreq import top_n_list
V={}
for w in top_n_list("en",5000)+"a an end koan warning wisdom instruction parable divinity hollow instar emergence pilgrim within circumference sacred primes totient self".split():
    if w.isalpha(): V.setdefault(tuple(_eng_to_idx(w)),w)
maxw=max(len(k) for k in V)
def seg(x,depth=3):
    if not x: return []
    if depth==0: return None
    for L in range(min(maxw,len(x)),0,-1):
        if tuple(x[:L]) in V:
            r=seg(x[L:],depth-1)
            if r is not None: return [V[tuple(x[:L])]]+r
    return None
import re as _re
from lp import idx
for pg in (56,54):
    h=idx(_re.search(r"<([^>]*)>",P[pg]["text"]).group(1)); hits=[]
    for i,k in enumerate(K):
        kk=k[:len(h)]
        for sign in (1,-1):
            for inv in (False,True):
                c=(28-h) if inv else h; p=(c+sign*kk)%29; s=seg(list(p))
                if s and len(s)<=3: hits.append((names[i],sign,inv," ".join(s)))
    print(f"page {pg} heading {lat(h)}: {len(hits)} keys give all-word decrypts; first 15:"); [print("   ",x) for x in hits[:15]]
