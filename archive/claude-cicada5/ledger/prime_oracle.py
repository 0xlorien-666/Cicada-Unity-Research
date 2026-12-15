"""Use 'plaintext sentences sum to primes' as a language-free ORACLE for key search.
Control: rank of the true key among all keys of its family on solved encrypted LP1 sections.
Search: every unsolved LP2 section x (812 affine maps + 890 streams x 4 modes). Report the best keys, their
prime-sentence counts, the family's distribution, and the English quadgram score of the same decrypt."""
import sys; sys.path.insert(0,'/home/claude/cicada5')
from lp import *; import numpy as np
from transposition_test import decrypt
from prime_habit import units, PR
from streams import all_streams
from fast import qs
S=sections(); ST=all_streams(); SN=list(ST); SK=np.array([ST[n] for n in SN])
AFF=[(a,b) for a in range(1,29) for b in range(29)]
def count(P,lab):  # P: candidates x n
    ok=np.bincount(lab)>=5; out=[]
    for row in P:
        s=np.bincount(lab,weights=GP[row]).astype(int); out.append(PR[s[ok]].sum())
    return np.array(out),int(ok.sum())
def family(c):
    rows=[];names=[]
    for a,b in AFF: rows.append((a*c+b)%29); names.append(f"affine a={a} b={b}")
    k=SK[:,:len(c)] if len(c)<=SK.shape[1] else None
    if k is not None:
        for m,P in (("c-k",c-k),("c+k",c+k),("inv-k",28-c-k),("inv+k",28-c+k)):
            rows+=list(P%29); names+=[f"{n} {m}" for n in SN]
    return np.array(rows),names
print("=== CONTROLS (solved, encrypted) ===")
for d in S:
    if d["_name"] not in ("000_a_warning","003_a_koan","001_welcome","005_a_koan","016_an_end"): continue
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]); p=decrypt(d,c); lab=units(d,"sentence")
    rows,names=family(c); cnt,n=count(rows,lab); true,_=count(p[None,:],lab)
    print(f"{d['_name']:22s} sentences {n:3d} | true key primes {true[0]:2d} | family median {np.median(cnt):.0f} max {cnt.max()} | "
          f"true key beats {100*(cnt<true[0]).mean():.1f}% of {len(cnt)} family keys")
print("\n=== SEARCH (unsolved LP2 sections) ===")
ledger=[]
for d in S:
    if not any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])): continue
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]); lab=units(d,"sentence")
    rows,names=family(c); cnt,n=count(rows,lab)
    top=np.argsort(-cnt)[:3]; f,w=qs(rows[top])
    z=(cnt.max()-cnt.mean())/cnt.std()
    print(f"{d['_name']:22s} sentences {n:3d} | family mean {cnt.mean():.2f} sd {cnt.std():.2f} max {cnt.max()} (z={z:.1f}) | top: "+
          "; ".join(f"{names[i]} [{cnt[i]}] eng {w[j]:.2f}" for j,i in enumerate(top)))
    ledger.append((d["_name"],n,cnt.max(),z))
