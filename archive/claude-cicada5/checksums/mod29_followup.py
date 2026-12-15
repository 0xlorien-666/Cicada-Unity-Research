"""Follow-up: LP2 ciphertext sentence GP-sums divisible by 29 (13 vs 6 expected, p=0.008, uncorrected).
(1) Same test on LP1: plaintext and ciphertext sentences. (2) LP2 rune-INDEX sums divisible by 29.
(3) Which LP2 sentences, and are they spread or clustered by section?"""
import sys,re,io,contextlib,numpy as np
sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
with contextlib.redirect_stdout(io.StringIO()):
    from common import *; from prime_habit import units
rng=np.random.default_rng(1)
def test(v,lab,label):
    ok=np.bincount(lab)>=5; s=np.bincount(lab,weights=GP[v]).astype(int)[ok]; si=np.bincount(lab,weights=v).astype(int)[ok]
    o=(s%29==0).sum(); oi=(si%29==0).sum(); nf=np.where(v!=0)[0]; null=[];nulli=[]
    for _ in range(2000):
        w=v.copy(); w[nf]=v[rng.permutation(nf)]
        null.append((np.bincount(lab,weights=GP[w]).astype(int)[ok]%29==0).sum()); nulli.append((np.bincount(lab,weights=w).astype(int)[ok]%29==0).sum())
    print(f"{label:34s} sentences {ok.sum():3d} | GP-sum %29==0: {o:2d} (null {np.mean(null):4.1f}, p={(np.array(null)>=o).mean():.3f}) | index-sum %29==0: {oi:2d} (null {np.mean(nulli):4.1f}, p={(np.array(nulli)>=oi).mean():.3f})")
LP1p=[];LP1c=[];L1=[];off=0
for d in sections():
    if not d["pages"]: continue
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]); p=decrypt(d,c)
    if p is None or d["_name"].startswith(("016","017")): continue
    lab=units(d,"sentence")+off; off=lab.max()+1; LP1p.append(p); LP1c.append(c); L1.append(lab)
test(np.concatenate(LP1p),np.concatenate(L1),"LP1 plaintext")
test(np.concatenate(LP1c),np.concatenate(L1),"LP1 ciphertext")
C=[];L=[];names=[];off=0
for d in sections():
    if any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])):
        c=np.concatenate([idx(p["text"]) for p in d["pages"]]); lab=units(d,"sentence")+off; off=lab.max()+1; C.append(c); L.append(lab); names+=[d["_name"]]*len(c)
C=np.concatenate(C); L=np.concatenate(L); test(C,L,"LP2 ciphertext")
s=np.bincount(L,weights=GP[C]).astype(int); n=np.bincount(L)
first={}
for i,(lab,nm) in enumerate(zip(L,names)): first.setdefault(lab,nm)
print("LP2 sentences with GP sum divisible by 29:",[(first[k][4:12],int(s[k]),int(n[k])) for k in range(len(s)) if n[k]>=5 and s[k]%29==0])
