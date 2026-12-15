"""Track C/A: is 'clauses sum to primes' a Cicada habit (as in the Parable, whose 3 sentence sums multiply
to the 761.mp3 ID3 number)? For every solved section, split text into units (sentences on '.', lines, pages),
compute GP sums of PLAINTEXT and of CIPHERTEXT, count primes. Null: shuffle runes within the section 2000x
(unit lengths fixed) -> distribution of prime counts. Also the same on unsolved LP2 ciphertext (sentences)."""
from lp import *; import numpy as np, sympy
from transposition_test import decrypt
rng=np.random.default_rng(29)
S=sections(); PR=np.zeros(200000,bool); PR[list(sympy.primerange(2,200000))]=True
def units(d,mode):
    seg=[];cur=0;lab=[]
    for pi,p in enumerate(d["pages"]):
        for ch in p["text"]:
            if ch in A: lab.append(cur)
            elif (mode=="sentence" and ch in ".") or (mode=="line" and ch=="\n"): cur+=1
        if mode in ("line","page"): cur+=1
    return np.array(lab)
def test(c_or_p, lab, reps=2000):
    sums=np.bincount(lab,weights=GP[c_or_p]).astype(int); ok=np.bincount(lab)>=5
    obs=PR[sums[ok]].sum(); n=ok.sum()
    null=[]
    for _ in range(reps):
        s=np.bincount(lab,weights=GP[rng.permutation(c_or_p)]).astype(int); null.append(PR[s[ok]].sum())
    null=np.array(null); return obs,n,null.mean(),(null>=obs).mean()
print(f"{'section':26s} {'unit':8s} {'kind':6s} primes/units  null-mean  p(null>=obs)")
agg={}
for d in S:
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]) if d["pages"] else np.array([],int)
    if not len(c): continue
    p=decrypt(d,c); solved=p is not None
    for mode in ("sentence","line"):
        lab=units(d,mode)
        for kind,v in (("plain",p),("cipher",c)) if solved else (("cipher",c),):
            o,n,m,pv=test(v,lab,500 if not solved else 2000)
            agg.setdefault((solved,mode,kind),[0,0,0.0]); a=agg[(solved,mode,kind)]; a[0]+=o;a[1]+=n;a[2]+=m
            if solved or mode=="sentence": print(f"{d['_name'][:26]:26s} {mode:8s} {kind:6s} {o:3d}/{n:<4d}      {m:6.2f}     {pv:.3f}")
print("\nAGGREGATE (solved?,unit,kind): observed primes / units / null expected")
for k,v in agg.items(): print(k, v[0],"/",v[1]," expected %.1f"%v[2])
