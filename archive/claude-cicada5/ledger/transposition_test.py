"""Track A sanity: can RAW ciphertext sums on unsolved pages be plaintext checksums?
Only if the cipher preserves the rune multiset (transposition) on that span. Transposition preserves letter
frequencies, so the span would look like English in unigram statistics.
Test 1: IoC per unsolved page vs solved-plaintext pages. Test 2: unigram log-likelihood ratio English/uniform
for p13 A, B, C against all same-length windows of solved plaintext (English) and of unsolved ciphertext."""
from lp import *; import numpy as np
from collections import Counter
S=sections(); P=lp2_pages()
def decrypt(d,c):
    p=c.copy()
    for t in d.get("transformers",[]):
        if t["type"]=="AtbashTransformer": p=28-p
        elif t["type"]=="ShiftTransformer": p=(p+t["shift"])%29
        elif t["type"]=="VigenereTransformer":
            k=idx(t["key"]); ids=np.setdiff1d(np.arange(len(c)),t["interrupt_indices"]); p[ids]=(p[ids]-k[np.arange(len(ids))%len(k)])%29
        elif t["type"]=="TotientPrimeTransformer":
            import sympy; ids=np.setdiff1d(np.arange(len(c)),t["interrupt_indices"]); pr=list(sympy.primerange(2,10000))[:len(ids)]
            p[ids]=(p[ids]+(1 if t["add"] else -1)*np.array([(q-1)%29 for q in pr]))%29
        elif t["type"]=="UnsolvedTransformer": return None
    return p
plain=[]
for d in S:
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]) if d["pages"] else np.array([],int)
    p=decrypt(d,c)
    if p is not None and len(p): plain.append((d["_name"],p))
eng=np.concatenate([p for _,p in plain]); f=np.bincount(eng,minlength=29)+0.5; f=f/f.sum(); lr=np.log(f*29)
def ioc(v): c=np.bincount(v,minlength=29); n=len(v); return (c*(c-1)).sum()/(n*(n-1)/29)
print("solved plaintext sections:",[n for n,_ in plain],"runes",len(eng),"IoC %.3f"%ioc(eng))
iu=[ioc(P[n]["runes"]) for n in range(56) if len(P[n]["runes"])>50]
print("unsolved page IoC: min %.3f median %.3f max %.3f"%(min(iu),np.median(iu),max(iu)),"| p13 IoC %.3f"%ioc(P[13]["runes"]))
ip=[ioc(p[i:i+230]) for _,p in plain for i in range(0,len(p)-230,230)]
print("solved plaintext 230-rune blocks IoC: min %.3f median %.3f"%(min(ip),np.median(ip)))
p13=P[13]["runes"]; frags={"A":p13[17:38],"B":p13[38:45],"C":p13[45:68]}
U=np.concatenate([P[n]["runes"] for n in range(56)])
for k,v in frags.items():
    s=lr[v].sum(); n=len(v)
    E=np.array([lr[eng[i:i+n]].sum() for i in range(len(eng)-n)]); C=np.array([lr[U[i:i+n]].sum() for i in range(0,len(U)-n)])
    print(f"{k} n={n} English-likeness {s:+.2f} | percentile among English windows {100*(E<s).mean():.1f}% | among unsolved windows {100*(C<s).mean():.1f}%")
