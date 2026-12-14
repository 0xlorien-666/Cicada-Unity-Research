"""(1) Cross-check every detected drop cap against the transcription: on its page, the runes that open a paragraph
or heading block (first rune of the page text, and first rune after a heading/paragraph break). (2) How surprising is
'index sum = phi(prime sum)' and 'one-based index sum = 409 = 0x409 = 1033'? Monte Carlo with 25 runes drawn
(a) uniformly, (b) from the actual first-rune distribution of LP sentences/paragraphs."""
import json, re, sys, numpy as np, sympy, collections
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import LAT, GP, idx, A, sections
caps=json.load(open("redcaps.json"))
txt={}
for d in sections():
    for p in d["pages"]:
        key=(d["_name"],p.get("image") or p.get("filename") or f"{p['number']}.jpg"); txt[key]=p["text"]
bad=0
for c in caps:
    t=txt.get((c["section"],c["img"]),"")
    starts=[]
    for m in re.finditer(r"(^|[&§$%\n<>.\d]\s*)(["+A+"])",t):
        starts.append(m.group(2))
    ok=LAT[c["rune"]] in [LAT[A.index(s)] for s in starts]
    if not ok: bad+=1
    print(f"{c['img'][:24]:24s} cap {LAT[c['rune']]:3s} {'OK' if ok else '??'}  (block-opening runes on this page: {''.join(LAT[A.index(s)]+' ' for s in dict.fromkeys(starts))[:60]})")
print("caps not found among block-opening runes:",bad)
idxs=np.array([c["rune"] for c in caps]); S=int(GP[idxs].sum()); I=int(idxs.sum())
print(f"\nobserved: n={len(idxs)} prime sum {S} (= {sympy.factorint(S)}), phi={sympy.totient(S)}, index sum {I}, one-based {I+len(idxs)}, hex('{I+len(idxs)}')={int(str(I+len(idxs)),16)}")
rng=np.random.default_rng(0); N=200000
for name,probs in (("uniform runes",np.ones(29)/29),):
    X=rng.choice(29,(N,len(idxs)),p=probs); s=GP[X].sum(1); ii=X.sum(1)
    phis=np.array([0]+[int(sympy.totient(v)) for v in range(1,int(s.max())+1)])
    a=(ii==phis[s]); b=(ii+len(idxs)==409)
    def hexprime(v):
        try: return sympy.isprime(int(str(v),16))
        except: return False
    print(f"{name}: P(index sum = phi(prime sum)) = {a.mean():.5f} | P(one-based sum = 409) = {b.mean():.5f} | P(both) = {(a&b).mean():.6f}")
