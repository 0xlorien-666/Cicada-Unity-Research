"""Where do the rare doubled runes occur? Split adjacent rune pairs by what separates them in the transcription:
nothing (inside a word), '-' (word break), '.'/other punctuation, line break, page break. A cipher rule that
avoids doubles would show WHERE it operates. Also: rate per section, and P(c_i == c_{i-2})."""
from common import *
import zipfile, json, collections
res=collections.defaultdict(lambda:[0,0]); per={}
for d in sections():
    unsolved=any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[]))
    if not unsolved: continue
    seq=[]  # (rune, separator-before)
    sep="page"
    for p in d["pages"]:
        sep="page"
        for ch in p["text"]:
            if ch in A: seq.append((A.index(ch),sep)); sep="none"
            elif ch=="-": sep="word" if sep=="none" else sep
            elif ch=="\n": sep="line" if sep in ("none","word") else sep
            elif ch in ".,;:!?&%$§/<>\"'()0123456789": sep="punct" if sep in ("none","word","line") else sep
    dd=0;nn=0
    for (a,_),(b,s) in zip(seq,seq[1:]):
        res[s][1]+=1; res[s][0]+= a==b; dd+=a==b; nn+=1
    r=np.array([x for x,_ in seq]); per[d["_name"]]=(dd/nn,(r[2:]==r[:-2]).mean(),len(r))
print("doubled-rune rate by what separates the pair (expected 1/29 = 0.0345 if no rule):")
for s,(a,n) in sorted(res.items(),key=lambda t:-t[1][1]):
    se=np.sqrt(a)/n if a else 1/n
    print(f"  {s:6s}: {a:4d}/{n:5d} = {a/n:.4f}")
print("per section: doubles rate, lag-2 coincidence, runes")
for k,v in per.items(): print(f"  {k[:22]:22s} {v[0]:.4f}  {v[1]:.4f}  {v[2]}")

# Which runes make up the doubles? If the avoidance rule is bypassed by unencrypted interrupts, doubles would be F-heavy.
cnt=collections.Counter(); tot=collections.Counter()
for d in sections():
    if not any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])): continue
    r=np.concatenate([idx(p["text"]) for p in d["pages"]])
    tot.update(r.tolist())
    for a,b in zip(r,r[1:]):
        if a==b: cnt[LAT[a]]+=1
N=sum(tot.values())
print("doubles by rune (count | expected share if doubles were spread like single-rune frequency):")
tdbl=sum(cnt.values())
for k,v in cnt.most_common(): print(f"  {k:3s} {v:3d} | expected {tdbl*tot[LAT.index(k)]/N:.1f}")
