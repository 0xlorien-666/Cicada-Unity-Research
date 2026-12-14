"""Word breaks in LP2 are real English breaks (word-length test). English puts very skewed letters in some
slots (1-rune words are A or I; words end in E/S/D/T...). Under a key that is uniform and independent of word
structure, every slot of the CIPHERTEXT is uniform. Any non-uniform slot means the key interacts with words
(e.g. key restarting at each word, key = function of word position). Chi-square per slot, per art group and pooled.
Positive control: LP1 Welcome (Vigenere, key independent of words) -> uniform; LP1 Atbash -> skewed."""
import sys,re; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
from scipy.stats import chisquare
def slots(d):
    txt="".join(p["text"] for p in d["pages"]); W=[idx(w) for w in re.split("[^"+A+"]+",txt) if len(idx(w))]
    S={"1-rune word":[w[0] for w in W if len(w)==1],"word first rune":[w[0] for w in W if len(w)>1],
       "word last rune":[w[-1] for w in W if len(w)>1],"2-rune word, 1st":[w[0] for w in W if len(w)==2],"2-rune word, 2nd":[w[1] for w in W if len(w)==2],
       "word 2nd rune":[w[1] for w in W if len(w)>2]}
    return {k:np.array(v) for k,v in S.items()}
def report(name,S):
    out=[]
    for k,v in S.items():
        if len(v)<30: continue
        h=np.bincount(v,minlength=29); out.append(f"{k}: n={len(v)} p={chisquare(h).pvalue:.3g}")
    print(f"{name:22s} | "+" | ".join(out))
D={d["_name"]:d for d in sections() if d["pages"]}
report("CTRL welcome (Vig)",slots(D["001_welcome"])); report("CTRL warning (Atbash)",slots(D["000_a_warning"])); report("CTRL koan2 (Vig)",slots(D["005_a_koan"]))
pool={}
for nm,d in D.items():
    if any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])):
        S=slots(d); report(nm,S)
        for k,v in S.items(): pool.setdefault(k,[]).append(v)
P={k:np.concatenate(v) for k,v in pool.items()}; report("ALL LP2 POOLED",P)
v=P["1-rune word"]; h=np.bincount(v,minlength=29); print("LP2 1-rune words, most common runes:",[(LAT[i],h[i]) for i in np.argsort(-h)[:6]],"expected each %.1f"%(len(v)/29))
