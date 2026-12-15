"""Are LP2 word breaks ('-') real English word breaks? Compare word-length distributions (in runes) of
LP2 ciphertext with LP1 English plaintext, and with random breaks (geometric, same mean). Also sentence length in words."""
import sys,re; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
from common import *
from scipy.stats import chi2_contingency
def wl(dsel):
    out=[]
    for d in sections():
        if not d["pages"] or not dsel(d): continue
        txt="".join(p["text"] for p in d["pages"]); out+=[len(idx(w)) for w in re.split("[^"+A+"]+",txt) if len(idx(w))]
    return np.array(out)
U=wl(lambda d:any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])))
E=wl(lambda d:not any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])))
bins=list(range(1,11))+[99]
def hist(v): return np.array([((v>=a)&(v<b)).sum() for a,b in zip(bins[:-1],bins[1:])])
hu,he=hist(U),hist(E)
print("length: "+" ".join(f"{b:>5d}" for b in bins[:-1])+"  (last bin = 10+)")
print("LP2   : "+" ".join(f"{x/hu.sum():5.3f}" for x in hu),"mean %.2f n=%d"%(U.mean(),len(U)))
print("LP1 En: "+" ".join(f"{x/he.sum():5.3f}" for x in he),"mean %.2f n=%d"%(E.mean(),len(E)))
g=np.random.default_rng(0).geometric(1/U.mean(),len(U)); hg=hist(g)
print("random: "+" ".join(f"{x/hg.sum():5.3f}" for x in hg))
print("chi2 LP2 vs LP1-English p=%.3f ; LP2 vs random breaks p=%.2e"%(chi2_contingency([hu,he])[1],chi2_contingency([hu,hg])[1]))
