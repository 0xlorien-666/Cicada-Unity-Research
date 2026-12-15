"""Are the printed number squares CHECKSUMS of text? For each square entry, find solved-plaintext units with that
Gematria Primus sum: single words, consecutive word runs (up to 6 words), sentences, lines. Compare the number of
entries matched with what random numbers of the same size range match (look-elsewhere control)."""
import sys,re,io,contextlib,numpy as np
sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
with contextlib.redirect_stdout(io.StringIO()): from common import *
from transposition_test import decrypt
SQ={"Some Wisdom 1033-square":[272,138,341,131,151,366,199,130,320,18,226,245,91,245,226,18,320,130,199,366,151,131,341,138,272],
    "An Instruction 3301-square":[434,1311,312,278,966,204,812,934,280,1071,626,620,809,620,626,1071,280,934,812,204,966,278,312,1311,434],
    "LP2 p15 4x4":[3258,3222,3152,3038,3278,3299,3298,2838,3288,3294,3296,2472,4516,1206,708,1820]}
words=[]   # (section, word index, runes, gp)
for d in sections():
    if not d["pages"]: continue
    txt="".join(p["text"] for p in d["pages"]); W=[idx(w) for w in re.split("[^"+A+"]+",txt) if len(idx(w))]
    c=np.concatenate(W); p=decrypt(d,c)
    if p is None: continue
    pos=np.cumsum([0]+[len(w) for w in W])
    for i in range(len(W)): words.append((d["_name"],i,p[pos[i]:pos[i+1]]))
gp=np.array([int(GP[w].sum()) for _,_,w in words]); sec=[s for s,_,_ in words]
def unit_sums(maxrun=6):
    S=collections.defaultdict(list)
    for i in range(len(words)):
        t=0
        for r in range(maxrun):
            j=i+r
            if j>=len(words) or sec[j]!=sec[i]: break
            t+=gp[j]; S[t].append((i,r+1))
    return S
import collections
S=unit_sums()
for name,vals in SQ.items():
    u=sorted(set(vals)); hit={v:S.get(v,[]) for v in u}
    single={v:[lat(words[i][2]) for i,r in hit[v] if r==1] for v in u}
    nm=sum(1 for v in u if hit[v]); ns=sum(1 for v in u if single[v])
    rng=np.random.default_rng(0); lo,hi=min(u),max(u)
    null=[sum(1 for v in rng.integers(lo,hi+1,len(u)) if v in S) for _ in range(2000)]
    nulls=[sum(1 for v in rng.integers(lo,hi+1,len(u)) if any(r==1 for _,r in S.get(v,[]))) for _ in range(2000)]
    print(f"\n{name}: {len(u)} distinct entries | matched by some 1-6 word run: {nm} (random numbers in same range: {np.mean(null):.1f}) | by a SINGLE word: {ns} (random: {np.mean(nulls):.1f})")
    for v in u:
        if single[v]: print(f"   {v}: single words {sorted(set(single[v]))[:6]}")
