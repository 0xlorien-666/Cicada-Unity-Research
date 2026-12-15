"""Gematria Primus sums of every Liber AL verse (letters -> runes -> primes, same rules as Cicada's transliteration).
Which verses hit Cicada's numbers (3301, 1033, 1229, 1031, 1259, 761, 167, 29, 109)? Base rate: how often a random
verse-sized sum hits any of those numbers (Monte Carlo by shuffling runes across verses, lengths kept)."""
import re,sys; sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
import numpy as np
from gp import _eng_to_idx
from lp import GP
AL=open('/home/claude/dl/crowley/liber_al.txt').read().split('The Comment')[0]
chap=0; verses=[]; cur=None
for line in AL.split("\n"):
    m=re.match(r"\s*(\d+)\.\s*$",line)
    if m:
        n=int(m.group(1))
        if n==1 or (cur and n<cur[1]): pass
        cur=[chap,n,""]; verses.append(cur)
    elif cur is not None: cur[2]+=" "+line
# fix chapter numbering: restart when verse number drops
c=1;prev=0
for v in verses:
    if v[1]<prev: c+=1
    v[0]=c; prev=v[1]
v0=[1,1,"Had! The manifestation of Nuit."]; verses=[v0]+[v for v in verses if not(v[0]==1 and v[1]==1)]
T={3301,1033,1229,1031,1259,761,167,109}
runes=[np.array([x for w in re.findall(r"[A-Za-z]+",v[2]) for x in _eng_to_idx(w)]) for v in verses]
sums=[int(GP[r].sum()) if len(r) else 0 for r in runes]
hits=[(f"AL {v[0]}:{v[1]}",s) for v,s in zip(verses,sums) if s in T]
print("verses parsed:",len(verses),"(AL has 220)"); print("hits:",hits)
allr=np.concatenate(runes).astype(int); lens=[len(r) for r in runes]; rng=np.random.default_rng(1); null=[]
for _ in range(300):
    p=rng.permutation(allr); pos=np.cumsum([0]+lens); null.append(sum(int(GP[p[pos[i]:pos[i+1]]].sum()) in T for i in range(len(lens))))
print("expected hits by chance: mean %.2f, P(>= observed %d) = %.3f"%(np.mean(null),len(hits),(np.array(null)>=len(hits)).mean()))
tot=sum(sums); print("whole book GP sum",tot,"| chapter sums",[sum(s for v,s in zip(verses,sums) if v[0]==c) for c in (1,2,3)])
