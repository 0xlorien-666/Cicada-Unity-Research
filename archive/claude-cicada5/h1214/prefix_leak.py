"""Why 'exact target prefix totals -> 4 candidates' is not a reconstruction: consecutive prefix totals differ by ONE rune,
and a single rune's index (or GP) value identifies it. So prefix totals for lengths 2..7 ARE runes 3..7, and the
length-2 prefix leaves only pairs with the right sums. Shown for the target (377-383) and for every 7-rune word."""
import sys, re, itertools, numpy as np
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages, GP
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
def solve(w):
    ci=np.cumsum(w); cg=np.cumsum(GP[w])
    tail=[int(ci[k]-ci[k-1]) for k in range(2,7)]                      # runes 3..7 read straight off the differences
    assert all(GP[t]==cg[k]-cg[k-1] for t,k in zip(tail,range(2,7)))
    pairs=[(a,b) for a in range(29) for b in range(29) if a+b==ci[1] and GP[a]+GP[b]==cg[1]]
    return tail,pairs
P=lp2_pages(); s=np.concatenate([P[k]['runes'] for k in (0,1,2)]); w=s[376:383]
t,pr=solve(w); print('target 377-383: runes 3-7 forced =',t,'| first-pair options',pr,'->',len(pr),'candidates')
# every 7-rune word in LP2
cnt=[];
for k in sorted(P):
    if not isinstance(k,int) or k>55: continue
    for word in re.split(r'[^'+A+']+',P[k]['text'].replace('\n','')):
        if len(word)==7:
            ww=np.array([A.index(c) for c in word]); cnt.append(len(solve(ww)[1]))
print('all',len(cnt),'seven-rune LP2 words: candidates left by their own prefix totals ->',dict(zip(*np.unique(cnt,return_counts=True))))
