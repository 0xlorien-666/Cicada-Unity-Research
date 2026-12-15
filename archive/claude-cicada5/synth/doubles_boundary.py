"""Where do LP2's surviving doubled runes sit: inside words, or across word/sentence/line breaks?
If the anti-double rule only operates inside words (or only on the continuous rune stream ignoring '-'),
surviving doubles would concentrate at boundaries. Compare with the fraction of adjacent pairs of each kind.
Line breaks ('\\n') and page breaks are ignored (they don't separate words)."""
import sys, re, numpy as np
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages, GP
P=lp2_pages(); R=set('ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ')
kinds={'within word':[0,0],'across word (-)':[0,0],'across sentence/other punct':[0,0]}
LP1kinds={k:[0,0] for k in kinds}
for k in sorted(P):
    t=P[k]['text']; t=re.sub(r'<[^>]*>','',t) if False else t
    t=t.replace('\n','').replace('\r','')
    prev=None; sep=''
    for ch in t:
        if ch in R:
            if prev is not None:
                kind='within word' if sep=='' else ('across word (-)' if set(sep)<= {'-',' '} else 'across sentence/other punct')
                kinds[kind][0]+=1; kinds[kind][1]+= (ch==prev)
            prev=ch; sep=''
        else: sep+=ch
tot=sum(v[0] for v in kinds.values()); dd=sum(v[1] for v in kinds.values())
print(f'LP2 adjacent rune pairs {tot}, doubles {dd} ({100*dd/tot:.2f}%)')
for k,(n,d) in kinds.items(): print(f'  {k:30s} pairs {n:6d} ({100*n/tot:5.1f}%)  doubles {d:3d} ({100*d/max(dd,1):5.1f}% of doubles)  rate {100*d/max(n,1):.2f}%')
from scipy.stats import chi2_contingency
tab=[[v[1],v[0]-v[1]] for v in kinds.values()]; print('chi2 p = %.3g'%chi2_contingency(tab)[1])
