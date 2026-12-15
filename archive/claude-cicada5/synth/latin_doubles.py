"""Hypothesis: the anti-double rule was applied to the LATIN transliteration, not the runes.
A program that forbids 'same letter twice in a row' would (a) suppress doubles of single-letter runes,
(b) NOT see doubles of multi-letter runes (TH TH -> 'THTH' has no repeated letter),
(c) ALSO suppress different-rune pairs whose letters collide (TH->H, T->TH, E->EO, NG->G ...).
Test on the continuous LP2 rune stream (all unsolved pages); expected counts from first-order independence."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages, LAT
P=lp2_pages(); c=np.concatenate([P[k]['runes'] for k in sorted(P)])
a,b=c[:-1],c[1:]; n=len(a); fa=np.bincount(a,minlength=29)/n; fb=np.bincount(b,minlength=29)/n
multi=[i for i,l in enumerate(LAT) if len(l)>1]; single=[i for i in range(29) if i not in multi]
def row(name,mask):
    obs=mask[a,b].sum(); exp=(np.outer(fa,fb)*mask).sum()*n; print(f'{name:45s} obs {obs:5d}  exp {exp:7.1f}  ratio {obs/exp:.2f}')
M=np.zeros((29,29),bool)
D=np.eye(29,dtype=bool)
Ms=D.copy(); Ms[multi,:]=False; row('doubles, single-letter runes',Ms)
Mm=D.copy(); Mm[single,:]=False; row('doubles, multi-letter runes (TH EO NG OE AE IA EA)',Mm)
C=np.array([[x!=y and LAT[x][-1]==LAT[y][0] for y in range(29)] for x in range(29)])
row('different runes, letters collide (TH->H, T->TH..)',C)
print('collision pairs:',[LAT[x]+'>'+LAT[y] for x in range(29) for y in range(29) if C[x,y]])
for i in range(29):
    o=((a==i)&(b==i)).sum(); e=fa[i]*fb[i]*n
    print(f'{LAT[i]:3s}{o:3d}/{e:4.1f}',end='  ' if (i+1)%7 else '\n')
print()
