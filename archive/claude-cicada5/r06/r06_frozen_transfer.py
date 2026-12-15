"""R06 frozen transfer (pre-registered 2026-12-15, before looking at the target's statistic).
FROZEN RULE (from Hollow, no retuning): take a 308-rune unit in stream order (zero-based indices 0..307), reshape
row-major 14x22, keep core rows 3..10 x cols 3..18 (128 cells), earlier = first 64 core cells (row-major), later = last
64. Statistic K = #{later == 14*earlier mod 29, earlier != 0}.
PRIMARY TARGET (fixed in advance): the 308 black runes between the p6 red block (11 runes) and the p7 red block,
LP2 filenames 6-7, as named in the 11 Dec handoff ("308 black runes (114+194)").
Null: 100,000 composition-preserving shuffles of the unit. Success criterion fixed in advance: one-sided p < 0.01.
Calibration: Hollow p54+p55 (308 incl. red heading) must give 13 (the discovery value; not a test).
Exploratory family (reported, not a test of the rule): every contiguous 308-rune window of the unsolved stream outside
Hollow, F counted, vs the same windows shuffled once each."""
import sys, re, numpy as np
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P=lp2_pages()
r=np.arange(308).reshape(14,22)[3:11,3:19].ravel(); E,L=r[:64],r[64:]
def K(u): u=np.asarray(u); return int(((u[L]==(14*u[E])%29)&(u[E]!=0)).sum())
def K0(u): u=np.asarray(u); return int((u[L]==(14*u[E])%29).sum())
# runes of pages 6-7 with red flags
seq=[]
for pg in (6,7):
    red=False
    for ch in P[pg]['text']:
        if ch=='<': red=True
        elif ch=='>': red=False
        elif ch in A: seq.append((A.index(ch),red,pg))
reds=[i for i,(_,rd,_) in enumerate(seq) if rd]
# blocks of consecutive red runes
blocks=[]; 
for i in reds:
    if blocks and i==blocks[-1][-1]+1: blocks[-1].append(i)
    else: blocks.append([i])
print('red blocks on p6-7 (length, page):',[(len(b),seq[b[0]][2]) for b in blocks])
b6=[b for b in blocks if seq[b[0]][2]==6 and len(b)==11][0]; b7=[b for b in blocks if seq[b[0]][2]==7][0]
U=np.array([seq[i][0] for i in range(b6[-1]+1,b7[0])]); pages=[seq[i][2] for i in range(b6[-1]+1,b7[0])]
print('target length',len(U),'(p6 part',pages.count(6),'+ p7 part',pages.count(7),') p7 red block length',len(b7))
assert len(U)==308, 'target is not 308 runes - stop, do not adapt'
H=np.concatenate([P[54]['runes'],P[55]['runes']]); print('calibration Hollow K =',K(H),'(K0',K0(H),')')
rng=np.random.default_rng(20261215)
for lab,f in [('K (earlier!=0)',K),('K0 (no F filter)',K0)]:
    obs=f(U); null=np.array([f(rng.permutation(U)) for _ in range(100000)])
    print(f'PRIMARY {lab}: observed {obs}, null mean {null.mean():.2f}, P(null>=obs) = {(null>=obs).mean():.4f}')
# exploratory family
stream=np.concatenate([P[k]['runes'] for k in range(54)])
W=np.lib.stride_tricks.sliding_window_view(stream,308)
ks=np.array([K(w) for w in W]); ksh=np.array([K(rng.permutation(w)) for w in W])
print(f'EXPLORATORY all {len(W)} windows p0-53: mean {ks.mean():.2f} (shuffled {ksh.mean():.2f}), max {ks.max()} (shuffled max {ksh.max()}), windows >=13: {(ks>=13).sum()} (shuffled {(ksh>=13).sum()})')
