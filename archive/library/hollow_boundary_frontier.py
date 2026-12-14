from pathlib import Path
import numpy as np
from sympy import primerange, factorint
from math import comb
R=Path(__file__).parent
exec((R/'hollow_mask_reconstruction.py').read_text().split('G=b.reshape')[0])
GP=np.array(list(primerange(2,110))); rng=np.random.default_rng(57128)
Q=r.reshape(14,22); ix=np.arange(308).reshape(14,22); ids=ix[3:-3,3:-3]; earlier,later=ids.reshape(2,64); hits=r[later]==14*r[earlier]%29
print('fixed core hits',hits.sum(),'addresses',earlier[hits]+1)
# Boundary reconstruction: shared coefficients for every column of a core row, or every row of a core column.
# Exact augmented ranks are decisive; no fitted coefficients used on the full matrix.
for name,values in [('index',r),('GP',GP[r]),('totient',GP[r]-1)]:
 q=values.reshape(14,22)%29
 for direction in ['vertical','horizontal']:
  v=q if direction=='vertical' else q.T
  E=np.vstack([v[:3,3:-3],v[-3:,3:-3]]); I=v[3:-3,3:-3]
  k=rank(E,29); individual=[rank(np.vstack([E,i]),29)==k for i in I]
  print('boundary',name,direction,'exterior rank',k,'interior vectors in span',sum(individual),'/',len(I),'combined rank',rank(np.vstack([E,I]),29))
# Same question about residuals of lag 88, avoiding fitting each interior row separately.
D=(Q[4:]-14*Q[:-4])%29
E=D[[0,1,2,7,8,9],3:-3]; I=D[3:7,3:-3]; print('residual boundary rank',rank(E,29),'combined',rank(np.vstack([E,I]),29),'individual',sum(rank(np.vstack([E,i]),29)==rank(E,29) for i in I))
# Actual shell sums and comparison to parable factors. Ring membership uses rectangle edge distance.
rr,cc=np.indices(Q.shape); ring=np.minimum.reduce([rr,13-rr,cc,21-cc]); factors=np.array([1259,1031,1229]); sums=[]
for k in range(7):
 vals=Q[ring==k]; s=int(GP[vals].sum()); sums.append(s); print('ring',k+1,len(vals),s, factorint(s),'F',sum(vals==0))
print('shell total and core GP sum',sum(sums[:3]),sum(sums[3:]),'whole',sum(sums),'parable product mod29',int(np.prod(factors)%29),'target multiplier14')
# Cumulative offsets from the three parable body clauses. Endpoints fixed, test equal multiplication at each stage.
root=pow(14,19,29); assert pow(root,3,29)==14
print('cube root of forward multiplier',root)
for steps in [(30,30,28),(30,28,30),(28,30,30)]:
 d1,d2=np.cumsum(steps)[:2]; a=earlier[hits]; e1=r[a+d1]==root*r[a]%29; e2=r[a+d2]==root**2*r[a]%29
 print('parable staged route',steps,'intermediate matches',e1.sum(),e2.sum(),'complete',sum(e1&e2),'/',len(a))
# Test if three separate factors act sequentially without fitting: direct residues and totient residues.
for f in [factors,factors-1]:print('stage multipliers',f%29,'product mod29',int(np.prod(f)%29))
# Fixed parable-length transfer: all of pages 31 and 32, directly copied from source.
p31='''ᚦᚳᛒᛝᛏᛉᛡᛞ-ᛋᛡ-ᚩᚠ.ᛈᛖᛞᛋᛁ-ᛚᛁᚻᚾᛝᚱ-
ᚻᛈ-ᛇᚢᚫᛞ-ᛚᚻᛉᚳᛈ-ᛁᛗᛉᚳ.ᛄᚫᚾᛞᛋ-ᛏᛚ
ᛡᚩᛋᛗ-ᛚᛞᚾ-ᛈᚫᛏᚷᛈ-ᚫᚦᛄᛗ-ᛒᚻᚩᚻᛁᚷᚻᚳ-
ᛚᚹᛋᚱᛇᛗᛏ-ᛄᚳᛁ-ᛠᚦᛞ-ᛏᛚ-ᚱᛖᛠᛒᚪ-ᛒᚠᛒ-ᛁ
ᛒᛡᛇᛏᚣ-ᛏᛖᚣᚳᚱᛋᚠ-ᛁᚦᚪᛉ-ᚪᚣᚫᛠ-ᛄ-ᛈ
ᛗ-ᚠᛋ-ᚪᛒᚱ.ᛉᚣᚻ-ᚦᚩ-ᛇᛞᚢ.ᚠᛁ-ᚻᚩᚫᚠᚣᚷ
ᚱᚪᛄ-ᛏᛉᛇ-ᛖᛠᛞ-ᛏᚠᚢᛝ-ᚫᛄᛖᛈᚳᛒᚦᚢ
ᛝ-ᛡᛒᚹᚱ-ᛖᚾᛈᛇᚣᛇ-ᛉᚱᚹ-ᛒᛡᛞ-ᛖᚱᚩᚻᚣ
ᛠᛈᚦ-ᛗᛁᚷᛚ-ᚹᛉᚫ.ᚠᛞᚾ-ᛄᛟ-ᚻᛚᛡ-ᛗᛖᚷ-
ᛟᛁᛡ-ᚻᛟᚱᛇᚹᚣᚠ-ᛈ-ᛄᚷᚦ-ᚪᛒᛝ-ᛈᛒᚪᛖ-ᚢᚹᚻ
ᚩᛒᛋᛉ-ᚹᛞ.ᚦᛇᚱᛖ-ᛄᚾᛞᛝᚹᚪ-ᚻᛖᚹ-ᛟᛡᛄ
ᛡᛟᛝᛄᛉᛚᛄ-ᛞᛉᛟᛈ-ᚱᚪᛁᛏᚷᛉᛝᛇ-ᛠᛗᚩ'''
p32='''ᛚ-ᚦᚫᚹ-ᚫᚢᛈᛡᚳ-ᚹᛝᚻᚹᛒᛗᛋᛟᛖᛁᛡ-ᛟᚹᚦᚻᛒ
-ᛡᚱᛏᚦᚠ-ᚠᚩᚦ.ᚻᚩᛗᛖᛉᚹᛞᛋᛚᚠᛞ-ᛝᛒᛇᛡ
ᛚᚪ-ᚹᛞᚾᚫᛉᛏᚣᛗᚷ-ᚦᚹᛉᛡᚦ-ᚹᛒᛋᚱᛉᛡᛉ
ᚪ-ᚢᛒᚻᛠ-ᚹᛝᚢᚻᛇᛝᛡᛠᛄ-ᛋᛈᚦᛏ-ᛟᛝᚩ
ᛗᛒᚢᛞᛋ-ᛒᛄ-ᛠᚱᛟ-ᛖᚾ-ᚾᚹᚷᚢᛚᚪᚩᚣ-ᚢᛏ
ᚠᛄᛏ-ᚪᚷᛒᛇ'''
w1,w2=[np.array([A.index(c) for c in p if c in A]) for p in [p31,p32]]
assert (len(w1),len(w2),GP[w1].sum(),GP[w2].sum())==(269,121,13680,6045)
w=np.r_[w1,w2]; groups=[np.flatnonzero(w1!=0),269+np.flatnonzero(w2!=0)]
# No searching lags or multipliers here. Exclude F as in Hollow core.
def stat(q):
 a,b=q[...,:-88],q[...,88:]; return ((b==14*a%29)&(a!=0)).sum(-1)
obs=stat(w); null=[]
for k in range(40):
 q=np.tile(w,(500,1))
 for g in groups:q[:,g]=rng.permuted(q[:,g],axis=1)
 null.extend(stat(q))
print('Wing pages31-32 lag88 fixed',obs,'eligible',int(sum((w[:-88]!=0)&(w[88:]!=0))),'null mean',np.mean(null),'tail',sum(np.array(null)>=obs),len(null))
print('Wing final p32 lag88',stat(w2),'eligible',sum((w2[:-88]!=0)&(w2[88:]!=0)))
# Compare exact same 4x16-by-4x16 geometry in 31/32 for all 221 possible starts of 170-position span.
off=np.arange(4)[:,None]*22+np.arange(16);off=off.ravel();st=np.arange(len(w)-int(off.max())-88); assert len(st)>0
x=w[st[:,None]+off]; y=w[st[:,None]+off+88]; score=((y==14*x%29)&(x!=0)).sum(1);print('Wing windows',len(st),'max',score.max(),'max starts',st[score==score.max()].tolist())
# The 13 hits are selected conditional; ask if parable mask (F positions, word headings not searched) predicts them.
# Numeric target not inferred from matching values. Compare fixed word-clause lengths by original index modulo88.
print('Hollow hit phases modulo88',sorted((earlier[hits]%88).tolist()))
print('Hollow eligible phase counts by 30,30,28',[(int(sum((earlier%88>=a)&(earlier%88<b))),int(sum(hits&(earlier%88>=a)&(earlier%88<b)))) for a,b in [(0,30),(30,60),(60,88)]])
