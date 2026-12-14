from pathlib import Path
import numpy as np, math
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
rng=np.random.default_rng(330128)
# Most significant digits are compared exactly to 29**n. No modulo truncation accepted.
def digits(v,b,m):
 a=[]
 for _ in range(m):v,r=divmod(v,b);a.append(r)
 assert v==0
 return np.array(a[::-1])
def val(a,b):
 v=0
 for d in a:v=v*b+int(d)
 return v
def legal(a,m):
 n=math.floor(m*math.log(28)/math.log(29)); lim=digits(29**n,28,m)
 # lexicographic comparison, first unequal digit decides
 d=a-lim; unequal=d!=0; ix=unequal.argmax(-1);return unequal.any(-1)&(np.take_along_axis(d,ix[...,None],axis=-1)[...,0]<0)
# exact positive control and conditional shuffle null
for m in (28,50,80):
 n=math.floor(m*math.log(28)/math.log(29));print('capacity',m,n, 'legal fraction',29**n/28**m,'leading digit bound',digits(29**n,28,m)[:6].tolist())
 for _ in range(100):
  x=rng.integers(0,29,n);a=digits(val(x,29),28,m);assert legal(a,m) and np.array_equal(x,digits(val(a,28),29,n))
print('positive controls 300/300')
# test continuous section differences, frame offsets specified up front. include zero-free blocks only, then compact all zeros as alternate model.
# section 10 U15 start heading last rune 8; section 15 U54 centre 11, start -14 =>36; wing 28 is exploratory frame size, origin 0.
models=[(10,80,8),(15,50,36),(12,28,0),(10,80,0),(15,50,0)]
B=2000
for s,m,phase in models:
 x=seq(text(s));d=np.diff(x)%29; n=math.floor(m*math.log(28)/math.log(29)); print('section',s,'length',len(x),'frame',m,'phase',phase,'zero differences',sum(d==0))
 for mode in ('clean','compact'):
  if mode=='clean':
   starts=np.arange(phase if phase else m, len(x)-m+1,m); idx=starts[:,None]+np.arange(m)-1; blocks=d[idx]; blocks=blocks[(blocks!=0).all(1)]-1
  else:
   # phase is applied to compact transition stream, not physical addresses
   v=d[d!=0]-1; v=v[phase:]; blocks=v[:len(v)//m*m].reshape(-1,m)
  if not len(blocks):continue
  # reverse digit order and complement digits are predeclared, not additional phases
  def orientations(q):return np.stack([q,q[...,::-1],27-q,27-q[...,::-1]],axis=-3)
  obs=legal(orientations(blocks),m).sum(-1);q=np.tile(blocks,(B,1,1));q=rng.permuted(q,axis=-1);sim=legal(orientations(q),m).sum(-1)
  print(mode,'blocks',len(blocks),'valid [forward,reverse,complement,reverse complement]',obs.tolist(),'null means',sim.mean(0).round(2).tolist(),'family tail',round((1+sum(sim.max(1)>=obs.max()))/(B+1),4))
  # score valid decoded blocks only; compare conditional null of valid blocks, using same block orientations, no arbitrary modulo.
  # fixed forward result, no tuning. LP1 smoothed bigram.
  bc=np.ones((29,29));
  for ss in range(7):
   t=decode(ss);np.add.at(bc,(t[:-1],t[1:]),1)
  L=np.log(bc/bc.sum(1,keepdims=True)); score=lambda b: float(np.mean([L[t[:-1],t[1:]].mean() for t in [digits(val(row,28),29,n) for row in b]])) if len(b) else float('nan')
  ok=legal(blocks,m); a=score(blocks[ok]); out=[]
  for r in q[:500]:
   k=legal(r,m)
   if k.any():out.append(score(r[k]))
  if ok.any() and out: print('forward legal-only score',round(a,5),'null mean',round(np.mean(out),5),'tail',round((1+sum(np.array(out)>=a))/(1+len(out)),4),'solved57 score',round(L[decode(17)[:-1],decode(17)[1:]].mean(),5))
