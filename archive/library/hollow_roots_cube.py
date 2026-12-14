import numpy as np, zipfile,json,itertools
from sympy import primerange,primepi,isprime
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110))); exc=[0,1,12,17,28]
def pages(i):return json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==i)))['pages']
def seq(t):return np.array([A.index(c) for c in t if c in A])
h=np.concatenate([seq(p['text']) for p in pages(15)]).reshape(14,22)
# perimeter clockwise, top-left corner, then remove exceptional symbols.
coords=[(5,c) for c in range(5,17)]+[(r,16) for r in range(6,9)]+[(8,c) for c in range(15,4,-1)]+[(r,5) for r in range(7,5,-1)]
x=np.array([h[r,c] for r,c in coords]); print('ring raw',gp[x].tolist(),'excluded',[(r+1,c+1,int(gp[h[r,c]])) for r,c in coords if h[r,c] in exc]); v=x[~np.isin(x,exc)]; w=gp[v]; print('clockwise GP',w.tolist(),'index',v.tolist(),'sum',w.sum(),'index sum',v.sum(),'distinct',len(set(v)))
C=w.reshape(3,3,3); print('cube',C.tolist()); print('planes per axis', [C.sum(tuple(i for i in range(3) if i!=ax)).tolist() for ax in range(3)])
# all 49 distinct length-3 straight lines in cube
pts=list(itertools.product(range(3),repeat=3)); lines=[]
for a,b in itertools.combinations(pts,2):
 d=np.array(b)-a
 if not all(t%2==0 for t in d):continue
 m=tuple((np.array(a)+b)//2); lines.append([np.ravel_multi_index(p,(3,3,3)) for p in (a,m,b)])
L=np.array(lines); assert len(L)==49
T=[79,109,159,174,273,279,290,308]; s=w[L].sum(1); print('cube target hits',[(int(s[i]),L[i].tolist()) for i in np.flatnonzero(np.isin(s,T))]); print('cube line sum range',s.min(),s.max());rng=np.random.default_rng(1729);N=20000
p=rng.permuted(np.tile(w,(N,1)),axis=1); ss=p[:,L].sum(2);print('cube target-count',sum(np.isin(s,T)),'null >=',sum(np.isin(ss,T).sum(1)>=sum(np.isin(s,T))),N)
# Roots boundaries, directly from archive; count 26 interior cuts against word, sentence, printed line and page boundaries.
P=pages(9); R=np.concatenate([seq(p['text']) for p in P]); assert len(R)==1729
bs={k:set() for k in ['word','sentence','line','page']}; off=0
for p0 in P:
 for c in p0['text']:
  if c in A:off+=1
  if c in '-.':bs['word'].add(off)
  if c=='.':bs['sentence'].add(off)
  if c=='\n':bs['line'].add(off)
 bs['page'].add(off)
for k in bs:bs[k]-={0,len(R)}
B=np.array([[i in bs[k] for i in range(len(R)+1)] for k in bs]); print('boundaries',[(k,len(bs[k])) for k in bs]); print('page boundaries',sorted(bs['page']))
# Scan 27 cyclic starting positions and both directions; all controls use same scan.
orders=np.array([np.roll(np.arange(27)[::d],-j) for d in (1,-1) for j in range(27)])
def calc(q):
 q=q[:,orders]; cuts=q.cumsum(-1)[...,:-1]; counts=np.stack([b[cuts].sum(-1) for b in B],axis=-1); return counts
obs=calc(w[None])[0]; print('fixed cuts',w.cumsum()[:-1].tolist(),'fixed matches',obs[0].tolist());print('max per boundary',obs.max(0).tolist());print('best models',[(k,int(obs[:,i].argmax()),int(obs[:,i].max())) for i,k in enumerate(bs)])
null=calc(p).max(1); print('max corrected tails', (null>=obs.max(0)).sum(0).tolist(),N)
# omnibus standardization across boundary types, trained on first half of controls
mu=null[:N//2].mean(0);sd=null[:N//2].std(0); val=((null[N//2:]-mu)/sd).max(1); actual=((obs.max(0)-mu)/sd).max();print('omnibus tail',int(sum(val>=actual)),len(val),'z',actual)
# test each block for equality between its rune index and block index sum mod29; compare GP sum residue too.
cs=np.r_[0,R.cumsum()]; gs=np.r_[0,gp[R].cumsum()]
def resid(q):
 q=q[:,orders]; ends=q.cumsum(-1);starts=ends-q;ix=(cs[ends]-cs[starts])%29;ps=(gs[ends]-gs[starts])%29; idx=np.searchsorted(gp,q);return np.stack([(ix==idx).sum(-1),(ps==idx).sum(-1),(ix==q%29).sum(-1),(ps==q%29).sum(-1)],axis=-1)
o=resid(w[None])[0]; nu=resid(p).max(1);print('residue fixed',o[0].tolist(),'max',o.max(0).tolist(),'tails',(nu>=o.max(0)).sum(0).tolist(),N)
# Conditional on 27 ordinary symbols from page54 (all sixth ring cells are on p54), compare sums.
p54=h.ravel()[:232]; population=p54[~np.isin(p54,exc)]; print('population size',len(population)); rng=np.random.default_rng(464); tally=np.zeros(3,int); N=1000000
for _ in range(N//2000):
 q=rng.permuted(np.tile(population,(2000,1)),axis=1)[:,:27]; a=gp[q].sum(1)==1729; b=q.sum(1)==464;tally += [a.sum(),b.sum(),(a&b).sum()]
print('conditional ordinary sample GP1729, index464, both',tally.tolist(),N)
# Outer plane equality in both representations, test with ring inventory fixed.
P=rng.permuted(np.tile(v,(100000,1)),axis=1).reshape(-1,3,3,3); G=gp[P];
def planes(q): return np.stack([q.sum(tuple(i+1 for i in range(3) if i!=ax)) for ax in range(3)],axis=1)
g=planes(G);i=planes(P);eqg=g[:,:,0]==g[:,:,2];eqi=i[:,:,0]==i[:,:,2]; print('index planes',planes(v.reshape(1,3,3,3))[0].tolist());print('plane equality gp fixed/any and both fixed/any',eqg[:,0].sum(),eqg.any(1).sum(),(eqg&eqi)[:,0].sum(),(eqg&eqi).any(1).sum(),len(P))
