from pathlib import Path
import numpy as np, itertools
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
# Source-backed exact keys. Train only LP1; evaluate LP2 on separate pages.
L=np.ones((29,29));
for s in range(7):
 x=decode(s);np.add.at(L,(x[:-1],x[1:]),1)
L=np.log(L/L.sum(1,keepdims=True))
def score(x):return L[x[...,:-1],x[...,1:]].mean(-1)
D8=seq(D[1]['transformers'][0]['key']); C13=seq(D[5]['transformers'][0]['key']);print('keys',D8.tolist(),C13.tolist())
# First establish least periods of combined schedules.
for a,b in [(1,1),(1,-1),(-1,1),(-1,-1)]:
 k=(a*np.resize(D8,104)+b*np.resize(C13,104))%29
 print('period',a,b,next(j for j in range(1,105) if np.array_equal(k,np.roll(k,j))))
# Each composition: +/-x plus signed keys, fixed reflection/shift constants,
# optional prime totient. Three interruption policies: no skips, all F, source exact for controls.
# Phase origin fixed at section start, or reset at each page. No arbitrary phase search.
params=list(itertools.product([1,-1],[0,1,-1],[0,1,-1],[0,1,-1],[0,3,28,2]))
params=np.array(params); print('affine coefficient schedules',len(params))
def make(x,lens,skip,reset,exact=None):
 mask=np.ones(len(x),bool)
 if skip:mask[x==0]=False
 if exact is not None:mask[exact]=False
 i=np.zeros(len(x),int)
 for ids in (np.split(np.arange(len(x)),np.cumsum(lens)[:-1]) if reset else [np.arange(len(x))]):
  ids=ids[mask[ids]];i[ids]=np.arange(len(ids))
 a,b,c,d,e=params.T
 K=(b[:,None]*D8[i%8]+c[:,None]*C13[i%13]+d[:,None]*(P[i]-1)+e[:,None])%29
 return K.astype('int8'),mask

def test(x,lens,exact=None):
 modes=[(False,False),(False,True),(True,False),(True,True)] if exact is None else [(False,False)]
 vv=[];ls=[];Ks=[];Ms=[]
 for skip,reset in modes:
  k,m=make(x,lens,skip,reset,exact); y=(params[:,0,None]*x+k)%29;y[:,~m]=x[~m]; vv.append(y); Ks.append(k);Ms.append(m);ls +=[(skip,reset,*q) for q in params.tolist()]
 return np.concatenate(vv),ls,Ks,Ms
for s in [16,17]:
 x=seq(text(s));y,ls,_,_=test(x,[len(x)],D[s]['transformers'][0].get('interrupt_indices',[]) if s==16 else []);v=score(y);target=decode(s);j=np.flatnonzero((y==target).all(1));print('positive',s,'exact candidates',len(j),'best rank',1+sum(v>v[j].max()),'raw',score(x),'decoded',score(target),'best',ls[v.argmax()])
# Evaluate all sections on odd/even pages, with candidate selected only using train pages.
# Null permutes 8-rune chunks within each printed page: retains local transitions and most doublet suppression.
rng=np.random.default_rng(1043301); B=300
for s in range(7,16):
 pages=[seq(p['text']) for p in D[s]['pages']];lens=[len(p) for p in pages];x=np.concatenate(pages); starts=np.r_[0,np.cumsum(lens)];
 y,ls,Ks,Ms=test(x,lens); n=len(x); t=np.zeros(n-1,bool); u=t.copy()
 for i,(a,b) in enumerate(zip(starts[:-1],starts[1:])):
  (t if i%2==0 else u)[a:b-1]=True
 if not u.any():continue
 def scores(y):
  v=L[y[...,:-1],y[...,1:]];return v[...,t].mean(-1),v[...,u].mean(-1)
 tr,te=scores(y);j=tr.argmax(); rawt,rawe=scores(x);gain=te[j]-rawe
 # Fix training winner, then shuffle withheld page chunks, while recomputing F interruption positions.
 hits=0;ng=[]; skip,reset,a,b,c,d,e=ls[j];
 for _ in range(B):
  q=x.copy()
  for i,(l,r) in enumerate(zip(starts[:-1],starts[1:])):
   if i%2==0:continue
   ids=np.arange(l,r); chunks=[ids[j:j+8] for j in range(0,len(ids),8)]; order=rng.permutation(len(chunks)); q[ids]=x[np.concatenate([chunks[i] for i in order])]
  m=np.ones(n,bool) if not skip else q!=0;ii=np.zeros(n,int)
  for ids in (np.split(np.arange(n),starts[1:-1]) if reset else [np.arange(n)]):
   ids=ids[m[ids]];ii[ids]=np.arange(len(ids))
  w=(a*q+b*D8[ii%8]+c*C13[ii%13]+d*(P[ii]-1)+e)%29;w[~m]=q[~m];_,wte=scores(w);_,qte=scores(q);ng.append(wte-qte)
 print('section',s,'len',n,'models',len(ls),'winner',ls[j],'train gain',round(float(tr[j]-rawt),4),'test gain',round(float(gain),4),'p',(1+sum(v>=gain for v in ng))/(B+1),'test absolute',round(float(te[j]),4),flush=True)
# Equality at lag 104 invariant under any fixed 104-period affine key, if no skips or resets within page.
# Assess against page-specific lag 103 and 105 as descriptive neighbors, not independent tests.
for s in range(7,16):
 pages=[seq(p['text']) for p in D[s]['pages']]; out=[]
 for lag in [8,13,104]:
  m=sum(np.sum(x[lag:]==x[:-lag]) for x in pages if len(x)>lag);n=sum(max(0,len(x)-lag) for x in pages);out.append((lag,int(m),n))
 print('period equality',s,out)
