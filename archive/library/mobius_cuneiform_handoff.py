import numpy as np, zipfile,json
from sympy import primerange
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(t):return np.array([A.index(c) for c in t if c in A],int)
def text(s):return ''.join(p['text'] for p in D[s]['pages'])
p=np.array(list(primerange(2,50000))); G=p[:29]%29

def dec(s):
 x=seq(text(s));
 for tr in D[s]['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False
  if tr['type']=='AtbashTransformer':x=28-x
  elif tr['type']=='ShiftTransformer':x=(x+tr['shift'])%29
  elif tr['type']=='VigenereTransformer':x[m]=(x[m]-np.resize(seq(tr['key']),m.sum()))%29
  elif tr['type']=='TotientPrimeTransformer':x[m]=(x[m]-p[:m.sum()]+1)%29
 return x
freq=np.bincount(np.concatenate([dec(s) for s in range(7)]),minlength=29)+1;freq=freq/freq.sum()
P={q['number']:q['text'] for s in range(7,18) for q in D[s]['pages']}; starts=np.r_[0,np.cumsum([len(seq(P[i])) for i in range(58)])]; delta=int(starts[33]+91-starts[15]); glob=(8-delta)%80
print('U15 global',starts[15],'U33B global',starts[33]+91,'distance',delta,'mod80',delta%80,'inherited target phase',glob,'reported local mirror phase',79)
# compare phase and reversal of order at same 28+28 window. Each disjoint quartet uses k and 27-k.
def quartets(n,h,c):
 return np.array([[t-28+k,t-1-k,t+k,t+27-k] for t in range(c-80,n,80) if t-28>=h and t+27<n for k in range(14)],int).reshape(-1,4)
# [s,t,r,q]; delay edges s->r, t->q; mirror edges t->r, s->q
edges=[(0,2,24),(1,3,24),(1,2,15),(0,3,15)]
# 4 graphs with 3 edges: offsets relative to s=0
ofs=[]
for omit in range(4):
 v={0:0}
 for _ in range(4):
  for i,(a,b,k) in enumerate(edges):
   if i==omit:continue
   if a in v:v[b]=(v[a]+k)%29
   if b in v:v[a]=(v[b]-k)%29
 ofs.append([v[i] for i in range(4)])
print('3-edge offsets',ofs,'4-edge contradiction',2*(24-15)%29)
# lookup tables: likelihood ratios against uniform differential symbols. Common key marginalized.
def tables(w):
 f=np.bincount(G,weights=w,minlength=29); dif=(G[:,None]-G[None,:])%29; L=29*np.bincount(dif.ravel(),weights=(w[:,None]*w[None,:]).ravel(),minlength=29)
 # relative differences, use precomputed mixture of possible three-edge trees (equal weight)
 ix=np.indices((29,29,29)).reshape(3,-1).T; vv=np.c_[np.zeros(len(ix),int),ix]; base=np.arange(29)
 trees=[]
 for off in ofs:
  a=(vv[:,:,None]-np.array(off)[None,:,None]-base[None,None,:])%29
  trees.append((29**3*np.prod(f[a],axis=1).sum(1)).reshape(29,29,29))
 return L,np.mean(trees,axis=0)
def models(v,L,T):
 a,b,c,d=np.moveaxis(v,-1,0); return np.stack([np.ones_like(a,float),L[(c-a-24)%29]*L[(d-b-24)%29],L[(c-b-15)%29]*L[(d-a-15)%29],T[(b-a)%29,(c-a)%29,(d-a)%29]],axis=-1)
def em(v):
 w=np.ones(v.shape[-1])/v.shape[-1]
 for _ in range(300):
  ww=(v*w/(v@w)[:,None]).mean(0)
  if np.max(abs(ww-w))<1e-10:break
  w=ww
 return w
rng=np.random.default_rng(330180); B=5000
for wt in [freq,np.ones(29)/29]:
 L,T=tables(wt); print('frequency model', 'LP1' if wt is freq else 'uniform')
 for name,x,h,ph in [('U15',seq(text(10)),9,8),('U33B',seq(text(13))[91:1559],8,79),('U33B inherited',seq(text(13))[91:1559],8,glob)]:
  d=np.r_[0,np.diff(x)%29]; e=quartets(len(x),h,ph); v=models(d[e],L,T); mid=len(x)//2; tr=e.max(1)<mid; te=e.min(1)>=mid; w=em(v[tr]); w2=em(v[tr,:3]); score=np.log(v[te]@w).sum(); score2=np.log(v[te,:3]@w2).sum();
  q=rng.permuted(np.tile(d[h:],(B,1)),axis=1); Q=models(q[:,e[te]-h],L,T); null=np.log(Q@w).sum(1); gainnull=np.log(Q@w).sum(1)-np.log(Q[:,:,:3]@w2).sum(1)
  print(name,'phase',ph,'quartets',len(e),'pure log ratios',np.log(v[:,1:]).sum(0).round(4),'train weights uniform delay mirror tree',w.round(4),'no tree weights',w2.round(4),'test N',sum(te),'test score',round(score,4),'p',(1+sum(null>=score))/(B+1),'tree incremental',round(score-score2,4),'p',(1+sum(gainnull>=score-score2))/(B+1))
 # phase ranking for direct mirror score and delay score, full record only; no significance inferred from search
 x=seq(text(13))[91:1559];d=np.r_[0,np.diff(x)%29]; scans=[]
 for ph in range(80):
  e=quartets(len(x),8,ph);v=models(d[e],L,T);scans.append(np.log(v[:,1:]).mean(0))
 scans=np.array(scans);print('U33B ranks reported', (1+(scans>scans[79]).sum(0)).tolist(),'inherited',(1+(scans>scans[glob]).sum(0)).tolist(),'best phases',scans.argmax(0).tolist())
# Transfer fitted U33B model into U39, maintaining section counter. This is a tiny retrospective test: report already identified the mirror there.
x=seq(text(13))[91:]; d=np.r_[0,np.diff(x)%29]; e0=quartets(1468,8,79); e=quartets(len(x),1471,79); print('U39 complete quartets',len(e),'local positions range', e.min()-1468,e.max()-1468)
for wt in [freq,np.ones(29)/29]:
 L,T=tables(wt); v0=models(d[e0],L,T); w=em(v0); w2=em(v0[:,:3]); v=models(d[e],L,T); sc=np.log(v@w).sum(); sc2=np.log(v[:,:3]@w2).sum(); q=rng.permuted(np.tile(d[1471:],(B,1)),axis=1); Q=models(q[:,e-1471],L,T); null=np.log(Q@w).sum(1); print('U39 transfer', 'LP1' if wt is freq else 'uniform','weights',w.round(4),'score',sc,'p',(1+sum(null>=sc))/(B+1),'tree incremental',sc-sc2,'mirror score',np.log(v[:,2]).sum(),'delay score',np.log(v[:,1]).sum())
