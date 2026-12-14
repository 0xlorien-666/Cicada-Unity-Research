import zipfile,json,re,collections,math
from pathlib import Path
import numpy as np,sympy as sp
from PIL import Image
from io import BytesIO
z=zipfile.ZipFile(Path(__file__).parent/'cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; ps=np.array(list(sp.primerange(2,100000))); gp=ps[:29]; d={int(n.split('/')[-2][:3]):(n,json.loads(z.read(n))) for n in z.namelist() if n.endswith('section.json')}; rng=np.random.default_rng(1229)
def seq(t):return np.array([a.index(c) for c in t if c in a],dtype=int)
def raw(i):return np.concatenate([seq(p['text']) for p in d[i][1]['pages']])
def decode(i):
 s=raw(i).copy()
 for t in d[i][1]['transformers']:
  k=t['type']; skip=t.get('interrupt_indices',[]); ids=np.setdiff1d(np.arange(len(s)),skip)
  if k=='AtbashTransformer':s=28-s
  elif k=='ShiftTransformer':s=(s+t['shift'])%29
  elif k=='VigenereTransformer':s[ids]=(s[ids]-np.resize(seq(t['key']),len(ids)))%29
  elif k=='TotientPrimeTransformer':s[ids]=(s[ids]-(ps[:len(ids)]-1))%29
 return s
solved=[0,1,2,3,4,5,6,16,17]
# Preserve punctuation and line breaks when substituting plaintext.
def page_arrays(i,plain=False):
 s=decode(i) if plain else raw(i); off=0
 for p in d[i][1]['pages']:
  n=len(seq(p['text'])); r=s[off:off+n];off+=n; it=iter(r);t=''.join(a[next(it)] if c in a else c for c in p['text']);yield p,t,r
T={1031,1033,1229,1259,3301,3299,809,421,2113}
for name,indices,plain in [('LP1 raw',range(7),False),('LP1 solved',range(7),True),('LP2 unsolved',range(7,16),False),('LP2 solved',[16,17],True)]:
 for mode in ['line_or_period','line','period','window23']:
  count=0; n23=0;hits=[]; t23=0
  for i in indices:
   for p,t,r in page_arrays(i,plain):
    if mode=='window23': fragments=np.lib.stride_tricks.sliding_window_view(r,23) if len(r)>=23 else []
    else: fragments=[seq(f) for f in re.split({'line_or_period':r'[.\n]+','line':r'\n+','period':r'\.+'}[mode],t)]
    for j,f in enumerate(fragments):
     if not len(f):continue
     count+=1;n23+=len(f)==23;v=int(gp[f].sum());t23+=(len(f)==23 and v==1229)
     if v in T and mode!='window23':hits.append((i,p['filename'],j+1,len(f),v))
  print('CHECK',name,mode,'total',count,'len23',n23,'23/1229',t23,'all target hits',hits)
# Conditional permutation test for LP2 line-or-period fragments, preserving per-page rune composition.
blocks=[]
for i in range(7,16):
 for p,t,r in page_arrays(i):
  lens=[len(seq(f)) for f in re.split(r'[.\n]+',t)]; starts=np.cumsum([0]+lens[:-1]); idx=np.array([np.arange(st,st+23) for st,l in zip(starts,lens) if l==23]);
  if len(idx):blocks.append((gp[r],idx))
counts=np.zeros(5000,int)
for r,idx in blocks:
 for j in range(len(counts)): counts[j]+=np.sum(rng.permutation(r)[idx].sum(axis=1)==1229)
print('NULL LP2 23/1229',len(blocks),sum(len(idx) for _,idx in blocks),'mean',counts.mean(),'at_least_one',np.mean(counts>=1),'counts',collections.Counter(counts))
# Focus exact position on Branches page13, F positions, selected targets per prime-sum prefix.
p,t,r=list(page_arrays(9))[5]; f=re.split(r'[.\n]+',t); start=sum(len(seq(x)) for x in f[:4]); q=seq(f[4]); print('FOCUS','start-end',start+1,start+len(q),'F local',(np.flatnonzero(q==0)+1).tolist(),'word lengths',[len(seq(x)) for x in f[4].split('-')],'indexsum',q.sum(),'sum',gp[q].sum(),'distinct',len(set(q)))
# Geometry test as earlier, on LP1 plus solved LP2, using leave-one-section-out plaintext training.
xy=np.array([[1296.931,2866.789],[1527.153,2936.153],[796.941,3105.773],[1479.265,3127.5],[992.5,3166.637]])/[2400,3600]
for i in solved:
 s=raw(i); n=len(s); coords=[]; lens=[];t=np.arange(n)
 for p,txt,r in page_arrays(i):
  im=np.asarray(Image.open(BytesIO(z.read(d[i][0].rsplit('/',1)[0]+'/'+p['filename']))).convert('L').resize((480,720)))
  lines=[len(seq(l)) for l in txt.splitlines() if len(seq(l))];lens.append(len(r));edges=np.linspace(72,648,len(lines)+1).astype(int)
  for l,y0,y1 in zip(lines,edges[:-1],edges[1:]):
   yy,xx=np.where(im[y0:y1,48:432]<100); coords.extend([((xx.mean()+48)/480,(yy.mean()+y0)/720) if len(xx) else (.5,(y0+y1)/1440)]*l)
 coords=np.array(coords); sel=[]
 for reflect in [False,True]:
  q=xy.copy();q[:,1]=1-q[:,1] if reflect else q[:,1];near=((coords[:,None,:]-q[None,:,:])**2).sum(2).argmin(1);sel.extend([near%2,(q[near,0]>.5).astype(int)])
 sel.extend([(coords[:,0]>.5).astype(int),(coords[:,1]>.5).astype(int)])
 K=[]
 for b in sel:
  for u,v in [(13,17),(174,464),(29,41),(17,41),(13,82)]:
   for flip in [0,1]:
    b2=b^flip
    for local in [False,True]:
     j=np.where(b2,np.cumsum(b2)-1,np.cumsum(1-b2)-1) if local else t
     for sign in [-1,1]: K.append(sign*(ps[np.where(b2,v-1,u-1)+j]-1)%29)
 K=np.unique(K,axis=0); c=np.ones((29,29))
 for h in solved:
  if h!=i:
   v=decode(h);np.add.at(c,(v[:-1],v[1:]),1)
 log=np.log(c/c.sum(1,keepdims=True))
 def score(v):return log[v[...,:-1],v[...,1:]].mean(-1)
 cand=(K+s)%29;sc=score(cand); best=sc.argmax();hits=0
 for _ in range(199):
  x=s.copy();off=0
  for l in lens:
   ids=np.arange(off,off+l);ids=ids[s[ids]!=0];x[ids]=rng.permutation(s[ids]);off+=l
  hits+=score((K+x)%29).max()>=sc[best]
 print('GEOM',i,'n',n,'models',len(K),'raw',round(float(score(s)),4),'correct',round(float(score(decode(i))),4),'best',round(float(sc[best]),4),'controls',hits,'/199','exact',np.any(np.all(cand==decode(i),axis=1)))
