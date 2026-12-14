import numpy as np, zipfile,json, re
from pathlib import Path
from sympy import primerange
from collections import Counter
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
D=[json.loads(z.read(n)) for n in sorted(z.namelist()) if n.endswith('section.json')]
P=np.array(list(primerange(2,50000)))
rng=np.random.default_rng(33012829)
def parse(s):
 # Split at printed separators and heading edges; line wrap is not a boundary. Page breaks treated as boundaries only for this test.
 a=[]; words=[]; page=[]
 for j,p in enumerate(D[s]['pages']):
  st=len(a)
  for ch in p['text']+'-':
   if ch in A: a.append(A.index(ch))
   elif ch in '-.<>':
    if len(a)>st:words.append(np.arange(st,len(a)));page.append(j);st=len(a)
 return np.array(a),words,np.array(page)
def dec(s):
 x,w,p=parse(s)
 for tr in D[s]['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False;t=tr['type']
  if t=='AtbashTransformer':x=28-x
  elif t=='ShiftTransformer':x=(x+tr['shift'])%29
  elif t=='VigenereTransformer':x[m]=(x[m]-np.resize([A.index(c) for c in tr['key']],m.sum()))%29
  elif t=='TotientPrimeTransformer':x[m]=(x[m]-P[:m.sum()]+1)%29
 return x,w,p
# Canonical digit hypothesis: on numbers with at least two digits, most significant digit cannot be zero.
# Four mappings fixed: raw 29 digits; linear movement (d-1), complemented movement (28-d), logarithm base -2 (exponent 0 when d=1, exponent 27 when d=14).
# Test two orientations (leading/trailing), incoming transition convention. No transition across page starts.
logs={pow(27,k,29):k for k in range(28)}
print('Log exponent 27 corresponds to',pow(27,27,29))
recs=[]; B=10000
for s in range(7,16):
 x,w,pg=parse(s);d=np.r_[-1,np.diff(x)%29];groups=[]
 for p in np.unique(pg):
  ww=[v for v,k in zip(w,pg) if k==p]; pos=np.concatenate(ww);d[pos[0]]=-1
  sel=[v for v in ww if len(v)>=2 and v[0]!=pos[0]]
  first=np.array([v[0] for v in sel],int);last=np.array([v[-1] for v in sel],int)
  if len(first):groups.append((pos,first,last))
 recs.append((x,d,w,pg,groups))
# no-cross-page transition is omitted at all rotations by rotating only valid positions.
labels=['raw29: leading 0','raw29: trailing 0','linear/log: leading 1','linear/log: trailing 1','complement: leading 28','complement: trailing 28','reverse log: leading 14','reverse log: trailing 14']
# log exponent 27 actually pow(27,27,29)=14.
obs=np.zeros(8,int);tot=np.zeros(8,int);sim=np.zeros((B,8),int)
sec=[]
for s,(x,d,w,pg,groups) in enumerate(recs,7):
 o=np.zeros(8,int);n=np.zeros(8,int)
 for pos,f,l in groups:
  pos=pos[1:];f=f-pos[0];l=l-pos[0]; L=len(pos);sh=rng.integers(0,L,B)
  for j,(v,zero) in enumerate([(x,0),(d,1),(d,28),(d,14)]):
   hit=v[pos]==zero
   for e,ids in enumerate([f,l]):
    i=2*j+e;o[i]+=sum(hit[ids]);n[i]+=len(ids);sim[:,i]+=hit[(ids[None,:]+sh[:,None])%L].sum(1)
 obs+=o;tot+=n;sec.append(o)
print('canonical zero counts: observed, opportunities, null mean, one-sided lower p')
for i,label in enumerate(labels):print(label,obs[i],tot[i],round(sim[:,i].mean(),2),round((1+sum(sim[:,i]<=obs[i]))/(B+1),5))
mean=sim.mean(0);sd=sim.std(0);z=(mean-obs)/sd;null=(mean-sim)/sd;print('family-wise p', (1+sum(null.max(1)>=z.max()))/(B+1),'best',labels[z.argmax()]);print('section counts',sec)
# Test literal per-word radix inversion: treat each printed word as minimal base28 integer, map to base29.
# Two boundary conventions: incoming differential (one digit per rune), and internal differential only.
train=Counter();bc=np.ones((29,29));
for s in range(7):
 x,w,_=dec(s)
 for v in w:
  t=x[v];train[tuple(t)]+=1;np.add.at(bc,(t[:-1],t[1:]),1)
logL=np.log(bc/bc.sum(1,keepdims=True))
def number(a,b):
 n=0
 for k in a:n=n*b+int(k)
 return n
def digits(n,b):
 if not n:return np.array([0])
 a=[]
 while n:n,r=divmod(n,b);a.append(r)
 return np.array(a[::-1])
def getwords(x,w,pg,mode):
 d=np.r_[-1,np.diff(x)%29];res=[]
 for j,v in enumerate(w):
  if len(v)<3 or j==0 or pg[j]!=pg[j-1]:continue
  dd=d[v] if mode==0 else d[v[1:]]
  if len(dd)>=2 and np.all(dd>0):res.append(dd)
 return res
def transform(dd,orientation,log):
 q=np.array([logs[i] for i in dd]) if log else dd-1
 if orientation&1:q=q[::-1]
 if orientation&2:q=27-q
 return digits(number(q,28),29)
def measures(words):
 match=sum(len(t)>=3 and tuple(t) in train for t in words);n=sum(len(t)>=3 for t in words)
 scores=[logL[t[:-1],t[1:]] for t in words if len(t)>=2]
 return np.array([match/max(n,1),np.concatenate(scores).mean() if scores else -100])
# Known-message exact recovery for canonical conversion, using actual held-out solved words with nonzero first digits.
ctrl=[]
for s in [16,17]:
 x,w,pg=dec(s)
 for v in w:
  t=x[v]
  if len(t)>=3 and t[0]!=0:
   d=digits(number(t,29),28)+1;assert np.array_equal(transform(d,0,False),t);ctrl.append(t)
print('positive controls exact',len(ctrl),'LP2 heldout metrics',measures(ctrl).tolist())
# Use same set of eligible words for each orientation; shuffle digits within each word, preserving length & composition.
for mode in [0,1]:
 ww=[q for x,d,w,pg,g in recs for q in getwords(x,w,pg,mode)]
 configs=[(k,l) for k in range(4) for l in [False,True]]
 ob=np.array([measures([transform(q,k,l) for q in ww]) for k,l in configs]); print('mode',mode,'eligible words',len(ww),'observed',ob.tolist())
 # 200 controls for all 8 configurations, to account for selection. Small sample adequate for null result.
 sim2=[]
 for b in range(200):
  r=[rng.permutation(q) for q in ww];sim2.append([measures([transform(q,k,l) for q in r]) for k,l in configs])
 sim2=np.array(sim2);print('mode',mode,'best dictionary fraction',ob[:,0].max(),'best bigram',ob[:,1].max(),'null median max',np.median(sim2.max(1),0),'family p', (1+(sim2.max(1)>=ob.max(0)).sum(0))/201)
