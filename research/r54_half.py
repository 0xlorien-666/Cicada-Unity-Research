import sys,json,hashlib,math,re
from pathlib import Path
from collections import defaultdict
import numpy as np
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
GP=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
P=np.array([i for i in range(2,20000) if all(i%d for d in range(2,math.isqrt(i)+1))])
K=json.loads(Path(sys.argv[1]).read_text());U=json.loads(Path(sys.argv[2]).read_text())
assert U['010_mobius']['sha']=='7f1c54d7b55f7f7043a250f86f3225d7cf571b1a' and K['017_parable']['sha']=='8d198f9407c29647ea9a789850c910037377a82c'
seq=lambda txt:np.array([A.index(c) for c in txt if c in A],dtype=int)
def parse(d):
 txt=''.join(p['text'] for p in d['pages']);x=seq(txt);b={0,len(x)};j=0
 for c in txt:
  if c in A:j+=1
  elif c in '-.':b.add(j)
 return x,np.array(sorted(b))
def dec(d,x):
 x=x.copy()
 for tr in d['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False;t=tr['type']
  if t=='AtbashTransformer':x=28-x
  elif t=='ShiftTransformer':x=(x+tr['shift'])%29
  elif t=='VigenereTransformer':x[m]=(x[m]-np.resize(seq(tr['key']),m.sum()))%29
  elif t=='TotientPrimeTransformer':x[m]=(x[m]-P[:m.sum()]+1)%29
  else:raise ValueError(t)
 return x
data=[[],[],[]]
for k,v in K.items():
 d=v['data'];x,b=parse(d);data[0].append((k,GP[dec(d,x)],b));data[1].append((k,GP[x],b))
for k,v in U.items():
 x,b=parse(v['data']);data[2].append((k,GP[x],b))
print('rune totals',[(len(v),sum(len(x) for _,x,_ in v)) for v in data],flush=True)
sq=Path(sys.argv[3]).read_bytes();assert hashlib.sha1(f'blob {len(sq)}\0'.encode()+sq).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
S=[np.array([[int(x) for x in l.split()] for l in p.strip().splitlines()]) for p in re.split(r'\r?\n\s*\r?\n',sq.decode().strip())]
def prep(x,b):
 c=np.r_[0,x.cumsum()];last=c[-1]
 av=np.zeros(last+1,dtype=bool);av[c]=True
 bw=np.zeros(last+1,dtype=bool);bw[c[b]]=True
 ix=np.full(last+1,-1,dtype=int);ix[c]=np.arange(len(c))
 return c,av,bw,ix
def hit(pre,b,w,strict):
 c,av,bw,ix=pre;good=bw if strict else av
 start=c[b] if strict else c;end=c[-1]
 n=0
 for shift in np.cumsum(w):
  start=start[start+shift<=end]
  start=start[good[start+shift]]
  if not len(start):return n,old if n else np.array([],int)
  n+=1;old=start
 return n,start

pats={}
for nm,s in zip(('Instruction','Audio','Wisdom'),S):
 for label,q in [('main',s.diagonal()),('anti',s[:,::-1].diagonal())]:
  assert np.array_equal(q,q[::-1])
  t=q[:(len(q)+1)//2]
  for rev in (0,1):pats.setdefault(tuple(t[::1-2*rev]),(nm,label,rev))
print('half diagonal patterns',pats,flush=True)
def evaluate(groups,details=False):
 out=np.zeros((3,2),int);found=[]
 for i,g in enumerate(groups):
  for k,x,b in g:
   pre=prep(x,b)
   for w,l in pats.items():
    for strict in (0,1):
     n,starts=hit(pre,b,w,bool(strict))
     if n==len(w):
      out[i,strict]+=len(starts)
      if details and strict:
       for v in starts:
        cuts=[int(pre[3][v+u]) for u in np.r_[0,np.cumsum(w)]]
        found.append((i,k,l,tuple(map(int,w)),cuts))
 if details:print('strict matches',found,flush=True)
 return out,found
obs,found=evaluate(data,True);print('actual unrestricted/strict hit counts',obs.tolist(),flush=True)
# check the actual source segments and corresponding solved values
for gi,name,l,w,cuts in found:
 if gi==1:
  row=next((k,x,b) for k,x,b in data[0] if k==name)
  print('corresponding known plaintext GP segment totals',(name,l),[int(row[1][a:b].sum()) for a,b in zip(cuts,cuts[1:])],flush=True)
  print('source segment lengths',np.diff(cuts).tolist(),flush=True)
rng=np.random.default_rng(3301);null=[]
for i in range(999):
 shifts={k:int(rng.integers(1,len(x))) for k,x,b in data[0]+data[2]}
 g=[[(k,np.roll(x,shifts[k]),b) for k,x,b in group] for group in data]
 null.append(evaluate(g)[0])
 if (i+1)%200==0: print('rotations',i+1,flush=True)
z=np.array(null);print('null means',z.mean(axis=0).tolist(),'tails',((1+(z>=obs).sum(axis=0))/1000).tolist(),'pooled strict tail',(1+(z[:,:,1].sum(axis=1)>=obs[:,1].sum()).sum())/1000,flush=True)
