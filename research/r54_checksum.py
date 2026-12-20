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
patterns=[{},{}]
for nm,s in zip(('Instruction','Audio','Wisdom'),S):
 q=[]
 for i in range(len(s)):q.extend([(f'row{i+1}',s[i]),(f'col{i+1}',s[:,i])])
 q.extend([('main_diag',s.diagonal()),('anti_diag',s[:,::-1].diagonal())])
 for label,w in q:
  for rev in (0,1):patterns[0].setdefault(tuple(w[::1-2*rev]),(nm,label,rev))
 for a in range(4):
  for reflect in (0,1):
   z=np.rot90(s,a);z=z[:,::-1] if reflect else z
   patterns[1].setdefault(tuple(z.ravel()),(nm,'flatten',a,reflect))
print('distinct patterns',[len(p) for p in patterns],'line lengths',dict((n,sum(len(k)==n for k in patterns[0])) for n in (5,7)),flush=True)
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
# independent positive calibration (exact p57 known plaintext body)
_,x,b=data[0][-1];pre=prep(x,b);n,a=hit(pre,b,[1259,1031,1229],True)
print('independent parable calibration',n,'starts',pre[3][a].tolist(),'cuts',[pre[3][a+q].tolist() for q in np.cumsum([1259,1031,1229])],flush=True)
assert n==3 and 7 in pre[3][a]
def evaluate(groups,detail=False):
 stats=np.zeros((3,2,2,3),dtype=int);info=defaultdict(list)
 for gi,group in enumerate(groups):
  for name,x,b in group:
   pre=prep(x,b)
   for fi,pats in enumerate(patterns):
    for w,label in pats.items():
     for si in (0,1):
      n,starts=hit(pre,b,w,bool(si))
      z=stats[gi,fi,si];z[2]+=len(starts) if n==len(w) else 0
      if n>z[0]:z[0]=n;z[1]=len(starts)
      elif n==z[0]:z[1]+=len(starts)
      if detail and n>=3:
       for v in starts:
        cuts=[int(pre[3][v+q]) for q in np.r_[0,np.cumsum(w[:n])]]
        info[(gi,fi,si)].append((name,label,n,cuts,tuple(map(int,w[:n]))))
 if detail:
  for key,ss in sorted(info.items()):
   mx=stats[key][0];matches=[s for s in ss if s[2]==mx];print('max chains group/family/strict',key,'count',len(matches),'first10',matches[:10],flush=True)
 return stats
obs=evaluate(data,True);print('observed [max_prefix, count_at_max, full_hits]',obs.tolist(),flush=True)
# use exact max prefix statistic for each group/family/strict, combine lexicographically max length and count
rng=np.random.default_rng(3301);null=[]
for i in range(99):
 g=[[(k,np.roll(x,int(rng.integers(1,len(x)))),b) for k,x,b in group] for group in data]
 null.append(evaluate(g))
 if (i+1)%20==0:print('rotations',i+1,flush=True)
null=np.array(null);q=(null[...,0]>obs[...,0])|((null[...,0]==obs[...,0])&(null[...,1]>=obs[...,1]))
print('null means max/count/full',null.mean(axis=0).tolist(),'conditional lex tails',((1+q.sum(axis=0))/100).tolist(),flush=True)
