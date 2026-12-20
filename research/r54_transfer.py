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

from collections import defaultdict,Counter
ref=json.loads(Path(sys.argv[3]).read_text())
D=defaultdict(set);T="F U TH O R C G W H N I J EO P X S T B E M L ING OE D A AE Y IA EA".split()
for n,r in ref.items():
 b=r['content'].encode();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==r['sha']
 for w in re.findall('['+A+']+',r['content']):
  if len(w)==3:q=tuple(A.index(c) for c in w);D[(int(GP[list(q)].sum()),sum(q))].add(q)
for lab,group in [('unsolved',U),('known decoded',K)]:
 count=Counter()
 for name,v in group.items():
  d=v['data'];x,b=parse(d);x=dec(d,x) if lab=='known decoded' else x
  for l,m,r in zip(b,b[1:],b[2:]):
   if m-l==3 and r-m==3:
    count['3+3']+=1;p=x[l:m];q=x[m:r];a=int(GP[p].sum());z=int(GP[q].sum());i=int(p.sum());j=int(q.sum())
    if a==z:
     count['equal GP']+=1
     if abs(i-j)==2:
      count['equalGP delta2']+=1
      cand=D[(a,(i+j)//2)]
      if len(cand)==1:count['unique dictionary']+=1
      print(lab,name,'cuts',[int(l),int(m),int(r)],'GP',a,'index',i,j,'dictionary',[''.join(T[v] for v in w) for w in sorted(cand)])
 print(lab,dict(count))
