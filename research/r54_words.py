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

from collections import Counter
T="F U TH O R C G W H N I J EO P X S T B E M L ING OE D A AE Y IA EA".split()
targets=[174,185,464]
def extract(data,decode):
 total=Counter();hits={n:Counter() for n in targets};loc={n:[] for n in targets}
 for k,v in data.items():
  d=v['data'];x,b=parse(d);x=dec(d,x) if decode else x
  for a,z in zip(b,b[1:]):
   q=tuple(map(int,x[a:z]));total[q]+=1;n=int(GP[list(q)].sum())
   if n in hits:
    hits[n][q]+=1;loc[n].append((k,int(a),int(z)))
 print('unique words',len(total),'occurrences',sum(total.values()))
 for n in targets:
  print('target',n,'distinct',len(hits[n]),'occurs',sum(hits[n].values()),'words',[(''.join(T[i] for i in q),f) for q,f in hits[n].items()] if decode else None,'locations',loc[n][:25])
extract(K,True)
print('unsolved raw')
extract(U,False)
ref=json.loads(Path(sys.argv[3]).read_text());print('reference confirmation')
for n in targets:
 h=Counter()
 for name,v in ref.items():
  b=v['content'].encode();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==v['sha']
  for w in re.findall('['+A+']+',v['content']):
   q=tuple(A.index(c) for c in w)
   if int(GP[list(q)].sum())==n:h[q]+=1
 print(n,'distinct',len(h),'occurs',sum(h.values()),[(''.join(T[i] for i in q),f) for q,f in h.items()])
