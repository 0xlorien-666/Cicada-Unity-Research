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

import bisect
for k,v in K.items():
 d=v['data'];x,b=parse(d);y=dec(d,x);title=re.search(r'<([^>]*)>',d['pages'][0]['text']).group(1);n=len(seq(title));titleGP=int(GP[y[:n]].sum());j=bisect.bisect_left(P,titleGP);rank=j+1 if P[j]==titleGP else None
 body=len(y)-n
 hx=''.join(re.findall(r'(?m)^([0-9a-f]{20,})$', '\n'.join(p['text'] for p in d['pages'])))
 print(k,'heading runes',n,'GP',titleGP,'prime rank',rank,'body',body,'last index',body-1,'nonempty hex payload bytes',len(hx)//2 if hx else None,'hex len',len(hx),'matches',{'body':rank==body,'last':rank==body-1,'all':rank==len(y),'hex':bool(hx) and rank==len(hx)//2})
 if k=='016_an_end':
  assert len(hx)==128 and titleGP==311 and rank==64
  print('p56 heading word GP',int(GP[y[:2]].sum()),int(GP[y[2:5]].sum()))
 if k=='017_parable':assert titleGP==449 and rank==87 and body==88
s=U['014_spiral_branches']['data'];q=s['pages'][0];n=len(seq(re.search(r'<([^>]*)>',q['text']).group(1)))
print('p40 heading length',n,'max GP',n*109,'prime256',int(P[255]),'minimum runes required',(int(P[255])+108)//109)
print('p49/50/51 immediate nonempty marked heading counts',[(p['number'],[len(seq(a)) for a in re.findall(r'<([^>]*)>',p['text']) if len(seq(a))]) for p in s['pages'] if p['number'] in (49,50,51)])
