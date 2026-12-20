import json,sys,itertools,collections
from pathlib import Path
import numpy as np
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
G=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
end=np.array([18,9,23]);assert G[end].sum()==185 and end.sum()==50
U=json.loads(Path(sys.argv[1]).read_text());d=U['009_branches']['data'];x=[];b={0}
for p in d['pages']:
 for c in p['text']:
  if c in A:x.append(A.index(c))
  elif c in '-.':b.add(len(x))
b.add(len(x));b=sorted(b);x=np.array(x)
a=x[1030:1033];z=x[1033:1036];assert list(a)==[26,4,19] and list(z)==[22,9,20]
Q=np.array(list(itertools.product(range(29),repeat=3)));v=Q[G[Q].sum(axis=1)==185];vv=v[v.sum(axis=1)==50];ms=sorted(set(tuple(sorted(q)) for q in vv))
print('GP185 triples',len(v),'with index50',len(vv),'distinct multisets',len(ms),ms)
print('end present',any(np.array_equal(q,end) for q in vv))
ref=json.loads(Path(sys.argv[2]).read_text());dictionary=collections.Counter()
import re,hashlib
for n,r in ref.items():
 raw=r['content'].encode();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==r['sha']
 for w in re.findall('['+A+']+',r['content']):dictionary[tuple(A.index(c) for c in w)]+=1
print('dictionary hits',[(tuple(map(int,q)),dictionary[tuple(q)]) for q in vv if tuple(q) in dictionary])
n=[0,0,0]
for p in itertools.permutations(z):
 p=np.array(p);tot=a+p;v=G[a]+G[p];n[0]+=sorted(tot.tolist())==sorted(2*end);n[1]+=sorted((tot*15%29).tolist())==sorted(end);n[2]+=sorted(v.tolist())==sorted(2*G[end])
print('permutation componentwise midpoint matches integer index/mod29 index/integer GP',n)
h=[]
for l,r in zip(b,b[1:]):
 q=x[l:r]
 if len(q)==3 and G[q].sum()==185:h.append((l,int(q.sum()),q.tolist()))
print('Roots 3-rune GP185 groups',h)
matching=sum(i!=j and h[i][1]+h[j][1]==100 for i in range(len(h)) for j in range(len(h)))
M=sum(r-l==3 for l,r in zip(b,b[1:]));print('conditional both checks at fixed 3+3 location',matching,'ordered hit pairs of',M*(M-1),'exact probability',matching/(M*(M-1)))
