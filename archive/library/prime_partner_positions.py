import zipfile,json,re,collections,itertools
import numpy as np
from sympy import prime,isprime
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; G=[int(prime(i+1)) for i in range(29)]
P={p['number']:p['text'] for n in sorted(x for x in z.namelist() if x.endswith('section.json'))[7:] for p in json.loads(z.read(n))['pages']}
W={}; offset=0; glob={}
for i,t in sorted(P.items()):
 s=t.replace('\n',''); words=[];glob[i]=offset
 for m in re.finditer('['+A+']+',s):
  w=m.group(); k=sum(c in A for c in s[:m.start()]); vals=[G[A.index(c)] for c in w]; words.append((sum(vals),w,k+1,k+len(w),tuple(vals)))
 W[i]=words;offset+=sum(c in A for c in t)
a=[191,239,251]; b=[383,479,503]; codes={v:j+1 for j,v in enumerate(a+b)}
for p in [24,26,29,31,33,40,46]:
 print('page',p,'words',len(W[p]),'global0',glob[p]);
 for j,(v,w,k,l,vals) in enumerate(W[p]):
  if v in codes:print(' ',j+1,v,k,l,'global1',glob[p]+k,glob[p]+l,vals)
# direct and cross pairs adjacent either order (within pages), conditional null preserves page and counts. second null also preserves length.
arr=[np.array([codes.get(x[0],0) for x in w]) for w in W.values()]; lens=[np.array([len(x[1]) for x in w]) for w in W.values()]
def count(x):
 a,b=x[:-1],x[1:]; both=((a>=1)&(a<=3)&(b>=4))|((b>=1)&(b<=3)&(a>=4));return np.sum(both),np.sum(both&(abs(a-b)!=3))
obs=np.sum([count(x) for x in arr],axis=0); print('adjacency direct+cross, cross only',obs)
# only relevant pages can contribute; vectorized 50k draws
rng=np.random.default_rng(383251); R=50000
for lengths in [False,True]:
 total=np.zeros((R,2),int)
 for x,l in zip(arr,lens):
  if not (np.any((x>=1)&(x<=3)) and np.any(x>=4)):continue
  y=np.tile(x,(R,1))
  for group in ([np.arange(len(x))] if not lengths else [np.flatnonzero(l==k) for k in np.unique(l)]):
   if len(group)>1:y[:,group]=x[group][rng.random((R,len(group))).argsort(axis=1)]
  aa,bb=y[:,:-1],y[:,1:]; both=((aa>=1)&(aa<=3)&(bb>=4))|((bb>=1)&(bb<=3)&(aa>=4));total[:,0]+=both.sum(1);total[:,1]+=(both&(abs(aa-bb)!=3)).sum(1)
 print('preserve lengths',lengths,'null means',total.mean(0),'p>=obs',(1+(total>=obs).sum(0))/(R+1))
# anagram within 191 words; count all same-sum groups with >=2 3-rune words, anagram pairs
for v in a+b:
 words=[(p,x) for p,w in W.items() for x in w if x[0]==v]; matches=[]
 for (p,x),(q,y) in itertools.combinations(words,2):
  if sorted(x[1])==sorted(y[1]):matches.append((p,q,x[1],y[1]))
 print('anagrams',v,matches)
# exact comparable count across all prime sums
counts=collections.defaultdict(list)
for p,w in W.items():
 for x in w:
  if len(x[1])==3 and isprime(x[0]):counts[x[0]].append((p,x[1]))
comparisons=hits=0
for v,words in counts.items():
 for (p,x),(q,y) in itertools.combinations(words,2):
  if p==q:continue
  comparisons+=1;hits+=sorted(x)==sorted(y)
print('all 3-rune prime-sum cross-page anagrams',hits,'/',comparisons)
# fixed lag 121, 3-rune words of equal prime sum, within page; compare lengths-preserving shuffle.
rows=[]; obs2=0; all191=[]
for p,w in W.items():
 sub=[x for x in w if len(x[1])==3]; starts={x[2]:j for j,x in enumerate(sub)}; pairs=[(j,starts[x[2]+121]) for j,x in enumerate(sub) if x[2]+121 in starts]; vals=np.array([x[0] if isprime(x[0]) else -1 for x in sub]);
 if not pairs:continue
 u,v=np.array(pairs).T; match=(vals[u]==vals[v])&(vals[u]>=0); obs2+=match.sum();rows.append((vals,u,v));
 for j,k in zip(u[match],v[match]): print('lag121 equal prime sum',p,sub[j][:4],sub[k][:4])
 if p==29:print('p29 lag121 3-rune candidate pairs',len(pairs))
tot=np.zeros(R,int)
for vals,u,v in rows:
 y=vals[rng.random((R,len(vals))).argsort(axis=1)];tot+=((y[:,u]==y[:,v])&(y[:,u]>=0)).sum(1)
print('lag121 all pages equal prime sums observed',obs2,'pairs',sum(len(u) for vals,u,v in rows),'null mean',tot.mean(),'p>=obs',(1+(tot>=obs2).sum())/(R+1))
