from pathlib import Path
import numpy as np,re,hashlib,zipfile
from collections import deque,Counter
from sympy import primerange,Matrix
import textblob,pandas as pd
R=Path(__file__).parent;p=29
A=np.array([[11,12,28],[3,24,10],[11,27,23]],dtype=np.int32);B=np.array([[0,10,6],[25,9,11],[6,6,20]],dtype=np.int32);C=A@B%p;D=-3*C%p;I=np.eye(3,dtype=np.int32)
inv=lambda m:np.array(Matrix(m).inv_mod(p)).astype(np.int32)
def order(m,projective=False):
 cur=I.copy()
 for k in range(1,24389):
  cur=cur@m%p
  if (cur[0,0]!=0 and np.array_equal(cur,cur[0,0]*I)) if projective else np.array_equal(cur,I):return k
print('AB',C.tolist(),'BA',(B@A%p).tolist(),'conjugate',np.array_equal(inv(A)@C@A%p,B@A%p))
K=A@B@inv(A)@inv(B)%p
print('commutator',K.tolist(),'orders',order(K),order(K,True))
for title,m in [('A',A),('B',B),('AB',C),('BA',B@A%p),('AAB',A@C%p),('ABB',C@B%p),('AB inverse',A@inv(B)%p),('lift',D)]:print(title,'orders',order(m),order(m,True),'det',int(Matrix(m).det())%p)
start=(1,0,0);q=deque([start]);dist={start:0}
while q:
 v=q.popleft()
 for m in (A,B):
  w=tuple(int(t) for t in m@v%p)
  if w not in dist:dist[w]=dist[v]+1;q.append(w)
print('A/B forward orbit',len(dist),'maximum shortest word length',max(dist.values()),'distance histogram',sorted(Counter(dist.values()).items()))
alphabet='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';GP=np.array(list(primerange(2,110)))
raw=(R/'wing_recurrence_source.txt').read_text();pages=re.findall(r'#(\d+)\n([^#]+)',raw);x=[];edges=[];words=[];cuts=[0];pageid=[];prev=False;wordstart=0
for page,s in pages:
 for ch in s.replace('\n',''):
  if ch in alphabet:
   if prev:edges.append(len(x)-1)
   else:wordstart=len(x)
   x.append(alphabet.index(ch));pageid.append(int(page));prev=True
  else:
   if prev:words.append((wordstart,len(x)))
   prev=False
   if ch=='.' and len(x)>cuts[-1]:cuts.append(len(x))
 if prev:words.append((wordstart,len(x)))
 prev=False
x=np.array(x,dtype=np.int32);pageid=np.array(pageid);edges=np.array(edges);cuts=np.array(cuts);assert len(x)==1433 and GP[x].sum()==74431
print('source SHA256',hashlib.sha256(raw.encode()).hexdigest(),'runes',len(x),'sum',GP[x].sum())
L=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','NG','OE','D','A','AE','Y','IA','EA'];mp={s.lower():i for i,s in enumerate(L)};mp.update(k=5,q=5,v=1,z=15)
def enc(s):
 out=[];i=0
 while i<len(s):
  ch=s[i:i+2] if s[i:i+2] in mp else s[i];i+=len(ch)
  if ch in mp:out.append(mp[ch])
 return np.array(out,int)
counts=np.ones((29,29))*10;dictionary=set()
for l in next(Path(textblob.__file__).parent.rglob('en-spelling.txt')).read_text().splitlines():
 a=l.split()
 if len(a)==2 and a[1].isdigit():
  v=enc(a[0]);np.add.at(counts,(v[:-1],v[1:]),int(a[1]));dictionary.add(tuple(v))
log=np.log2(counts/counts.sum(1,keepdims=True)*29).astype(np.float32)
seeds=np.indices((29,29,29),dtype=np.int32).reshape(3,-1).T[1:];tr=edges[edges+1<780];te=edges[edges>=780]
def rowmap(schedule):
 cur=I.copy();rows=[]
 for m in schedule:rows.append(cur[0].copy());cur=m@cur%p
 return np.array(rows,dtype=np.int32)
def choose(flag):return np.where(np.asarray(flag)[:,None,None],B,A)
n=len(x);i=np.arange(n);f=x==0;sentence=np.searchsorted(cuts[1:],i,side='right');page=pageid-pageid[0];toggles=np.cumsum(f)-f
schedules={'constant A':np.repeat(A[None],n,0),'constant B':np.repeat(B[None],n,0),'constant AB':np.repeat(C[None],n,0),'constant lift':np.repeat(D[None],n,0),'alternate AB':choose(i%2),'alternate BA':choose(1-i%2),'F toggles':choose(toggles%2),'F pulse':choose(f),'sentence toggles':choose(sentence%2),'page toggles':choose(page%2),'periodic AAB':choose(i%3==2)}
def hits(y):return [(sum(tuple(y[i:j]) in dictionary for i,j in words if j-i>=3 and (j<=780 if k==0 else i>=780)),sum(j-i>=3 and (j<=780 if k==0 else i>=780) for i,j in words)) for k in [0,1]]
print('raw scores',float(log[x[tr],x[tr+1]].mean()),float(log[x[te],x[te+1]].mean()),'dictionary',hits(x));results=[]
for name,sch in schedules.items():
 rows=rowmap(sch);stats=[]
 for st in range(0,len(seeds),512):
  k=seeds[st:st+512]@rows.T%p;y=(x-k)%p
  stats.append(np.column_stack([log[y[:,tr],y[:,tr+1]].mean(1),log[y[:,te],y[:,te+1]].mean(1)]))
 stats=np.concatenate(stats);j=int(stats[:,0].argmax());y=(x-seeds[j]@rows.T)%p
 result=(float(stats[j,0]),name,seeds[j].tolist(),float(stats[j,1]),float(np.mean(stats[:,1]<=stats[j,1])),hits(y));results.append(result);print('switch audit',result,flush=True)
print('overall training winner',max(results));print('configurations',len(results)*len(seeds))
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as z:d=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos'])
c=d[d.page==56].rune.to_numpy();assert len(c)==85 and c[56]==0;c=np.delete(c,56);k=(np.array(list(primerange(2,1000)))[:84]-1)%p;plain=(c-k)%p
rows=rowmap(choose(np.arange(84)%2));true=np.array([7,23,15]);syn=(plain+true@rows.T)%p
for label,ct in [('synthetic switching',syn),('actual p56',c)]:
 y=(ct-seeds@rows.T)%p;score=log[y[:,:41],y[:,1:42]].mean(1);j=int(score.argmax());print(label,'best train seed',seeds[j].tolist(),'exact matches',int(sum(y[j]==plain)),'heldout matches',int(sum(y[j,42:]==plain[42:])),'maximum all matches',int((y==plain).sum(1).max()))
