import sys,re,json,hashlib,math
from pathlib import Path
import numpy as np
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
u=json.loads(Path(sys.argv[1]).read_text())['010_mobius']
assert u['sha']=='7f1c54d7b55f7f7043a250f86f3225d7cf571b1a'
d=u['data'];r=[];word=True
for pg in d['pages']:
 local=0
 for ln,l in enumerate(pg['text'].splitlines(),1):
  j=0
  for c in l:
   if c in A:
    local+=1;j+=1;r.append((pg['number'],local,ln,j,j==1,word,local==1,A.index(c)));word=False
   elif c in '-.':word=True
r=np.array(r)[9:];assert len(r)==1894 and tuple(r[184,:2])==(16,35)
# exactly source physical grid from R48, rank matrix (grid entries read spiral)
G=np.array([[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]])
pr=[i for i in range(2,10001) if all(i%d for d in range(2,math.isqrt(i)+1))]
fib=[0,1]
for _ in range(15):fib.append(fib[-1]+fib[-2])
rr=np.array([k+1 for k in fib[:2]+fib[3:]]);gg=[abs(3301-pr[k-1]) for k in rr]
R=np.vectorize(dict(zip(gg,rr)).__getitem__)(G);assert R[1,1]==1 and G[1,1]==3299
print('grid rank matrix',R.tolist())
for lab,n in [('1103',185),('1033',174),('Wisdom span320',145),('3299',463),('3301',464),('next after 464',465)]:
 print(lab,n,'page local line offset line word page',r[n-1,:7].tolist())
features=r[:,4:7].astype(bool)
def family(sets,features):
 obs=np.array([features[s-1].sum(axis=0) for s in sets])
 null=np.array([[features[(s-1+k)%len(features)].sum(axis=0) for s in sets] for k in range(len(features))])
 mu=null.mean(axis=0);sd=null.std(axis=0);z=(obs-mu)/np.where(sd>0,sd,np.inf);nz=(null-mu)/np.where(sd>0,sd,np.inf)
 return obs,mu,(null>=obs).mean(axis=0),(nz.max(axis=(1,2))>=z.max()).mean()
ends=np.arange(29,465,29);starts=np.arange(1,465,29)[1:];nexts=ends[:-1]+1 # same as starts, do not double-count
sets=[ends,starts]
o,mu,p,t=family(sets,features[:464]);print('fixed 29-grid boundaries end/start',o.tolist(),'null mean',mu.tolist(),'tails',p.tolist(),'family',float(t))
for a in ends: print('endpoint',int(a),'prime',pr[a-1],'physical',r[a-1,:7].tolist())
for lab,ids in [('main diagonal',[1,6,11,16]),('other diagonal',[4,7,10,13])]:
 a=np.array(ids)*29;print(lab,'ranks',a.tolist(),'primes',[pr[i-1] for i in a],'boundaries',features[a-1].sum(axis=0).tolist())
b=Path(sys.argv[2]).read_bytes();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
S=[np.array([[int(x) for x in l.split()] for l in p.strip().splitlines()]) for p in re.split(r'\r?\n\s*\r?\n',b.decode().strip())]
sets=[np.unique(465-s[(s>0)&(s<=464)]) for s in S]
o,mu,p,t=family(sets,features);print('square address sets',[(len(s),s.tolist()) for s in sets]);print('square boundary counts',o.tolist(),'means',mu.tolist(),'tails',p.tolist(),'family',float(t))
for i,s in enumerate(sets):
 for j in s[features[s-1,0]]:print('line hit',i,int(465-j),int(j),r[j-1,:4].tolist())
# extra cut at 464 and after; exact address vs cut, no rune values used.
print('first 464 body metadata runes by page',[(int(p),int(np.sum(r[:464,0]==p))) for p in np.unique(r[:464,0])])
