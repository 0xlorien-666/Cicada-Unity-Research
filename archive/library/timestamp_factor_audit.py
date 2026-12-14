from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from datetime import datetime,timezone
from itertools import permutations
T=1325734783; U=845145127; M=1595277641; S=T+380; C=1294272797
Q=[11,17,21,25,41,44]
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
print('timestamp factor channels')
for n in [T,U,M,S,380,T-10270,367]:
 f=sp.factorint(n); idx=[int(sp.primepi(p)) for p,e in f.items() for _ in range(e)];print(n,dict(f),'indices',idx,'sum',sum(idx),'mod29',n%29,'mod1033',n%1033,'mod3301',n%3301)
print('actual fold checksums',[(p,len(P[p]),int(gp[P[p]].sum())) for p in Q]);print('shared',int(gp[P[11][:212]].sum()),int(gp[P[17][-212:]].sum()))
# All exact common prefix/suffix sums, check residue timestamp and optional complement.
E=[]
for p,q in permutations(Q,2):
 x=np.cumsum(gp[P[p]]);y=np.cumsum(gp[P[q][::-1]]); 
 for j in np.flatnonzero(x==y): E.append((p,q,int(j+1),int(x[j]),int(x[-1]-x[j]),int(y[-1]-y[j])))
print('all equal folded prefix sums',len(E),'distinct sums',len({e[3] for e in E}),'timestamp residue matches', [e for e in E if (T-e[3])%3301==0]);print('all match sums',E)
# controls on same archive, with F fixed and page compositions preserved.
rng=np.random.default_rng(3301); B=4999;sh={}
for p in Q:
 v=gp[P[p]]; ids=np.flatnonzero(v!=2);w=np.tile(v,(B,1));w[:,ids]=v[ids][np.argsort(rng.random((B,len(ids))),axis=1)];sh[p]=w
cnt=np.zeros(B,int); target=np.zeros(B,int); eq=np.zeros(B,int)
for p,q in permutations(Q,2):
 x=np.cumsum(sh[p],axis=1);y=np.cumsum(sh[q][:,::-1],axis=1);m=x==y;eq+=m.sum(1);mm=m&((T-x)%3301==0);cnt+=mm.sum(1);target+=(mm&((x[:,-1,None]-x==3301)|(y[:,-1,None]-y==3301))).sum(1)
print('control residue match any',sum(cnt>0),'with 3301 complement',sum(target>0),'mean equal sums',eq.mean(),'B',B)
# Count nearby timestamps with same factor-index sum exactly. Factor with all p <= p259, since larger factor cannot match target.
W=86400; v=np.arange(T-W,T+W+1,dtype=np.int64); r=v.copy(); sums=np.zeros(len(v),dtype=np.int32)
for i,p in enumerate(ps[:259],1):
 ids=np.arange((-int(v[0]))%int(p),len(v),int(p));
 while len(ids):
  r[ids]//=p;sums[ids]+=i;ids=ids[r[ids]%p==0]
hits=v[(r==1)&(sums==259)]; print('nearby seconds count',len(v),'factor-index sum 259',hits.tolist(),'offsets',(hits-T).tolist())
# Broad target family control: Wing 7 prime-sentence indices, all timestamp offsets same factor-sum test.
wing=raw(12); t=''.join(p['text'] for p in d[12][1]['pages']); ws=[int(gp[seq(s)].sum()) for s in re.split(r'\.+',t) if len(seq(s))]; wi=[int(sp.primepi(s)) for s in ws if sp.isprime(s)]; print('wing prime sums',[(s,int(sp.primepi(s))) for s in ws if sp.isprime(s)])
# compute exact factor-index sums for nearby window up to max target, without expensive primepi on large factors
r=v.copy(); sums=np.zeros(len(v),dtype=np.int32)
for i,p in enumerate(ps[:max(wi)],1):
 ids=np.arange((-int(v[0]))%int(p),len(v),int(p));
 while len(ids):
  r[ids]//=p;sums[ids]+=i;ids=ids[r[ids]%p==0]
print('nearby any wing index hits',int(np.sum((r==1)&np.isin(sums,wi))),'by index',[(i,int(np.sum((r==1)&(sums==i)))) for i in wi])
# fixed numerical keys derived from verified factor values, indices and totients. Holdout across first/second half per art section.
keys=[]
for n in [T,U,M,S]:
 f=sp.factorint(n); fs=[int(p) for p,e in f.items() for _ in range(e)]
 for label,k in [('factor',fs),('index',[int(sp.primepi(p)) for p in fs]),('totient',[p-1 for p in fs])]:
  for perm in sorted(set(permutations(k))):keys.append((n,label,perm))
K=np.array([np.resize(np.array(k)%29, max(len(raw(i)) for i in range(7,16))) for _,_,k in keys]);K=np.concatenate([K,-K])%29
c=np.ones((29,29))
for i in solved:
 x=decode(i);np.add.at(c,(x[:-1],x[1:]),1)
log=np.log(c/c.sum(1,keepdims=True))
def score(x):return log[x[...,:-1],x[...,1:]].mean(-1)
print('key models',len(K))
for i in range(7,16):
 x=raw(i); mid=len(x)//2; k=K[:,:len(x)];
 def ev(k):
  y=(x+k)%29;j=int(score(y[:,:mid]).argmax());return float(score(y[j,mid:])),j
 obs,j=ev(k); null=[ev(rng.permutation(29)[k])[0] for _ in range(99)]
 print('holdout',i,'winner',keys[j%len(keys)],'sign',1 if j<len(keys) else -1,'score',round(obs,5),'baseline',round(float(score(x[mid:])),5),'null >=',sum(v>=obs for v in null),'/99')
