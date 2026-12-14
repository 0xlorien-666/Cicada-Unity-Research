import zipfile,json,itertools, numpy as np
from sympy import primerange,totient
from pathlib import Path
D=Path(__file__).parent
z=zipfile.ZipFile(D/'cicada5-research.zip'); caps=np.array([x['rune'] for x in json.loads(z.read('cicada5/red/redcaps.json'))]); gp=np.array(list(primerange(1,110)))
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
z=zipfile.ZipFile(D/'recovered/cicada_tools-main.zip'); ns=sorted(x for x in z.namelist() if x.endswith('section.json')); P={p['number']:np.array([a.index(c) for c in p['text'] if c in a],int) for n in ns[7:] for p in json.loads(z.read(n))['pages']}
print('Caps:',caps.tolist()); print('GP rows',gp[caps].reshape(5,5).sum(1));print('GP cols',gp[caps].reshape(5,5).sum(0));print('split totients', [int(totient(int(gp[v].sum()))) for v in (caps[:10],caps[10:])]);print('LP2 final two',gp[caps[-2:]].sum(),caps[-2:].sum())
# The actual two hollow positions are nonadjacent. With unknown origin, 5 masks; all other 2-column masks are comparison.
masks=list(itertools.combinations(range(5),2)); masks.sort(key=lambda t: ((t[1]-t[0])%5 not in (2,3),t)); print('masks',masks)
# Build all 25-symbol schedules by interleaving the 10 LP1 and 15 LP2 caps. Both row and column layouts are allowed.
# Test three value maps (index, prime, prime-1), either sign, all 25 phases, and both traversal directions.
# Collect modular DIFFERENCES within pages; omit first transitions and the oversized cap on p54 (offset 9) plus its successor.
train=[];test=[]; pos=0
for p in range(40,56):
 x=P[p]; i=np.arange(len(x)); good=i>=2
 if p==54: good &= ~np.isin(i,[9,10])
 d=(x-np.roll(x,1))%29 if len(x) else x
 (train if p<50 else test).extend(zip((pos+i[good])%25,d[good]));pos+=len(x)
train=np.array(train);test=np.array(test); print('train/test',len(train),len(test))
bad=np.array([4,6,26,27,28]);
def scoremat(a):
 return np.array([[np.isin((a[a[:,0]==j,1]-k)%29,bad).sum() for k in range(29)] for j in range(25)])
A,B=scoremat(train),scoremat(test)
def getkeys(c,ms):
 kk=[]
 for m in ms:
  other=[i for i in range(5) if i not in m]
  for fillorder in (0,1):
   g=np.empty((5,5),int);g[:,m]=c[:10].reshape((5,2),order='CF'[fillorder]);g[:,other]=c[10:].reshape((5,3),order='CF'[fillorder])
   for t in (g,g.T):
    for v in (t.ravel(),t.ravel()[::-1]):
     for w in (v,gp[v],gp[v]-1):
      for sign in (1,-1):
       kk.extend(np.roll(sign*w,k)%29 for k in range(25))
 return np.array(kk)
def evalkeys(k):
 a=A[np.arange(25),k].sum(1);b=B[np.arange(25),k].sum(1);idx=np.argmin(a);return int(a[idx]),int(b[idx]),int(b.min()),k[idx]
for label,ms in [('observed nonadjacent hollow masks',masks[:5]),('adjacent comparison masks',masks[5:])]:
 k=getkeys(caps,ms);print(label,len(k),'train,heldout,best retrospective,key',evalkeys(k))
# Compare no interleave, actual book-order cap sequence
kk=np.array([np.roll(sign*w,j)%29 for v in (caps,caps[::-1]) for w in (v,gp[v],gp[v]-1) for sign in (1,-1) for j in range(25)]);print('ordinary book order',evalkeys(kk))
# Reproducible null: independently shuffle caps within each book (preserves totals and dot counts), then select on training.
rng=np.random.default_rng(3301); base=evalkeys(getkeys(caps,masks[:5])); n=300; results=[]
for _ in range(n):
 c=np.r_[rng.permutation(caps[:10]),rng.permutation(caps[10:])];results.append(evalkeys(getkeys(c,masks[:5]))[:2])
r=np.array(results);print('null n',n,'train<=actual',int((r[:,0]<=base[0]).sum()),'heldout<=actual',int((r[:,1]<=base[1]).sum()),'means',r.mean(0));print('uniform expected heldout',len(test)*5/29)
