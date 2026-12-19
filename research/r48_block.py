import json,sys,numpy as np,collections,math
from pathlib import Path
from numpy.lib.stride_tricks import sliding_window_view
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';known=json.loads(Path(sys.argv[1]).read_text());uns=json.loads(Path(sys.argv[2]).read_text());gp=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]);pr=[]
for n in range(2,10000):
 if all(n%p for p in pr if p*p<=n):pr.append(n)
pr=np.array(pr);seq=lambda t:np.array([A.index(c) for c in t if c in A],int);raw=lambda d:seq(''.join(p['text'] for p in d['pages']))

assert {k:v["sha"] for k,v in known.items()}=={'000_a_warning': '56dd239e9b97477d662a29098f0c3d751ac637b4', '001_welcome': '51c53bdd4370ac769c8861321fa613d19e475028', '002_some_wisdom': 'c895e63c9ada3fac2929e328b7917538f3e6bc08', '003_a_koan': '51734b79fd793318ee94a9102d912c77adaa9edc', '004_the_loss_of_divinity': 'dae2011219c76023326c62e8404ebcb89e618d2e', '005_a_koan': '20b0c1086adbe5758af1dc7b8af04b0b410fc7f0', '006_an_instruction': 'a503d60ebf39540d09bda439cfead92b5ed45e35', '016_an_end': '0a4ce6b2688360ca6b6a58a47488edf13987963f', '017_parable': '8d198f9407c29647ea9a789850c910037377a82c'}
assert {k:v["sha"] for k,v in uns.items()}=={'007_sign_post_cross': '4f4df09248f83d14687da828e802b5767146ac97', '008_spirals': '01741407ad8999c80798a3bf245d817d7e9617c5', '009_branches': 'cbdf9c111c9c2ddeee536f34f9fd679607eaab8d', '010_mobius': '7f1c54d7b55f7f7043a250f86f3225d7cf571b1a', '011_mayfly': 'fd6f4cdbe53ac01640a0a170e4290eabe4ce2d27', '012_wing_tree': 'fb1cf7bcb309bc6dcb951869be68560f7262f173', '013_cuneiform': '4577ffffa5783bd3671b15237afc0e7efa2e71c3', '014_spiral_branches': '53dd43f27ca66bf859928b48b3166dd06e4aeeda', '015_hollow': 'a2faf7d73ba36d1269e164ccd9e762df156ad4a5'}
D=[]
for name,v in known.items():
 d=v['data'];x=raw(d)
 for tr in d['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False;k=tr['type']
  if k=='AtbashTransformer':x=28-x
  elif k=='ShiftTransformer':x=(x+tr['shift'])%29
  elif k=='VigenereTransformer':x[m]=(x[m]-np.resize(seq(tr['key']),m.sum()))%29
  elif k=='TotientPrimeTransformer':x[m]=(x[m]-pr[:m.sum()]+1)%29
  else:raise ValueError(k)
 D.append(x)
assert [len(y) for y in D][-2:]==[85,95];print("known source lengths",[len(y) for y in D], "total",sum(map(len,D)))
x=raw(uns['010_mobius']['data']);assert len(x)==1903;body=x[9:];block=body[184:464];assert len(block)==280
f=np.bincount(np.concatenate(D[:7]),minlength=29)+1;f=f/f.sum();delta=(gp[:,None]-gp[None,:])%29;LL=np.log(29*np.bincount(delta.ravel(),weights=(f[:,None]*f[None,:]).ravel(),minlength=29));
# no phase selection; prior selected phase8..35 with actual source section offset9, target zero-based body idx+9
b=np.diff(x,prepend=x[0])%29;b=b[9:];J=(np.arange(280).reshape(10,28));a=J[:-1].ravel();c=J[1:].ravel();mirror=J[1:,::-1].ravel();phase=((184+c+9)%80>=8)&((184+c+9)%80<36)
def score(z):return np.array([LL[(z[c]-z[a]-24)%29].mean(),LL[(z[mirror]-z[a]-24)%29].mean(),LL[(z[c[phase]]-z[a[phase]]-24)%29].mean()])
obs=score(b[184:464]);null=np.array([score(b[(np.arange(280)+k)%len(b)]) for k in range(len(b))]);mu=null.mean(axis=0);sd=null.std(axis=0);z=(obs-mu)/sd;zn=(null-mu)/sd
print('rank block length, Feoh count',len(block),int((block==0).sum()));print('vertical pairs / gated',len(c),sum(phase),'obs direct/mirror/gate',obs,'rotation mean',mu,'tails',(null>=obs).mean(axis=0),'2-map family',(zn[:,:2].max(axis=1)>=z[:2].max()).mean());
rng=np.random.default_rng(3301);i=rng.choice(29,size=10000,p=f);j=rng.choice(29,size=10000,p=f);q=(gp[i]-gp[j])%29;print('planted GP-difference score',LL[q].mean(),'uniform score',LL[rng.integers(0,29,len(q))].mean())
# negative exponent matrix family
Q=np.array([[1,1],[1,0]]);P=[np.eye(2,dtype=int)]
for _ in range(13):P.append(P[-1]@Q%29)
P=np.array(P);assert (P[-1]@Q%29==P[0]).all();states=np.indices((29,29)).reshape(2,-1).T;orbits=np.full(841,-1,int);sizes=[]
for i,s in enumerate(states):
 if orbits[i]>=0:continue
 path=np.unique((P@s%29)@np.array([29,1]));orbits[path]=len(sizes);sizes.append(len(path))
print('Fibonacci Q orbit census',collections.Counter(sizes));assert len(sizes)==63
pairs=lambda v:v[:len(v)//2*2].reshape(-1,2);labels=lambda arr:orbits[pairs(arr)@np.array([29,1])];C=np.bincount(np.concatenate([labels(y) for y in D[:7]]),minlength=len(sizes))+1;C=C/C.sum();O=np.log(C/(np.array(sizes)/841));
def orbit_score(v):return O[labels(v)].mean()
L=np.ones((29,29))
for y in D[:7]:np.add.at(L,(y[:-1],y[1:]),1)
L=np.log(L/L.sum(axis=1,keepdims=True));big=lambda y:L[y[:-1],y[1:]].mean()
def apply(y,sign):
 z=pairs(y);return np.einsum('nij,nj->ni',P[(sign*np.arange(len(z)))%14],z).ravel()%29
p57=D[-1][:-1];enc=apply(p57,1);dec=apply(enc,-1);assert np.array_equal(dec,p57);assert np.array_equal(labels(p57),labels(enc));print('plant exact decode',len(dec),'orbit unchanged',len(labels(dec)), 'bigram planted raw/enc/dec',big(p57),big(enc),big(dec));print('known p56/p57 orbit scores',[orbit_score(y) for y in D[-2:]],'bigram scores',[big(y) for y in D[-2:]])
for start in [9,20]:
 y=x[start:];os=orbit_score(y);null=np.array([orbit_score(np.r_[0,rng.permutation(np.arange(1,29))][y]) for _ in range(4000)]);print('origin',start,'pairs',len(pairs(y)),'orbit score',os,'label null mean',null.mean(),'p upper',(1+(null>=os).sum())/4001,'raw bigram',big(y),'Q +/-',[big(apply(y,s)) for s in [1,-1]]);print('half bigram',[[big(apply(y,s)[:len(y)//2]),big(apply(y,s)[len(y)//2:])] for s in [1,-1]])
# exact source word groups, no synthetic text in output
G=[];where=[]; W=np.arange(29)*(np.arange(29)-1)//2
for name,v in uns.items():
 cur=[];start=0;idx=0
 for pg in v['data']['pages']:
  for char in pg['text']:
   if char in A:
    idx+=1
    if not cur:start=idx
    cur.append(A.index(char))
   elif char in '-.':
    if len(cur)==7:G.append(cur);where.append((name,start))
    cur=[]
 if len(cur)==7:G.append(cur);where.append((name,start))
G=np.array(G);hit=W[G].sum(axis=1)==1102;obs=int(hit.sum());print('source whole 7-rune words',len(G),'W1102',obs,[where[i] for i in np.flatnonzero(hit)]);null=np.array([np.sum(W[np.r_[0,rng.permutation(np.arange(1,29))][G]].sum(axis=1)==1102) for _ in range(4000)]);print('word null mean',null.mean(),'at least observed',(1+(null>=obs).sum())/4001,'any hit',(1+(null>=1).sum())/4001)
