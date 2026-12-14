import zipfile,json,numpy as np
from sympy import prime
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; ns=sorted(x for x in z.namelist() if x.endswith('section.json')); P={p['number']:np.array([a.index(c) for c in p['text'] if c in a],dtype=int) for n in ns[7:] for p in json.loads(z.read(n))['pages']}; book=np.concatenate([P[i] for i in range(56)]); h=np.r_[P[54][9:],P[55]]; gp=np.array([int(prime(i+1)) for i in range(29)]); print('lengths',len(book),len(h)); print('markers',book[848:851],book[9519:9522]); print('Hollow body GP sum',gp[h].sum(),'index sum',h.sum()); print('marker span sum',gp[book[848:9519]].sum());
# Fixed spans start at either heading beginning or end. Test both orientations and row/column major.
D=[]; names=[]
for off in (848,851):
 s=book[off:off+8671]
 for lay,m0 in [('row',s.reshape(299,29)),('column',s.reshape(29,299).T)]:
  for rev in (False,True):
   m=m0[::-1] if rev else m0
   tag=f'{off} {lay} reversed={rev}'
   for typ,v in [('index sum',m.sum(1)),('GP sum',gp[m].sum(1)),('XOR',np.bitwise_xor.reduce(m,axis=1)),('distinct',np.array([len(set(r)) for r in m])),('first',m[:,0]),('last',m[:,-1])]:
    D.append(v%29);names.append(tag+' '+typ)
   for j in range(29):D.append(m[:,j]);names.append(tag+f' column {j}')
D=np.array(D); obs=(D==h).sum(1); print('fixed row layout',[(names[i],int(obs[i])) for i in range(6)]); print('top',[(names[i],int(obs[i])) for i in np.argsort(obs)[-8:][::-1]])
# Keep page inventories and F positions, shuffle each body page independently.
rng=np.random.default_rng(20261210); B=10000; bounds=[0,len(P[54])-9,len(h)]; sims=np.tile(h,(B,1))
for l,r in zip(bounds,bounds[1:]):
 ix=np.flatnonzero(h[l:r]!=0)+l;sims[:,ix]=h[ix][np.argsort(rng.random((B,len(ix))),axis=1)]
# Compute maxima over all candidate maps, efficient using 29 one-hot channels / matmul batches.
mx=np.zeros(B,int); fixed=np.zeros(B,int)
for i in range(0,B,250):
 sc=(sims[i:i+250,None,:]==D[None,:,:]).sum(2);mx[i:i+250]=sc.max(1);fixed[i:i+250]=sc[:,0]
print('null all max >=',int((mx>=obs.max()).sum()),'of',B,'mean',mx.mean());print('fixed index sum null >=',int((fixed>=obs[0]).sum()),'mean',fixed.mean())
# Treat Hollow as index selector per row, evaluate if chosen entry is zero, matches row index, or equals target itself.
m=book[848:9519].reshape(299,29); rows=np.arange(299); target=m[rows,h]; print('selected output index histogram',np.bincount(target,minlength=29).tolist()); print('selected zero',int((target==0).sum()),'self',int((target==h).sum())); print('rows complete alphabet',sum(len(set(r))==29 for r in m),'mean distinct',np.mean([len(set(r)) for r in m]));
# Are 29-symbol blocks permutations? Typical distinct under global empirical distribution.
freq=np.bincount(book[848:9519],minlength=29)/8671; print('expected distinct iid',sum(1-(1-freq)**29))
# Compare correct mapping to alternative orientation and shuffled selector, score self equality and zero count.
sc=m[rows[None,:],sims]; print('selector zero null >=',int(((sc==0).sum(1)>=(target==0).sum()).sum()),'mean',np.mean((sc==0).sum(1))); print('selector self null >=',int(((sc==sims).sum(1)>=(target==h).sum()).sum()),'mean',np.mean((sc==sims).sum(1)))
print('page28 GP',gp[P[28]].sum(),'twin totals',gp[P[29]].sum(),gp[P[46]].sum())
