import zipfile,json,numpy as np
from pathlib import Path
from sympy import prime, totient
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip'); alphabet='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
D=[json.loads(z.read(n)) for n in sorted(z.namelist()) if n.endswith('section.json')]; P={p['number']:np.array([alphabet.index(c) for c in p['text'] if c in alphabet],dtype=int) for sec in D[7:] for p in sec['pages']}
book=np.concatenate([P[i] for i in range(56)]); h=np.r_[P[54],P[55]]; s=book[848:9519]; N=len(s); gp=np.array([int(prime(i+1)) for i in range(29)])
a=np.arange(N); units=a[np.gcd(a,N)==1]; u,v,w=units%13,units%23,units%29
print('lengths Hollow, span, units',len(h),N,len(units),'totient',totient(N)); print('other addresses',N-len(units)); print('counts 384*24, 308*24, difference, sum',384*24,308*24,384-308,384+308)
# Three fixed ways to arrange units: natural order, or quotient by negation on just one axis.
layouts={'sorted':units.reshape(308,24)}
for label,row,col in [('fold23',(np.minimum(v,23-v)-1)*28+w-1,(u-1)*2+(v>11)),('fold29',(np.minimum(w,29-w)-1)*22+v-1,(u-1)*2+(w>14))]:
 M=np.empty((308,24),int); M[row,col]=units; assert np.array_equal(np.sort(M.ravel()),units); layouts[label]=M
# Compare row properties with complete Hollow including heading. Both coordinate origins; no optimising columns.
rng=np.random.default_rng(3087392); B=10000
# Shuffle Hollow within each page preserving rune inventory and F positions.
H=np.tile(h,(B,1));
for l,r in [(0,232),(232,308)]:
 ix=np.where(h[l:r]!=0)[0]+l; H[:,ix]=h[ix][np.argsort(rng.random((B,len(ix))),axis=1)]
obs=[]; null=[]
for origin in [0,1]:
 for label,M in layouts.items():
  X=s[(M-origin)%N]; distinct=np.array([len(set(row)) for row in X]); print('layout, origin, mean distinct, all distinct rows',label,origin,distinct.mean(),sum(distinct==24));
  # Row aggregates or presence count; match to Hollow index with a pre-specified null.
  for name,y in [('index sum',X.sum(1)%29),('prime sum',gp[X].sum(1)%29),('XOR',np.bitwise_xor.reduce(X,axis=1)%29)]:
   val=sum(y==h); sim=(H==y).sum(1); obs.append(val);null.append(sim);print('  ',name,'matches',val,'null mean',round(sim.mean(),3),'p',(1+sum(sim>=val))/(B+1))
print('family max',max(obs),'adjusted p',(1+sum(np.max(null,axis=0)>=max(obs)))/(B+1))
# Strong literal model: each row must be a permutation of the 24 ordinary rune indices.
E=[0,1,12,17,28]; ordinary=np.setdiff1d(np.arange(29),E)
print('ordinary alphabet',ordinary.tolist());print('24 distinct GP residues',len(set(gp%29)))
for label,M in layouts.items():
 X=s[M]; print('literal ordinary permutation',label,sum(np.array_equal(np.sort(row),ordinary) for row in X))
# Exact 24-letter capacity is unrelated to 384 here; audit matching length arithmetic.
print('384 = 232 + 2*76:',len(P[54])+2*len(P[55]));print('phi(1729)',totient(1729),'phi(299)',totient(299));print('phi ratio',int(totient(N))//int(totient(299)))
# Select the row mapping on page 54 and evaluate page 55, preserving the original inventories.
Y=[]; names=[]
for origin in [0,1]:
 for label,M in layouts.items():
  X=s[(M-origin)%N]
  for name,y in [('index sum',X.sum(1)%29),('prime sum',gp[X].sum(1)%29),('XOR',np.bitwise_xor.reduce(X,axis=1)%29)]:
   Y.append(y);names.append((label,origin,name))
Y=np.array(Y); scores=(Y[:,:232]==h[:232]).sum(1); best=np.argmax(scores); print('training-selected',names[best],'page54',scores[best],'page55',sum(Y[best,232:]==h[232:]),'out of 76'); sim=(H[:,232:]==Y[best,232:]).sum(1);print('page55 null mean',sim.mean(),'p',(1+sum(sim>=sum(Y[best,232:]==h[232:])))/(B+1)); print('best overall split',[(names[j],scores[j],sum(Y[j,232:]==h[232:])) for j in np.argsort(obs)[-3:][::-1]])
