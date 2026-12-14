# Read local archive and reuse known decipherment functions without executing old tests.
from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from collections import Counter
from itertools import permutations
T=[1031,1229,1259]; selfT={1031,1033,1229,1259,279,3301,3299,809,421,2113}
params=np.array([(e,u,v) for e in range(1,28) if math.gcd(e,28)==1 for u in range(1,29) for v in range(29)])
M=np.array([[(u*pow(x,int(e),29)+v)%29 for x in range(29)] for e,u,v in params]); W=gp[M]; fixed=np.array([(5*pow(x,17,29)+21)%29 for x in range(29)])
# Three structural modes: consecutive line-or-period chunks; adjacent 3 full lines; adjacent complete sentences.
# Mixed mode additionally permits joining two atomic chunks only for the first of three, as on page 13.
groups=[('LP1 raw',list(range(7)),False),('LP1 solved',list(range(7)),True),('LP2 unsolved',list(range(7,16)),False),('LP2 solved',[16,17],True)]
def blocks(t,mode):
 return [x for x in [seq(f) for f in re.split({'atomic':r'[.\n]+','line':r'\n+','period':r'\.+'}[mode],t)] if len(x)]
def sums(fs):return tuple(int(gp[f].sum()) for f in fs)
def lengths(fs):return tuple(map(len,fs))
def loc(i,p,j,mode):return (i,p['filename'],j+1,mode)
for name,inds,plain in groups:
 print('\nGROUP',name); ct=Counter(); pattern=[]; match=[]; exact=[]; triple=[]; whole=[]; tests=[]; seen=set(); repeats=[]
 for i in inds:
  for p,t,r in page_arrays(i,plain):
   for mode in ['atomic','line','period']:
    b=blocks(t,mode); offsets=np.r_[0,np.cumsum(list(map(len,b)))];
    if len(b)==3:whole.append((loc(i,p,0,mode),lengths(b),sums(b),sums([fixed[f] for f in b])))
    for j in range(len(b)-2):
     fs=b[j:j+3]; l=lengths(fs); s=sums(fs); ct[mode]+=1
     if l==(7,14,7) or l==(21,7,23) or l==(23,7,21):pattern.append((loc(i,p,j,mode),l,s))
     if mode=='atomic' and j+3<len(b) and lengths(b[j:j+4])==(7,14,7,23):exact.append((loc(i,p,j,mode),sums(b[j:j+4])))
     # All three target primes in any order, raw and fixed previously selected mapping.
     ss=sums([fixed[f] for f in fs]);
     if set(s)==set(T) or set(ss)==set(T):triple.append((loc(i,p,j,mode),l,s,ss))
     # Nearby 7-centered triple, outer blocks length 15-35, to constrain to similar scales.
     variants=[(fs,offsets[j:j+4])]
     if mode=='atomic' and j+3<len(b):variants.append(([np.concatenate(b[j:j+2]),b[j+2],b[j+3]],offsets[[j,j+2,j+3,j+4]]))
     for fs,edges in variants:
      ll=lengths(fs)
      if ll[1]!=7 or not all(15<=x<=35 for x in [ll[0],ll[2]]):continue
      key=(i,p['filename'],tuple(edges));
      if key in seen:continue
      seen.add(key); ss=sums(fs); sm=sums([fixed[f] for f in fs]); F=np.stack([np.bincount(f,minlength=29) for f in fs]); tests.append((loc(i,p,j,mode),tuple(edges),ll,ss,sm,F))
 print('triple counts',ct,'whole page exactly three blocks',whole,'exact patterns',pattern,'four-block exact',exact,'all-three Parable targets raw or fixed',triple)
 print('7-centered nonduplicate candidate count',len(tests))
 for lo,edges,ll,ss,sm,F in tests:
  v=W@F.T; valid=np.isin(v[:,0],T)&np.isin(v[:,2],T)&(v[:,0]!=v[:,2]); vv=np.isin(v[:,0],T)&np.isin(v[:,1],T)&np.isin(v[:,2],T)&(v[:,0]!=v[:,1])&(v[:,0]!=v[:,2])&(v[:,1]!=v[:,2]); ident=np.all(v==ss,axis=1); 
  if valid.any() or ll==(21,7,23) or (sm[0] in T and sm[2] in T):print('candidate',lo,edges,ll,ss,'fixed',sm,'two-target matches',int(valid.sum()),'full three',int(vv.sum()),'identity-sum solutions',int(ident.sum()),'params',params[valid].tolist()[:8]);
  ct['matches']+=valid.any();ct['3matches']+=vv.any();ct['samefixed']+=sm[0] in T and sm[2] in T and sm[0]!=sm[2];ct['exactshape']+=ll==(21,7,23)
 print('SUMMARY',ct)
# Additional modular periods, verified mathematical refresher
print('\nmath: Fibonacci mod29 sequence');x,y=0,1;f=[]
while not f or (x,y)!=(0,1):f.append(x);x,y=y,(x+y)%29
print(f,'period',len(f),'half period',len(f)//2)
for n in [7,14,28]:print('order',n,'primitive roots',[x for x in range(1,29) if sp.n_order(x,29)==n])
# Rebuild unsolved seven-centered candidates and test search-wide null.
rng=np.random.default_rng(714); N=999; null_count=np.zeros(N,int); null_fixed=np.zeros(N,int); seen=set(); counts=np.ones((29,29))
for i in solved:
 v=decode(i); np.add.at(counts,(v[:-1],v[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True)); score=lambda v:float(log[v[:-1],v[1:]].mean())
for i in range(7,16):
 for p,t,r in page_arrays(i):
  candidates=[]
  for mode in ['atomic','line','period']:
   b=blocks(t,mode); off=np.r_[0,np.cumsum(list(map(len,b)))];
   for j in range(len(b)-2):
    opts=[off[j:j+4]]
    if mode=='atomic' and j+3<len(b):opts.append(off[[j,j+2,j+3,j+4]])
    for edges in opts:
     l=np.diff(edges); k=(i,p['filename'],tuple(edges))
     if l[1]!=7 or not 15<=l[0]<=35 or not 15<=l[2]<=35 or k in seen:continue
     seen.add(k); candidates.append(edges)
  if not candidates:continue
  rand=np.array([rng.permutation(r) for _ in range(N)])
  for edges in candidates:
   f=[r[a:b] for a,b in zip(edges[:-1],edges[1:])]; F=np.stack([np.bincount(x,minlength=29) for x in f]); v=W@F.T; yes=np.isin(v[:,0],T)&np.isin(v[:,2],T)&(v[:,0]!=v[:,2]);
   A=np.stack([np.bincount(x,minlength=29) for x in rand[:,edges[0]:edges[1]]]); C=np.stack([np.bincount(x,minlength=29) for x in rand[:,edges[2]:edges[3]]]); V=W.astype(float)@A.T; U=W.astype(float)@C.T; hits=(np.isin(V,T)&np.isin(U,T)&(V!=U)).any(0);null_count+=hits; nf=(A@gp[fixed]); nc=C@gp[fixed]; null_fixed+=np.isin(nf,T)&np.isin(nc,T)&(nf!=nc)
   print('LOCAL',p['filename'],np.diff(edges).tolist(),sums(f),'fixed',sums([fixed[x] for x in f]),'null',int(hits.sum()),'of',N)
   for m,par in zip(M[yes],params[yes]):print('  fit',par.tolist(),'transformed',sums([m[x] for x in f]),'fragment score raw/new',score(np.concatenate(f)),score(m[np.concatenate(f)]),'page score raw/new',score(r),score(m[r]),'section score raw/new',score(raw(i)),score(m[raw(i)]))
print('SEARCHWIDE null counts >=2',int(sum(null_count>=2)),'>=1',int(sum(null_count>=1)),'mean',null_count.mean(),'fixed >=1',int(sum(null_fixed>=1)))
