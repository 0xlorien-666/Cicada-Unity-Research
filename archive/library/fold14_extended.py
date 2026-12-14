from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
meta={p['number']:(t,i) for i in range(7,18) for p,t,r in page_arrays(i)}
Q=[11,17,21,25,41,44]; T=[1031,1033,1229,1259,3301,3299]; V={n:gp[P[n]] for n in P}; rng=np.random.default_rng(3301)
print('61/212 fixed splits, columns page prefix61 suffix61 prefix212 suffix212')
for n in Q:
 v=V[n]; print(n,*[int(w.sum()) for w in (v[:61],v[-61:],v[:212],v[-212:])])
print('prime checks',[(s,sp.isprime(s),sp.primepi(s),sp.factorint(s)) for s in (27827,27793,2761,10270,3301,531,804,1208)])
# 61 and 21 fixed lengths, with only endpoints, all pages, targets fixed
for k in (61,21):
 obs=[]; candidates=[]
 for n in range(56):
  v=V[n];
  if len(v)<k:continue
  for end,w in [('prefix',v[:k]),('suffix',v[-k:])]:
   s=int(w.sum());candidates.append((n,end,s))
   if s in T:obs.append((n,end,s))
 print('fixed endpoints',k,'count',len(candidates),'hits',obs)
# natural boundary status and exact target hits on six pages, at any prefix/suffix length
for n in Q:
 v=V[n]; t=meta[n][0]; bd=set(len(seq(t[:m.start()])) for m in re.finditer(r'[-.\n]+',t))|{0,len(v)}
 c=np.r_[0,np.cumsum(v)]; h=[]
 for i in range(1,len(v)):
  if c[i] in T:h.append(('prefix',i,int(c[i]),i in bd))
  if c[-1]-c[i] in T:h.append(('suffix',len(v)-i,int(c[-1]-c[i]),i in bd))
 print('all endpoint targets',n,h)
# Fixed 61 endpoint test on remaining five, plus global and six page controls.
# keep F fixed, shuffle all other values. vectorized.
B=9999; counts=np.zeros(B,int); counts6=np.zeros(B,int); counts5=np.zeros(B,int); exact17=np.zeros(B,int); hits212=np.zeros(B,int)
sh={}
for n in range(56):
 v=V[n]; ids=np.flatnonzero(v!=2); w=np.tile(v,(B,1)); w[:,ids]=v[ids][np.argsort(rng.random((B,len(ids))),axis=1)];
 if n in Q:sh[n]=w
 if len(v)<61:continue
 a=w[:,:61].sum(1); b=w[:,-61:].sum(1); h=(a==3301).astype(int)+(b==3301)
 counts+=h
 if n in Q:counts6+=h
 if n in Q and n!=17:counts5+=h
 if n==17:exact17=(a==3301)
print('null 61/3301 any56',sum(counts>=1),'any6',sum(counts6>=1),'other5',sum(counts5>=1),'p17 prefix',sum(exact17),'B',B)
# compare all 15 pairs for fixed 212 and every prefix length; control discovery of any equal prefix and leftover target on either orientation
from itertools import combinations
pairs=list(combinations(Q,2)); obs=[]; ctrl=np.zeros(B,int); ctrl212=np.zeros(B,int)
for n,m in pairs:
 for u,v in [(n,m),(m,n)]:
  a=np.cumsum(V[u]); b=np.cumsum(V[v][::-1]); hit=np.flatnonzero((a==b)&(np.isin(a[-1]-a,T)|np.isin(b[-1]-b,T)))
  if len(hit):obs.append((u,m if u==n else n,[(int(i+1),int(a[i]),int(a[-1]-a[i]),int(b[-1]-b[i])) for i in hit]))
  aa=np.cumsum(sh[u],axis=1);bb=np.cumsum(sh[v][:,::-1],axis=1)
  match=(aa==bb)&(np.isin(aa[:,-1,None]-aa,T)|np.isin(bb[:,-1,None]-bb,T));ctrl+=match.any(1);ctrl212+=(aa[:,211]==bb[:,211])
print('six page any equal prefix with target complement',obs,'controls any',sum(ctrl>0),'fixed212 equality any pair',sum(ctrl212>0),'B',B)
# all reflected equal-length 1 or 2 page blocks at any fold; compare primes and closeness
E=[]
for k in (1,2):
 for i in range(56-k+1):
  for j in range(i+k,56-k+1):
   if meta[i][1]!=meta[i+k-1][1] or meta[j][1]!=meta[j+k-1][1]:continue
   x=np.concatenate([V[n] for n in range(i,i+k)]);y=np.concatenate([V[n] for n in range(j,j+k)]);
   if len(x)!=len(y):continue
   s,t=int(x.sum()),int(y.sum());E.append((k,i,j,len(x),s,t,abs(s-t),bool(sp.isprime(s) and sp.isprime(t))))
print('equal pairs total',len(E),'prime pairs', [e for e in E if e[-1]],'closest',sorted(E,key=lambda e:e[-2])[:8])
# repeated 531/prime sums controls (page-level frequency preserved so use shuffled same lengths across page slots? prime sums fixed in that null)
# Compare independent fixed red-index masks from squares: parity, residues mod 3, 7, 13, 29.
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
C=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
R=np.array([11,3,61,19,19,5,53,97,97,97,53,73,43,97,47,73,3,71,89,79,107,2,97,101,43]).reshape(5,5)
I=np.searchsorted(gp,R)+1
for nm,M in [('A',A),('B',C),('A+B',A+C),('B-A',C-A)]:
 print('mask',nm,'center',M[2,2], 'sum red odd',int(R[M%2==1].sum()),'index red odd',int(I[M%2==1].sum()),'count odd',int((M%2==1).sum()))
 for k in [2,3,7,13,29]:
  print('  mod',k,'red prime sums',[int(R[M%k==r].sum()) for r in range(k)],'red index sums',[int(I[M%k==r].sum()) for r in range(k)])
# parity mask with orientations fixed and all possible permutations of odd cell mask (one per row/col/diag)
from itertools import permutations
for rot in range(4):
 for refl in [0,1]:
  m=np.rot90(C%2,rot);m=np.fliplr(m) if refl else m;print('B mask',rot,refl,int(R[m==1].sum()),int(I[m==1].sum()))
ms=[]
for p in permutations(range(5)):
 if sum(i==j for i,j in enumerate(p))!=1 or sum(i+j==4 for i,j in enumerate(p))!=1:continue
 s=int(R[np.arange(5),p].sum());j=int(I[np.arange(5),p].sum());ms.append((s,j,p))
print('all magic parity masks',len(ms),'both prime sums',sum(sp.isprime(s) and sp.isprime(1440-s) for s,j,p in ms),'317',sum(s==317 for s,j,p in ms))
for u,v in [(0,0),(0,1),(1,0),(1,1)]:
 m=(A%2==u)&(C%2==v);print('joint parity',u,v,'count',int(m.sum()),'sum',int(R[m].sum()),'index',int(I[m].sum()),'values',R[m].tolist())
print('twin prefixes book',[(n,k+1,int(s)) for n in range(56) for k,s in enumerate(V[n].cumsum()) if s in (3299,3301)])
x=np.concatenate([V[n] for n in (9,10)])[::-1];y=np.concatenate([V[n] for n in (18,19)]);print('159 reverse split',x[:159].sum(),y[:159].sum(),x[159:].sum(),y[159:].sum(),sp.factorint(8196),sp.totient(8196))
