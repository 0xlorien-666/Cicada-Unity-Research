from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import combinations
P={p['number']:gp[r] for i in range(7,18) for p,t,r in page_arrays(i)}
G=[[p['number'] for p,t,r in page_arrays(i)] for i in range(7,16)]
pi=np.zeros(200001,dtype=int); pi[list(sp.primerange(2,len(pi)))]=1; pi=pi.cumsum()
phi=np.arange(len(pi));
for p in sp.primerange(2,len(pi)): phi[p::p]-=phi[p::p]//p
nums=sorted(set([2,3,5,7,13,14,16,17,20,21,22,25,26,27,28,29,31,33,34,35,37,40,41,43,47,53,58,59,60,61,64,71,73,79,82,85,88,90,91,93,97,99,101,107,109,111,112,129,137,140,144,147,148,154,157,159,174,180,188,193,200,201,205,212,217,223,228,231,251,259,263,269,272,273,274,279,308,317,319,329,331,333,341,350,376,384,404,409,418,420,421,458,462,464,491,506,510,515,522,531,540,541,549,560,587,617,639,650,660,666,729,750,766,761,804,808,809,819,834,841,882,900,1025,1031,1032,1033,1109,1123,1127,1208,1229,1259,1296,1433,1440,1480,1637,1638,1680,1729,1889,2029,2113,2203,2262,2541,2761,2909,3008,3299,3301,3368,3571,3650,3744,4070,4334,4836,4987,5050,5999,6553,8196,9227,10270,10904,12956,13031,13130,13571,13572,16996,17762,20056,20363,21832,27793,27827,74431,83424,110948,1595277641]))
print('n,strictly_below,inclusive,prime,octal,hex,totient,prime_at_index')
for n in nums:
 print(n,int(sp.primepi(n-1)),int(sp.primepi(n)),bool(sp.isprime(n)),oct(n)[2:],hex(n)[2:].upper(),int(sp.totient(n)),int(sp.prime(n)) if n<=3301 else '-',sep=',')
print('\nFOLDED BLOCKS (length,sum,pi,phi)')
for l,r in [([6,7],[21,22]),([9,10],[18,19]),([11],[17]),([9,10,11],[17,18,19])]:
 x=np.concatenate([P[n] for n in l]); y=np.concatenate([P[n] for n in r]); sx,sy=x.sum(),y.sum();print(l,r,len(x),len(y),sx,sy,pi[sx],pi[sy],int(pi[sx]-pi[sy]),phi[sx],phi[sy])
print('71 endpoints with phi1440 or pi510/560')
for p,v in P.items():
 if p>=56 or len(v)<71:continue
 for end,w in [('first',v[:71]),('last',v[-71:])]:
  s=w.sum()
  if phi[s]==1440 or pi[s] in (510,560): print(p,end,s,pi[s],phi[s])
print('prime count plateaus:')
for n in [510,560,1259,79,139,1605]: print(n,int(sp.prime(n)),int(sp.prime(n+1))-1)
# exactly same 71 endpoint, fixed targets, shuffle non-F values preserving F locations
rng=np.random.default_rng(1033);B=19999
for p,end,target in [(6,'first',560),(22,'last',510)]:
 v=P[p];idx=np.flatnonzero(v!=2);loc=idx<71 if end=='first' else idx>=len(v)-71;f=2*sum((v[:71] if end=='first' else v[-71:])==2);s=np.array([rng.permutation(v[idx])[loc].sum()+f for _ in range(B)]); print('71 null',p,end,'pi target',target,sum(pi[s]==target),'phi1440',sum(phi[s]==1440),'both',sum((pi[s]==target)&(phi[s]==1440)),'B',B)
# same length two-page groups within artwork, count gaps
E=[]
for g in G:
 for i,j in zip(g,g[1:]):
  w=np.r_[P[i],P[j]]; E.append((i,len(w),int(w.sum())))
print('equal-length pair prime-count gaps')
for (i,n,s),(j,m,t) in combinations(E,2):
 if n==m and abs(i-j)>1:print(i,j,n,s,t,abs(pi[s]-pi[t]))
# prime counting on original square entries
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
C=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
for name,M in [('A',A),('B',C),('A+B',A+C),('B-A',C-A)]:
 X=pi[np.abs(M)]*np.sign(M); print('signed pi grid',name,X.tolist(),'rows',X.sum(1).tolist(),'cols',X.sum(0).tolist(),'diag',int(X.trace()),int(np.fliplr(X).trace()),'total',X.sum())
# compare prefix pi equalities for 3 folded groups. exact sum equality is subset.
for l,r in [([6,7],[21,22]),([9,10],[18,19]),([11],[17])]:
 x=np.concatenate([P[n] for n in l]);y=np.concatenate([P[n] for n in r]);
 for nm,u,v in [('forward/reverse',x,y[::-1]),('reverse/forward',x[::-1],y)]:
  a=u.cumsum();b=v.cumsum();ids=np.flatnonzero(pi[a]==pi[b]);print('prefix pi equality',l,r,nm,[(int(i+1),int(a[i]),int(b[i]),int(pi[a[i]])) for i in ids])
# same-page sequence transforms, check prime-count intervals for historical block count 180 across other equal length two-page groups, above.
