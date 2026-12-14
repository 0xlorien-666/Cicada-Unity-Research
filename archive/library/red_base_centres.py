from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
I=np.array([[5,2,18,8,8],[3,16,25,25,25],[16,21,14,25,15],[21,2,20,24,22],[28,1,25,26,14]])
C=gp[I-1]
def lines(g):return np.r_[g.sum(1),g.sum(0),np.trace(g),np.trace(np.fliplr(g))]
def digits(x,b):
 out=[]
 while x:out.append(int(x%b));x//=b
 return out[::-1] or [0]
def reprbase(g,b): return np.array([[sum(int(d)*b**k for k,d in enumerate(str(int(x))[::-1])) for x in r] for r in g])
for n in [91,809,900,1033,3301,409,1440,16996,17762,766,319,333]:
 print(n,sp.factorint(n),'idx',sp.primepi(n) if sp.isprime(n) else '-', 'bases',[(b,digits(n,b)) for b in [8,10,16,27,28,29,60]])
for name,g in [('A',A),('B',B),('R',C),('I',I)]:
 print('\nGRID',name)
 for b in [8,16,27,28,29,60]:
  print('base',b,'digits',[[digits(x,b) for x in r] for r in g]); print('quotient lines',lines(g//b),'remainder lines',lines(g%b),'remainder mod',lines(g%b)%b)
 for b in [11,16,27,28,29,60]:
  h=reprbase(g,b);print('decimal glyphs read base',b,'total',h.sum(),'rows',h.sum(1),'columns',h.sum(0),'diags',lines(h)[-2:])
 # digit coefficients for base reinterpretation
 print('coeff lines', [lines(g//10**k%10).tolist() for k in range(4)])
print('sum grid',A+B,'row',lines(A+B)); print('diff grid',B-A,'row',lines(B-A));print('sum mod29', (A+B)%29,'diff mod29',(B-A)%29)
# test whether cellwise digit swaps / complement in base 29 hold
for b in [8,10,16,27,28,29,60]:
 print('center pair base',b,digits(91,b),digits(809,b),'sum',digits(900,b))
# original exact boundary
p6,p7=[(p,t,r) for p,t,r in page_arrays(8) if p['number'] in [6,7]]
_,t,r=p6; _,u,s=p7; m=list(re.finditer(r'<[^>]*>',u))[-1]; j=len(seq(u[:m.start()])); blocks=[r[71:],s[:j],s[j:]]
for name,v in zip(['p6 tail','p7 black','p7 red'],blocks):print(name,'n',len(v),'sum',gp[v].sum(),'index',sum(v+1),'F',sum(v==0),'sum- n',gp[v].sum()-len(v),'mask',gp[v][gp[v]>=73].sum(),'retained',gp[v][gp[v]<73].sum())
for name,v in [('short',np.concatenate(blocks[:2])),('long',np.concatenate(blocks))]:print(name,'n',len(v),'sum',gp[v].sum(),'index',sum(v+1),'F',sum(v==0),'sum-n',gp[v].sum()-len(v),'factor',sp.factorint(int(gp[v].sum())))
# compare line checksum of base reinterpretation: all bases >=10, differences polynomials; first two rows enough roots
x=sp.Symbol('b');
for name,g in [('A',A),('B',B)]:
 polys=[sum(int(n)*x**k for k,n in enumerate(str(int(v))[::-1])) for v in g.ravel()]; pp=np.array(polys,dtype=object).reshape(5,5); q=lines(pp); diffs=[sp.Poly(y-q[0],x) for y in q[1:]]; print('magic polynomial gcd',name,sp.gcd_list([v.as_expr() for v in diffs]).factor())
# Check the exact 319-rune counterpart against raw and decoded Second Koan.
short=np.concatenate(blocks[:2]); print('Second Koan source',d[5][1].keys(),len(raw(5)),len(decode(5)))
if len(raw(5))==len(short):
 rng=np.random.default_rng(3301)
 Q=np.array([raw(5),decode(5)])
 def scores(v):
  # max equality under all cyclic alignments, reverse, shift and reflection, and both references
  best=(-1,None)
  for name,q in zip(['raw','decoded'],Q):
   for rev in [False,True]:
    w=q[::-1] if rev else q
    for sign in [-1,1]:
     for k in range(len(w)):
      hist=np.bincount((v-sign*np.roll(w,k))%29,minlength=29); m=int(hist.max())
      if m>best[0]:best=(m,(name,rev,sign,k,int(hist.argmax())))
  return best
 obs=scores(short); print('319 align observed',obs,'same positions raw/decoded',[(short==q).sum() for q in Q]);
 # vectorized all relative transforms, avoid repeated Python rolls in permutations
 idx=(np.arange(319)[None,:]-np.arange(319)[:,None])%319
 W=np.concatenate([(sg*w[idx])%29 for q in Q for w in [q,q[::-1]] for sg in [-1,1]])
 def fast(v):
  y=(v-W)%29; bins=np.bincount((y+29*np.arange(len(W))[:,None]).ravel(),minlength=len(W)*29); return int(bins.max())
 assert fast(short)==obs[0]
 ids=np.flatnonzero(short!=0); N=499; null=[]
 for _ in range(N):
  v=short.copy();v[ids]=rng.permutation(v[ids]);null.append(fast(v))
 print('319 align controls',sum(v>=obs[0] for v in null),N,'mean max',np.mean(null))
 print('red index row 91 fixed third row',sum(I[2]),'red prime row third',sum(C[2]))
 from itertools import combinations
 sums=np.array([sum(v) for v in combinations(I.ravel(),5)])
 print('random five index sum91',sum(sums==91),len(sums))
