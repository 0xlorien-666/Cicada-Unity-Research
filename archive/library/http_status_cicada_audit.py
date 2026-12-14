from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
# Status set excludes 421 (standardized in 2015) and later additions;
# 418 is historical joke, 308 provisional/draft at April 2014, tracked separately.
status = set([100,101,102,200,201,202,203,204,205,206,207,208,226,300,301,302,303,304,305,307,*range(400,418),422,423,424,426,428,429,431,500,501,502,503,504,505,506,507,508,510,511])
P={p['number']:gp[r] for i in range(7,16) for p,t,r in page_arrays(i)}
G=[[p['number'] for p,t,r in page_arrays(i)] for i in range(7,16)]
print('Historical HTTP matches (number, prime count, totient, nth prime)')
for n in sorted(status|{308,418,421,509}):print(n,int(sp.primepi(n)),int(sp.totient(n)),int(ps[n-1]))
print('Original HTML tags and base conversion:',133+331,int('133',8)+int('331',8),int('1331',8),133^331)
for n in [91,217,308,400,404,804,133,331,464,1331]:print('tag/error arithmetic',n,'pi',sp.primepi(n),'phi',sp.totient(n),'factor',sp.factorint(n))
for n in [400,404,804,91,217,308,133,331]:
 print('length',n,'single pages',[p for p,v in P.items() if len(v)==n], 'within-section contiguous blocks',[(g[i],g[j]) for g in G for i in range(len(g)) for j in range(i,len(g)) if sum(len(P[p]) for p in g[i:j+1])==n])
for a1,b1 in [(6,7),(21,22),(9,11),(17,19)]:
 v=np.concatenate([P[n] for n in range(a1,b1+1)]);print('fold',a1,b1,len(v),'F',sum(v==2),'nonF',sum(v!=2),'sum',sum(v))
print('All individual page lengths that are standard status codes before Apr 2014',[(p,len(v)) for p,v in P.items() if len(v) in status])
E=[(g[i],g[j],sum(len(P[p]) for p in g[i:j+1])) for g in G for i in range(len(g)) for j in range(i,len(g))]
print('All within-art contiguous block status matches',[(i,j,n) for i,j,n in E if n in status])
print('counts',len(E),sum(n in status for _,_,n in E),'single',sum(len(v) in status for v in P.values()),len(P))
# Freeze 404 and 804 targets. Shuffle within artwork, then test specified page-14 reflection.
L=np.array([len(P[p]) for p in range(56)]);rng=np.random.default_rng(404);B=19999
hits=np.zeros(4,int)
for _ in range(B):
 q=L.copy()
 for g in G:q[g]=rng.permutation(q[g])
 a=q[6:8].sum()==q[21:23].sum()==404
 b=q[9:12].sum()==q[17:20].sum()==804
 hits+=np.array([a,b,a and b, any(q[i:i+2].sum()==q[27-i:29-i].sum()==404 for i in range(13))])
print('null fixed 404, fixed 804, both, any 404 reflection axis14',hits.tolist(),B)
