from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from collections import Counter
from itertools import permutations
from scipy.stats import spearmanr
pages={p['number']:(i,p,t,r) for i in range(7,18) for p,t,r in page_arrays(i)}
print('PAGE NUMBERS',sorted(pages)); print('SECTION PAGE GROUPS')
for i,(path,section) in d.items():
 print(i,path.split('/')[-2],[(p.get('number'),len(r),int(gp[r].sum())) for p,t,r in page_arrays(i)])
A=pages[13][3][17:38]; B=pages[13][3][38:45]; C=pages[13][3][45:68]; X=np.r_[A,B,C]; Y=seq(re.split(r'\.+',pages[53][2])[-1]);
# Last nonempty period-delimited fragment
Y=[seq(t) for t in re.split(r'\.+',pages[53][2]) if len(seq(t))][-1]
print('FRAGS',[(len(q),int(gp[q].sum()),int(q.sum()),int(sum(q==0))) for q in [A,B,C,X,Y]])
print('p53 fragment positions',len(pages[53][3])-len(Y)+1,len(pages[53][3]))
fx=np.bincount(X,minlength=29); fy=np.bincount(Y,minlength=29)
print('HIST',fx.tolist(),fy.tolist(),'overlap',np.minimum(fx,fy).sum(),'L1',abs(fx-fy).sum(),'spearman',spearmanr(fx,fy).statistic)
print('FREQ differences Y-X',[(i,int(v)) for i,v in enumerate(fy-fx) if v])
print('p13 gap hist',np.bincount(B,minlength=29).tolist())
# Fixed reading orders incl affine position maps, and fixed known substitutions; scan all maps with position identity/reversal only.
N=51; pos=np.arange(N); order=np.array([(a,b) for a in range(1,N) if math.gcd(a,N)==1 for b in range(N)]); perms=(order[:,0,None]*pos+order[:,1,None])%N
maps=np.array([(e,u,v) for e in range(1,28) if math.gcd(e,28)==1 for u in range(1,29) for v in range(29)])
M=np.array([[(u*pow(x,int(e),29)+v)%29 for x in range(29)] for e,u,v in maps]);
fixed=np.array([np.arange(29),28-np.arange(29),(5*np.array([pow(x,17,29) for x in range(29)])+21)%29,(24*np.array([pow(x,19,29) for x in range(29)])+16)%29]);
# Compare matching indices under fixed transformations and position affine maps.
V=fixed[:,X][:,perms]; hits=(V==Y).sum(-1); k,j=np.unravel_index(hits.argmax(),hits.shape); print('fixed map + pos affine best',hits[k,j],k,order[j].tolist(),'direct',hits[:,0].tolist());
# Exhaustive power-affine symbol mappings with straight and reverse alignment (no combined 15m model search).
Z=M[:,X]; s=np.stack([(Z==Y).sum(1),(Z==Y[::-1]).sum(1)]); i,j=np.unravel_index(s.argmax(),s.shape); print('power affine best',s[i,j],i,maps[j].tolist(),'full matching hist',sum(np.all(np.stack([np.bincount(row,minlength=29) for row in Z])==fy,axis=1)))
rng=np.random.default_rng(1353); Bn=999; ctrl=np.zeros(Bn,int); ctrl2=np.zeros(Bn,int); ctrl3=np.zeros(Bn,int)
for t in range(Bn):
 y=rng.permutation(Y); ctrl[t]=(V==y).sum(-1).max(); ctrl2[t]=max((Z==y).sum(1).max(),(Z==y[::-1]).sum(1).max());
 # Random 51-rune samples from page 53, compare frequency overlap
 y=rng.choice(pages[53][3],N,replace=False); ctrl3[t]=np.minimum(fx,np.bincount(y,minlength=29)).sum()
print('CONTROLS >=',sum(ctrl>=hits.max()),sum(ctrl2>=s.max()),sum(ctrl3>=np.minimum(fx,fy).sum()),'of',Bn,'means',ctrl.mean(),ctrl2.mean(),ctrl3.mean())
# Whole-page triplets: compare consecutive triples and natural equal outer-length chunks across all pages, no cross-release boundaries.
for lo,hi in [(0,57)]:
 triples=[]
 for p in range(lo,hi-1):
  if not all(k in pages for k in range(p,p+3)):continue
  qs=[pages[k][3] for k in range(p,p+3)]; lens=[len(q) for q in qs]; sums=[int(gp[q].sum()) for q in qs]; triples.append((p,lens,sums))
 print('consecutive LP2 triple count',len(triples),'equal outer length',[v for v in triples if v[1][0]==v[1][2]],'middle exactly 7 or 14',[v for v in triples if v[1][1] in (7,14)],'all sums divisible29',[v for v in triples if all(s%29==0 for s in v[2])]);
 print('whole-page triplets selected', [v for v in triples if v[0] in (12,43,52)])
# Three-part splits of each unsolved section, whole page units; test equal total rune count of outer parts, 1:2:1 pattern, total sum mod29.
for i in range(7,16):
 q=list(page_arrays(i)); L=np.array([len(r) for p,t,r in q]); S=np.array([gp[r].sum() for p,t,r in q]); l=np.r_[0,np.cumsum(L)]; s=np.r_[0,np.cumsum(S)]; rec=[]
 for j in range(1,len(q)-1):
  for k in range(j+1,len(q)):
   ll=np.diff(l[[0,j,k,len(q)]]); ss=np.diff(s[[0,j,k,len(q)]]); rec.append((j,k,ll.tolist(),ss.tolist()))
 print('whole section splits',i,'count',len(rec),'equal outer count',[v for v in rec if v[2][0]==v[2][2]],'outer sum equal',[v for v in rec if v[3][0]==v[3][2]],'mod29 outer sums equal',[v for v in rec if (v[3][0]-v[3][2])%29==0])
# Actual matches of same length and same sum as Y at naturally bounded contiguous line or period fragments, plus sliding windows across book.
for i,(path,section) in d.items():
 nwin=0; matched=[]
 for p,t,r in page_arrays(i):
  if len(r)>=51:
   cs=np.r_[0,np.cumsum(gp[r])]; nwin+=int(sum(cs[51:]-cs[:-51]==2262))
  for mode,rx in [('period',r'\.+'),('atomic',r'[.\n]+')]:
   for j,f in enumerate(re.split(rx,t)):
    q=seq(f)
    if len(q)==51 and gp[q].sum()==2262:matched.append((p['filename'],mode,j))
 print('51/2262',i,nwin,matched)
