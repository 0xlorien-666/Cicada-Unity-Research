from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from collections import Counter,defaultdict
from itertools import combinations
from scipy.stats import binom
pages={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
A,B,C=pages[13][17:38],pages[13][38:45],pages[13][45:68]; R=np.r_[A,C]; H=raw(15).reshape(7,44)[3]; Y=pages[53][-51:]
print('ACTUAL fragments A B C R H Y',[(len(q),int(gp[q].sum()),int(q.sum())) for q in (A,B,C,R,H,Y)])
print('Hollow rows',gp[raw(15)].reshape(7,44).sum(1))
print('R/H histogram intersection',np.minimum(np.bincount(R,minlength=29),np.bincount(H,minlength=29)).sum())
print('R/H sorted frequency profiles equal?',np.array_equal(np.sort(np.bincount(R,minlength=29)),np.sort(np.bincount(H,minlength=29))))
# Fixed maps from earlier work and all affine reading permutations; also all reversible power-affine maps straight and reverse.
maps=np.array([(e,u,v) for e in range(1,28) if math.gcd(e,28)==1 for u in range(1,29) for v in range(29)])
M=np.array([[(u*pow(x,int(e),29)+v)%29 for x in range(29)] for e,u,v in maps]); fixed=np.array([np.arange(29),28-np.arange(29),(5*np.array([pow(x,17,29) for x in range(29)])+21)%29,(24*np.array([pow(x,19,29) for x in range(29)])+16)%29]);
N=len(R); orders=np.array([(u,v) for u in range(1,N) if math.gcd(u,N)==1 for v in range(N)]); ix=(orders[:,0,None]*np.arange(N)+orders[:,1,None])%N; V=fixed[:,R][:,ix]; W=M[:,R];
hits=(V==H).sum(-1); k,j=np.unravel_index(hits.argmax(),hits.shape); hits2=np.stack([(W==H).sum(1),(W==H[::-1]).sum(1)]); m,n=np.unravel_index(hits2.argmax(),hits2.shape); print('R/H best fixed map & affine positions',hits[k,j],k,orders[j], 'power-affine direct/reverse',hits2[m,n],m,maps[n]);
rng=np.random.default_rng(2262); exceed=np.zeros(3,int); hist=np.bincount(R,minlength=29); obs=np.minimum(hist,np.bincount(H,minlength=29)).sum()
for _ in range(999):
 y=rng.permutation(H); exceed[:2]+=[(V==y).sum(-1).max()>=hits.max(),max((W==y).sum(1).max(),(W==y[::-1]).sum(1).max())>=hits2.max()]; yy=rng.choice(raw(15),44,replace=False); exceed[2]+=np.minimum(hist,np.bincount(yy,minlength=29)).sum()>=obs
print('R/H null exceedance fixed, power, histogram',exceed,'/999')
# Scan all natural fragments (page lines and periods, deduplicated by coordinates), plus complete pages and sections.
# LP1 raw and known decoded; LP2 raw, plus known decoded 56/57.
records=[]; windows=defaultdict(int); exact=defaultdict(list)
for label,ids,plain in [('LP1 raw',range(7),False),('LP1 solved',range(7),True),('LP2 raw',range(7,18),False),('LP2 solved',[16,17],True)]:
 for i in ids:
  for p,t,r in page_arrays(i,plain):
   loc=f'{label} {p["filename"]}'; spans={(0,len(r))}
   for rx in [r'\n+',r'\.+',r'[.\n]+']:
    off=0
    for f in re.split(rx,t):
     n=len(seq(f));
     if n:spans.add((off,off+n))
     off+=n
   cs=np.r_[0,np.cumsum(gp[r])]
   for lo,hi in sorted(spans):records.append((label,loc,lo+1,hi,hi-lo,int(cs[hi]-cs[lo])))
   for n,s in [(7,279),(21,1033),(23,1229),(44,2262),(51,2262)]:
    if len(r)>=n:windows[label,n,s]+=int(np.sum(cs[n:]-cs[:-n]==s))
print('natural fragment count',len(records));
for n,s in [(7,279),(21,1033),(23,1229),(44,2262),(51,2262)]:
 print('TARGET',n,s,'natural',[r for r in records if r[-2:]==(n,s)],'windows',[(k[0],v) for k,v in windows.items() if k[1:]==(n,s)])
# Page-local count identity S-n = page length and S=n*prime etc, for natural fragments only.
for i in range(7,18):
 for p,t,r in page_arrays(i):
  loc=f'LP2 raw {p["filename"]}'; q=[x for x in records if x[1]==loc and x[4]!=len(r)];
  for row in q:
   n,s=row[-2:];
   if s-n==len(r):print('local S-n=page length',row,'page n',len(r))
# Base-switch rule: digits of decimal integer reinterpreted in base 8, or octal digits of decimal integer read as decimal; same for hex only decimal-digit strings, base 29/60 use positional digit tuples (not decimal concatenation).
# Restrict to section length, sum, and page length/sum; report cross section matches and known target numbers.
sec={i:(len(raw(i)),int(gp[raw(i)].sum())) for i in range(7,18)}; metrics={f'section {i} {k}':v for i,pair in sec.items() for k,v in zip(('N','S'),pair)}; metrics.update({f'page {p} {k}':v for p,r in pages.items() for k,v in [('N',len(r)),('S',int(gp[r].sum()))]});
landmarks={7,13,17,23,29,41,53,79,109,279,308,421,761,809,1031,1033,1229,1259,1729,2029,2113,2262,3299,3301};
def digits(n,b):
 if n==0:return [0]
 a=[]
 while n:a.append(n%b);n//=b
 return a[::-1]
def parse(a,b):
 if max(a)>=b:return None
 v=0
 for x in a:v=v*b+x
 return v
print('BASE TABLE decimal, octal, hex, base29, base60, prime index (if prime)')
for v in [279,308,729,1033,1229,1433,1729,2029,2262,2541,3301,15876,74431]:print(v,oct(v)[2:],hex(v)[2:],digits(v,29),digits(v,60),int(sp.primepi(v)) if sp.isprime(v) else None)
print('base conversions decimal<->octal hitting landmarks:')
for k,v in metrics.items():
 for b,c in [(10,8),(8,10),(10,16),(16,10)]:
  w=parse(digits(v,b),c)
  if w is not None and w!=v and w in landmarks:print(k,v,f'{b}->{c}',w)
print('section count base-switch inter-section matches (8,10,16,29,60)')
for i,(v,_) in sec.items():
 for b,c in [(8,10),(10,8),(16,10),(10,16),(29,60),(60,29)]:
  w=parse(digits(v,b),c)
  if w is not None and w!=v:
   for j,(x,_) in sec.items():
    if i!=j and w==x:print(i,v,b,c,j,x)
print('fixed target base switches at natural boundaries:')
for n,s in [(7,279),(21,1033),(23,1229),(44,2262),(51,2262)]:
 vals={(b,c,parse(digits(s,b),c)) for b,c in [(8,10),(10,8),(16,10),(10,16),(29,60),(60,29)]};
 for b,c,w in sorted(vals,key=lambda t:t[:2]):
  if w is not None and w!=s:
   hits=[r for r in records if r[-2:]==(n,w)]
   if hits:print(n,s,b,c,w,hits)
# Match same lengths/sums across independent natural fragments, restrict length >=7.
groups=defaultdict(list)
for row in records:
 if row[0]=='LP2 raw' and row[4]>=7:groups[row[-2:]].append(row)
print('LP2 natural collision groups different pages',sum(len(set(r[1] for r in g))>1 for g in groups.values()))
print('LP2 natural collision groups >=21 runes:')
for k,g in sorted(groups.items()):
 if k[0]>=21 and len(set(r[1] for r in g))>1:print(k,[(r[1],r[2],r[3]) for r in g])
# Wider post-selection controls: every factor grid of every unsolved section, central row or column where exactly one central row exists, target length 44 / checksum 2262.
print('GRID TARGETS of length 44:')
for i in range(7,16):
 q=raw(i); n=len(q)
 if n%44==0:
  for layout in ('rows','columns'):
   g=gp[q].reshape(-1,44) if layout=='rows' else gp[q].reshape(44,-1).T
   s=g.sum(1);print(i,layout,len(s),s.tolist(),'matches',np.flatnonzero(s==2262)+1)
# Page-level F-fixed randomizations of natural boundaries. Test any local S-n=page length and matching 21/1033,7/279,23/1229 on same page.
N=10000; hits=np.zeros(N,bool); triple=np.zeros(N,bool); rng=np.random.default_rng(307); counts=np.zeros(N,int)
for i in range(7,16):
 for p,t,r in page_arrays(i):
  n=len(r); loc=f'LP2 raw {p["filename"]}'; spans=[(x[2]-1,x[3]) for x in records if x[1]==loc and x[4]<n]; spans=np.array(spans)
  if not len(spans):continue
  lens=spans[:,1]-spans[:,0]; idx=np.flatnonzero(r!=0); m=np.tile(r,(N,1)); m[:,idx]=rng.permuted(m[:,idx],axis=1); cs=np.c_[np.zeros(N,dtype=int),np.cumsum(gp[m],axis=1)]; sums=cs[:,spans[:,1]]-cs[:,spans[:,0]]; h=(sums-lens==n);hits|=h.any(1);counts+=h.sum(1)
  tri=np.ones(N,bool)
  for length,s in [(21,1033),(7,279),(23,1229)]:tri&=((sums==s)&(lens==length)).any(1)
  triple|=tri
print('book-wide F-fixed local S-n=page count null',hits.sum(),N,'mean matches',counts.mean(),'three exact pairs on any page',triple.sum(),N)
# Check the two previously reported seven-rune 279 fragments directly.
for p in [13,35]:
 r=pages[p];cs=np.r_[0,np.cumsum(gp[r])];ix=np.flatnonzero(cs[7:]-cs[:-7]==279);print('page',p,'all seven-window sum279',[(int(j+1),gp[r[j:j+7]].tolist()) for j in ix])
