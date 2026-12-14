import zipfile,json,numpy as np
from scipy.stats import fisher_exact,binomtest
from sympy import primerange
from collections import Counter
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(t):return np.array([A.index(c) for c in t if c in A],int)
def text(s):return ''.join(p['text'] for p in D[s]['pages'])
rng=np.random.default_rng(330186); B=20000
# only within-page pairs. Conditioning on each page's exact doublet count.
rows=[]; groups=[]; start=0
for s in range(7,16):
 offset=0
 for p in D[s]['pages']:
  x=seq(p['text']); n=len(x)
  if n<2: offset+=n;continue
  i=np.arange(1,n); fs=np.flatnonzero(x==0); dist=np.min(abs(i[:,None]-fs),axis=1) if len(fs) else np.full(len(i),999)
  eq=x[i]==x[i-1]
  # exclude F doublets in distance check separately, since distance zero tautological there
  a=np.c_[np.full(n-1,s), np.full(n-1,p['number']),i+offset,i,n-i,dist,eq,x[i],x[i-1]]
  rows.append(a); groups.append((start,start+len(a),sum(eq))); start+=len(a);offset+=n
R=np.concatenate(rows);obs=R[:,6].astype(bool); hits=np.flatnonzero(obs); print('within-page',len(R),sum(obs))
sim=np.empty((B,len(hits)),int); j=0
for l,r,k in groups:
 if k:
  for b in range(B): sim[b,j:j+k]=rng.choice(np.arange(l,r),k,replace=False)
  j+=k
# prespecified one-sided enrichments; maximum z over features for family control
s,p,i,loc,end,fd,eq,x,y=R.T
masks={'F within 1-3 (not F pair)':(fd>=1)&(fd<=3)&(x!=0)&(y!=0),'F within 4-8':(fd>=4)&(fd<=8),'last 11 runes':end<=11,'first 11 runes':loc<11,'Möbius target register':(s==10)&(i>=37)&(i%80>=8)&(i%80<36),'Möbius source register':(s==10)&(i>=9)&((i+28)%80>=8)&((i+28)%80<36),'Hollow near mirror centre ±2':(s==15)&(abs((i-11+25)%50-25)<=2),'Cuneiform U33B mirror target':(s==13)&(i>=91)&(i<1559)&(((i-91-79)%80)<28)}
Z=[];zo=[]
for name,m in masks.items():
 o=sum(m[hits]); v=m[sim].sum(1); mean=v.mean();std=v.std();print(name,'eligible',sum(m),'obs',o,'exp',round(mean,3),'p+',round((1+sum(v>=o))/(B+1),5),'p-',round((1+sum(v<=o))/(B+1),5))
 if std>0:Z.append(abs((v-mean)/std));zo.append(abs((o-mean)/std))
print('feature family max p', (1+sum(np.max(Z,axis=0)>=max(zo)))/(B+1))
# Phase histograms with page-conditioned null. Use Pearson-like discrepancy from empirical expected.
Z=[];zo=[]
for period in (4,7,8,11,13,28,29,50,80,104):
 phase=i%period; h=np.bincount(phase[hits],minlength=period); v=np.stack([(phase[sim]==k).sum(1) for k in range(period)],axis=1); e=v.mean(0); score=lambda h:((h-e)**2/np.maximum(e,1e-9)).sum(-1); a=score(h);b=score(v);z=(a-b.mean())/b.std();Z.append((b-b.mean())/b.std());zo.append(z);print('phase',period,'stat',round(a,3),'p',round((1+sum(b>=a))/(B+1),5))
print('phase family max p', (1+sum(np.max(Z,axis=0)>=max(zo)))/(B+1))
# gap clustering within section, condition page counts
# count nearby pairs <= 11 using sorted selected positions; sim indices already ordered by page but within page unsorted
sh=np.sort(sim,axis=1); hs=np.sort(hits); same=lambda v:(s[v[...,1:]]==s[v[...,:-1]])
# use section coordinates (not global pair index)
for gap in (4,11,28):
 f=lambda v:((i[v[...,1:]]-i[v[...,:-1]]<=gap)&same(v)).sum(-1)
 o=f(hs); vv=f(sh);print('gaps <=',gap,'obs',o,'exp',vv.mean(),'p+', (1+sum(vv>=o))/(B+1))
# positive control: force exceptions near page end, retaining each page count, compare the last-11 test
m=masks['last 11 runes']; v=m[sim].sum(1); thresh=np.quantile(v,.95,method='higher'); planted=[]
for b in range(1000):
 c=0
 for l,r,k in groups:
  if k:
   w=np.where(m[l:r],5.,1.); idx=rng.choice(np.arange(l,r),k,replace=False,p=w/w.sum()); c+=sum(m[idx])
 planted.append(c)
print('last 11 positive control 5x odds, threshold >',thresh,'power',np.mean(np.array(planted)>thresh))
# reversible nonzero movement encoding capacity; explicit 28-ary conversion of blocks of 29-ary runes
import math
for n in (28,29,50,80,95,104,299,308):
 m=math.ceil(n*math.log(29)/math.log(28)); print('base conversion',n,'runes ->',m,'nonzero moves')
# Exact toy encoding, 80 input runes to 81 nonzero differences, initial position 0.
def encode(x):
 v=0
 for a in x:v=29*v+int(a)
 ds=[]
 for j in range(81):v,r=divmod(v,28);ds.append(r+1)
 assert v==0
 return np.cumsum(ds[::-1])%29
def decode(y):
 ds=np.diff(np.r_[0,y])%29; assert min(ds)>0
 v=0
 for d in ds:v=28*v+int(d)-1
 out=[]
 for j in range(80):v,r=divmod(v,29);out.append(r)
 assert v==0
 return np.array(out[::-1])
for _ in range(1000):
 x=rng.integers(0,29,80);y=encode(x);assert np.array_equal(x,decode(y))
print('reversible nonrepeat positive control 1000/1000')
# Check earlier report 11-lag effects, test whether surviving repeat marks coincide with those effects using conditional page null.
lag11=np.zeros(len(R),bool); odd15=np.zeros(len(R),bool); pos=0
for ss in range(7,16):
 for pg in D[ss]['pages']:
  xx=seq(pg['text']); n=len(xx)
  if n<2:continue
  if n>11:
   lag11[pos+10:pos+n-1]=xx[11:]==xx[:-11]
   odd15[pos+10:pos+n-1]=((xx[11:]-xx[:-11])%29==15)&(pg['number']%2==1)
  pos+=n-1
for name,m in [('lag11 equal',lag11),('odd page lag11 +15',odd15)]:
 o=sum(m[hits]);v=m[sim].sum(1);print(name,'obs',o,'exp',v.mean(),'p+', (1+sum(v>=o))/(B+1))
