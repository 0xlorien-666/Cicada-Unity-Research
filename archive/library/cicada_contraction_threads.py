from pathlib import Path
import numpy as np
from collections import Counter
R=Path(__file__).parent
exec((R/'cicada_dimension_bridge.py').read_text().split('for n in [676,729]:')[0])
# Predefine contraction: a consecutive block of >=2 runes becomes one rune iff both sums agree exactly.
# A block >54 impossible as each GP>=2, max 109. Actual matches constrained further by nonnegative index.
lengths=np.arange(2,55)
cutmask=np.zeros(730,dtype=bool);cutmask[list(cuts)]=True
# use prefix sums to find all dual matches. DP computes attainable net reduction, not just greedy.
def candidates(y,words=False):
 q=np.r_[0,np.cumsum(y)];g=np.r_[0,np.cumsum(P[y])];out=[]
 for k in lengths:
  a=q[k:]-q[:-k];b=g[k:]-g[:-k]; good=(a<29)&(P[np.minimum(a,28)]==b)
  if words:good &= cutmask[:-k]&cutmask[k:]
  out.extend((int(i),int(i+k),int(a[i])) for i in np.flatnonzero(good))
 return out
def dp(c):
 at=[[] for _ in range(730)]
 for i,j,s in c:at[j].append(i)
 reachable=[1]+[0]*729
 for j in range(1,730):
  reachable[j]=reachable[j-1]
  for i in at[j]:reachable[j]|=reachable[i]<<(j-i-1)
 return reachable[-1].bit_length()-1,bool((reachable[-1]>>53)&1)
for mode in [False,True]:
 c=candidates(x,mode);print('word boundary mode',mode,'candidates',len(c),'length counts',dict(Counter(j-i for i,j,s in c)),'max and reach53',dp(c))
 for i,j,s in c:print(i+1,j,x[i:j].tolist(),'->',s)
# compare controls: preserve page inventories and F positions
rng=np.random.default_rng(33853);ranges=[];start=0
for p in pages:
 end=start+len(ix(p));a=np.arange(start,end);ranges.append(a[x[a]!=0]);start=end
N=3000;null=np.zeros((N,4),int); obs=[]
for mode in [False,True]:
 c=candidates(x,mode);obs.extend([len(c),dp(c)[0]])
for t in range(N):
 y=x.copy()
 for a in ranges:y[a]=rng.permutation(y[a])
 for k,mode in enumerate([False,True]):
  c=candidates(y,mode);null[t,2*k:2*k+2]=len(c),dp(c)[0]
print('obs',obs,'null mean',null.mean(0),'max',null.max(0),'p',(1+(null>=obs).sum(0))/(N+1))
# Enumerate every possible multiset expansion of a single rune, using positive index partitions.
def partitions(s,lo=1):
 if s==0:yield ()
 else:
  for i in range(lo,s+1):
   for t in partitions(s-i,i):yield (i,)+t
classes=Counter(); expanded=[]
for s in range(29):
 for t in partitions(s):
  gap=int(P[s])-sum(int(P[j]) for j in t)
  if gap>=0 and gap%2==0:
   v=(0,)*(gap//2)+t
   if len(v)>=2:classes[len(v)]+=1;expanded.append((s,v))
print('ALL expansions multiset counts',sorted(classes.items()),'number target runes',len(set(s for s,v in expanded)),'maxlen',max(map(lambda t:len(t[1]),expanded)))
print('expansions with max length',[(s,v) for s,v in expanded if len(v)==max(classes)])
# fixed path contractions, nonoverlapping exact maximum; no crossing orbit boundaries.
def pathcount(z):
 q=np.r_[0,np.cumsum(z)];g=np.r_[0,np.cumsum(P[z])];m=len(z); best=np.zeros(m+1,dtype=int);end=[[] for _ in range(m+1)];num=0
 for k in range(2,min(m,max(classes))+1):
  a=q[k:]-q[:-k];b=g[k:]-g[:-k];good=(a<29)&(P[np.minimum(a,28)]==b)
  for i in np.flatnonzero(good):end[i+k].append((i,k-1));num+=1
 for j in range(1,m+1):best[j]=max([best[j-1]]+[best[i]+k for i,k in end[j]])
 return num,int(best[-1])
for torus in [False,True]:
 for step in [11,99,110]:
  a,b=divmod(step,27);seen=set();paths=[]
  for i in range(729):
   if i in seen:continue
   z=[];j=i
   while j not in seen:
    z.append(j);seen.add(j);j=(((j//27+a)%27)*27+(j%27+b)%27) if torus else (j+step)%729
   paths.append(z)
  for rev in [False,True]:
   v=np.array([pathcount(x[z[::-1] if rev else z]) for z in paths]).sum(0);print('path',torus,step,rev,'candidate/max reduction',v.tolist())
