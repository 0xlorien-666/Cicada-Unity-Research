from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
import itertools
from scipy.stats import binomtest
letters='F U TH O R C G W H N I J EO P X S T B E M L NG OE D A AE Y IA EA'.split()
t='ILCHPAXJWTOGFERSQKYZBMVDNU&';D=np.array([i for i,s in enumerate(letters) if len(s)==2]);S=np.array([i for i,s in enumerate(letters) if len(s)==1]); vv=np.array([[t.index(s[0]),t.index(s[-1])] for s in letters]);dig=lambda v:np.array([(v//9)%3,(v//3)%3,v%3]).T
tr=dig(vv[:,0]);tr2=dig(vv[:,1]);weights=np.array([9,3,1]);
for nm,vals in [('sum27',vv.sum(1)%27),('difference27',(vv[:,0]-vv[:,1])%27),('tritadd',((tr+tr2)%3)@weights),('tritsub',((tr-tr2)%3)@weights)]:
 print(nm,[(letters[i],int(vals[i]),t[vals[i]]) for i in D])
# compare random attributions, preserve component sharing and single letter set
rng=np.random.default_rng(23127);N=99999;hits=hitsf=0;counts=np.zeros(8,int)
for _ in range(N):
 v=rng.permutation(27);single=v[vv[S,0]];dv=(v[vv[D,0]]+v[vv[D,1]])%27;n=int(np.isin(dv,single).sum());counts[n]+=1;hits+=n==7;hitsf+=n==7 and dv[0]==v[t.index('F')]
print('random letters count distribution',counts.tolist(),'all7',hits,'all7+TH=F',hitsf,'N',N)
# Known plaintext score, exclude cross, use independently solved sections
c=np.ones((29,29));
for i in solved:
 v=decode(i);np.add.at(c,(v[:-1],v[1:]),1)
l=np.log(c/c.sum(axis=1,keepdims=True));m=c.sum(axis=0);adj=l-np.log(m/m.sum())[None,:]
def score(v):return adj[v[...,:-1],v[...,1:]].mean(-1)
# cross 27x27, fixed Crowley-derived coordinate key, modulo 29 rune shifts. 4 operations x 8 grid symmetries x 2 signs x 2 index conventions
coords=np.arange(27);R,C=np.meshgrid(coords,coords,indexing='ij');rd=dig(R);cd=dig(C);keys=[];names=[]
# coordinate letter in TQ -> GP index (unrepresented letters use explicit aliases, & zero)
lookup={s:i for i,s in enumerate(letters)};lookup.update(K=lookup['C'],Q=lookup['C'],V=lookup['U'],Z=lookup['S']);mp=np.array([lookup.get(s,0) for s in t]);
for nm,base in [('sum',(R+C)%27),('diff',(R-C)%27),('tritadd',((rd+cd)%3)@weights),('tritsub',((rd-cd)%3)@weights)]:
 for transpose,flipr,flipc in itertools.product([0,1],repeat=3):
  k=base.T if transpose else base;k=k[::-1] if flipr else k;k=k[:,::-1] if flipc else k
  for typ,b in [('direct',k),('GP',mp[k])]:
   for sign in [-1,1]: keys.append((sign*b.ravel())%29);names.append((nm,transpose,flipr,flipc,typ,sign))
K=np.array(keys);x=raw(7);sc=score((x+K)%29);idx=sc.argmax();print('cross',len(K),'base',score(x),'best',sc[idx],names[idx]);hits=0
bounds=np.cumsum([0]+[len(r) for _,_,r in page_arrays(7)])
for _ in range(999):
 y=x.copy()
 for lo,hi in zip(bounds[:-1],bounds[1:]):
  ix=np.arange(lo,hi);ix=ix[x[ix]!=0];y[ix]=rng.permutation(y[ix])
 hits+=score((y+K)%29).max()>=sc[idx]
print('cross null',hits,999)
# Wisdom -> 1680 Cuneiform; four possible 16-bit channels using end trimming 4 words, byte sums, XOR, endian, and prime/totient count channels.
z2=zipfile.ZipFile(Path(__file__).with_name('iddqd-master.zip'));n=next(n for n in z2.namelist() if n.endswith('/wisdom'));w=np.frombuffer(z2.read(n),dtype=np.uint8);f=np.frombuffer(z2.read(n[:-6]+'folly'),dtype=np.uint8);print('wisdom',len(w),'equal',np.array_equal(w,f));y=raw(13);assert len(y)==1680
keys=[];names=[]
for layout,arr in [('pairs',w.reshape(-1,2)),('halves',w.reshape(2,-1).T)]:
 a0,b0=arr.astype(int).T
 for nm,v in [('be',256*a0+b0),('le',a0+256*b0),('sum',a0+b0),('xor',a0^b0),('diff',a0-b0),('first',a0),('second',b0)]:
  for rev in [False,True]:
   vv0=v[::-1] if rev else v
   for off in range(5):
    for sign in [-1,1]:keys.append((sign*vv0[off:off+1680])%29);names.append((layout,nm,rev,off,sign))
K=np.array(keys);cut=sum(len(r) for _,_,r in list(page_arrays(13))[:3]);sc=score((y[:cut]+K[:,:cut])%29);ix=sc.argmax();out=score((y[cut:]+K[ix,cut:])%29);base=score(y[cut:]);print('wisdom models',len(K),'train',cut,'winner',names[ix],'train',sc[ix],'holdout',out,'holdout baseline',base);hits=0
# random circular shift of original binary word alignment across both train/test, preserves byte stats
for _ in range(499):
 kk=np.roll(K,int(rng.integers(1,1680)),axis=1);j=score((y[:cut]+kk[:,:cut])%29).argmax();hits+=score((y[cut:]+kk[j,cut:])%29)>=out
print('wisdom holdout null',hits,499)
# 4*(29^2+1): each block can be 1 extra byte plus 29x29 lookup. Fit only first 3 pages then evaluate fixed model.
M=[];names=[]
for layout,blocks in [('contiguous',w.reshape(4,842)),('interleaved',w.reshape(842,4).T)]:
 for trim in [0,1]:
  tables=blocks[:,trim:trim+841].reshape(4,29,29).astype(int)
  for k,b in enumerate([*tables,tables.sum(0),np.bitwise_xor.reduce(tables,axis=0)]):
   for transpose in [0,1]:
    for sign in [-1,1]:M.append((sign*(b.T if transpose else b))%29);names.append((layout,trim,k,transpose,sign))
M=np.array(M);print('matrix models',len(M));prev=np.r_[0,y[:-1]];cur=y;K=M[:,prev,cur];sc=score((y[:cut]+K[:,:cut])%29);ix=sc.argmax();out=score((y[cut:]+K[ix,cut:])%29);print('matrix winner',names[ix],'train',sc[ix],'holdout',out,'baseline',base);hits=0
for _ in range(499):
 p=rng.permutation(29);q=rng.permutation(29);KK=M[:,p[prev],q[cur]];j=score((y[:cut]+KK[:,:cut])%29).argmax();hits+=score((y[cut:]+KK[j,cut:])%29)>=out
print('matrix null',hits,499)
