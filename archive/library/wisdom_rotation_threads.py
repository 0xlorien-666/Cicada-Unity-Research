from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import product
from scipy.stats import binomtest
rng=np.random.default_rng(42129)
letters='F U TH O R C G W H N I J EO P X S T B E M L NG OE D A AE Y IA EA'.split();t='ILCHPAXJWTOGFERSQKYZBMVDNU&'
v=np.array([[t.index(s[0]),t.index(s[-1])] for s in letters]);D=np.array([len(s)==2 for s in letters]);S=~D
tr=lambda q:np.stack((q//9,q//3%3,q%3),axis=-1)
add=np.where(D,v.sum(1)%27,v[:,0]);no=np.where(D,((tr(v[:,0])+tr(v[:,1]))%3)@np.array([9,3,1]),v[:,0]);op=(v[:,0]-v[:,1])%27;td=((tr(v[:,0])-tr(v[:,1]))%3)@np.array([9,3,1]);
print('mapping distinct',len(set(add)),len(set(no)), 'digraph subtract distinct',len(set(op[D])),len(set(td[D])))
for x in [add,no]: print('collision groups',[(t[j],[letters[k] for k in np.flatnonzero(x==j)]) for j in np.unique(x) if sum(x==j)>1]);print('unused', [t[j] for j in range(27) if j not in x])
# single-letter value or digraph sum, plus direction flag and carry signature: test exact recovery
for name,x in [('sum',add),('tritadd',no)]:
 for flag,y in [('type',D.astype(int)),('type_direction',np.where(D,np.where(v[:,0]>v[:,1],2,1),0)),('type_difference',np.where(D,op+1,0))]: print('encoding',name,flag,len(set(zip(x,y))))
# Predict known F skip labels from trit state. train on two sections, evaluate the third. Compare to random alphabet attribution, equal model search.
I=[1,5,16]; R=[raw(i) for i in I];F=[np.flatnonzero(r==0) for r in R];Y=[np.isin(f,d[i][1]['transformers'][0]['interrupt_indices']) for i,f in zip(I,F)]
def models(v):
 add=np.where(D,v.sum(1)%27,v[:,0]);no=np.where(D,((tr(v[:,0])+tr(v[:,1]))%3)@np.array([9,3,1]),v[:,0]);op=(v[:,0]-v[:,1])%27;td=((tr(v[:,0])-tr(v[:,1]))%3)@np.array([9,3,1]);m=[]
 for name,x in [('add',add),('no',no),('sub',np.where(D,op,v[:,0])),('tritsub',np.where(D,td,v[:,0]))]:
  for mode in ['parity','trit0','trit1','trit2','Falias']:
   y=(x%2==1) if mode=='parity' else (x==x[0]) if mode=='Falias' else (tr(x)[:,int(mode[-1])]==1)
   for only in [0,1]:
    mask=y.copy() & (D if only else True);mask[0]=False
    m.append(mask)
 m=np.array(m,int); pred=[]
 for r,f,y in zip(R,F,Y):
  cum=np.cumsum(m[:,r],axis=1)[:,f]%2;p=np.concatenate((cum,1-cum)).astype(bool);pred.append((p[:,y].mean(1)+(~p[:,~y]).mean(1))/2)
 return np.array(pred)
A=models(v);print('state candidates',A.shape[1],'exact per',np.sum(A==1,axis=1).tolist(),'universal',np.sum(np.all(A==1,axis=0)))
def hold(A):return np.array([A[i,np.delete(A,i,axis=0).mean(0).argmax()] for i in range(3)])
h=hold(A); print('heldout BA',h,'mean',h.mean(),'pooled max',A.mean(0).max());null=[]
for _ in range(999):null.append(hold(models(rng.permutation(27)[v])).mean())
print('state random alphabet heldout',sum(np.array(null)>=h.mean()),999)
# actual binary
z2=zipfile.ZipFile(Path(__file__).with_name('iddqd-master.zip'));w=np.frombuffer(z2.read(next(n for n in z2.namelist() if n.endswith('/wisdom'))),dtype=np.uint8).astype(int)
print('file',len(w),'rotations',[pow(29,k,421) for k in range(5)])
# 4 layouts: contiguous words vs interleaved words, both endian. zero-based x=0..420. 
W=[];lab=[]
for endian in [0,1]:
 a0,b0=w.reshape(-1,2).T;u=a0+256*b0 if endian else 256*a0+b0
 for lay in [0,1]:
  arr=u.reshape(4,421) if lay==0 else u.reshape(421,4).T
  W.append(arr);lab.append((endian,lay))
W=np.array(W)
# multiplicative-cycle ordering, natural x order, generator order
x=np.arange(1,421);g=np.array([pow(2,i,421) for i in range(420)]);seen=set();orb=[]
for i in x:
 if i not in seen:
  o=[int(i*pow(29,k,421)%421) for k in range(4)];orb+=o;seen.update(o)
orb=np.array(orb);print('orbits',len(seen)//4,'first',orb[:12].tolist())
# check actual file rotation alignment: centered correlation between successive channels under rotations. compare maximum across all layouts and directions under shuffled rows.
def corr(A):
 out=[]
 for u in A:
  for direction in [-1,1]:
   p=pow(29,direction%4,421);j=x*p%421
   out.append(np.mean([np.corrcoef(u[k,x],u[(k+1)%4,j])[0,1] for k in range(4)]))
 return np.array(out)
obs=corr(W);print('rotation corr',obs.round(5).tolist(),'maxabs',abs(obs).max());h=0
for _ in range(999):
 B=W[:,:,rng.permutation(421)];h+=abs(corr(B)).max()>=abs(obs).max()
print('corr null',h,999)
# test Cuneiform keys via preserving four channels, dropping x=0 individually; select first 3 pages, evaluate remaining 4.
c=np.ones((29,29));
for i in solved:
 r=decode(i);np.add.at(c,(r[:-1],r[1:]),1)
Q=np.log(c/c.sum(1,keepdims=True))-np.log(c.sum(0)/c.sum());y=raw(13);cut=sum(len(r) for _,_,r in list(page_arrays(13))[:3]);
score=lambda a:Q[a[...,:-1],a[...,1:]].mean(-1)
K=[];names=[]
for wi,U in enumerate(W):
 for order,xx in [('natural',x),('generator',g),('orbits',orb)]:
  for rot in [0,1,-1]:
   A=np.array([U[k,xx*pow(29,(k*rot)%4,421)%421] for k in range(4)])
   for reduce,B in [('word',A),('field',A%421),('lowbyte',A%256),('highbyte',A//256)]:
    for read,arr in [('block',B.ravel()),('interleave',B.T.ravel())]:
     for sign in [-1,1]: K.append(sign*arr%29);names.append((lab[wi],order,rot,reduce,read,sign))
K=np.array(K);train=score((y[:cut]+K[:,:cut])%29);ix=train.argmax();test=score((y[cut:]+K[ix,cut:])%29);base=score(y[cut:]);print('key models',len(K),'winner',names[ix],'train',train[ix],'test',test,'base',base);hits=0
for _ in range(499):
 kk=np.roll(K,int(rng.integers(1,1680)),axis=1);i=score((y[:cut]+kk[:,:cut])%29).argmax();hits+=score((y[cut:]+kk[i,cut:])%29)>=test
print('key null',hits,499)
print('orders 20,29,159',*[int(sp.n_order(i,421)) for i in [20,29,159]])
print('159 cycle',[pow(159,k,421) for k in range(12)])
print('page number sum',sum([11,17,21,25,41,44]));print('14 15 rotations',14*29%421,15*29%421)
# 12-orbit order fixed by 20*29. 35 orbits of 12. Test with same heldout split.
seen=set();o12=[]
for i in x:
 if i not in seen:
  o=[int(i*pow(159,k,421)%421) for k in range(12)];o12+=o;seen.update(o)
o12=np.array(o12);K=[];names=[]
for wi,U in enumerate(W):
 for rot in [0,1,-1]:
  for order,xx in [('12orbit',o12),('12orbitT',o12.reshape(35,12).T.ravel())]:
   A=np.array([U[k,xx*pow(159,(k*rot)%12,421)%421] for k in range(4)])
   for red,B in [('word',A),('field',A%421)]:
    for read,arr in [('block',B.ravel()),('interleave',B.T.ravel())]:
     for sign in [-1,1]:K.append(sign*arr%29);names.append((lab[wi],rot,order,red,read,sign))
K=np.array(K);train=score((y[:cut]+K[:,:cut])%29);ix=train.argmax();test=score((y[cut:]+K[ix,cut:])%29);hits=0
for _ in range(499):
 kk=np.roll(K,int(rng.integers(1,1680)),axis=1);i=score((y[:cut]+kk[:,:cut])%29).argmax();hits+=score((y[cut:]+kk[i,cut:])%29)>=test
print('12orbit models',len(K),'winner',names[ix],'train',train[ix],'test',test,'baseline',base,'null',hits,499)
