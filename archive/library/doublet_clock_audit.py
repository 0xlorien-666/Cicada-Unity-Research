import zipfile,json,numpy as np
from sympy import primerange
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; seq=lambda t:np.array([a.index(c) for c in t if c in a],int); text=lambda s:''.join(p['text'] for p in D[s]['pages']); primes=np.array(list(primerange(2,50000))); gp=primes[:29]%29

def dec(s):
 x=seq(text(s));
 for tr in D[s]['transformers']:
  mask=np.ones(len(x),bool);mask[tr.get('interrupt_indices',[])]=False
  if tr['type']=='AtbashTransformer':x=28-x
  elif tr['type']=='ShiftTransformer':x=(x+tr['shift'])%29
  elif tr['type']=='VigenereTransformer':x[mask]=(x[mask]-np.resize(seq(tr['key']),mask.sum()))%29
  elif tr['type']=='TotientPrimeTransformer':x[mask]=(x[mask]-primes[:mask.sum()]+1)%29
 return x
f=np.bincount(np.concatenate([dec(s) for s in range(7)]),minlength=29)+1; f=f/f.sum(); delta=(gp[:,None]-gp[None,:])%29
LL=np.log(29*np.bincount(delta.ravel(),weights=(f[:,None]*f[None,:]).ravel(),minlength=29))
for s in range(7,18):
 x=seq(text(s)); rep=np.r_[False,x[1:]==x[:-1]]; print('section',s,'n',len(x),'duplicates',rep.sum(),'compressed',len(x)-rep.sum(),'positions',np.flatnonzero(rep).tolist() if s in [10,15,16,17] else '')
# Use fixed reported U15 rule, no phase fitting. Compare recorded and compressed counter, retaining physical differences, vs removing repeated symbols and recomputing difference.
x=seq(text(10)); n=len(x); rep=np.r_[False,x[1:]==x[:-1]]; d=np.r_[0,np.diff(x)%29]
def stat(d,clock,active):
 ix=np.flatnonzero(active & (clock>=37)&(clock%80>=8)&(clock%80<36)); inv=np.full(clock.max()+1,-1,int); inv[clock[active]]=np.flatnonzero(active); j=inv[clock[ix]-28]; ok=(j>=0); ix=ix[ok];j=j[ok];v=LL[(d[ix]-d[j]-24)%29];return len(v),float(v.mean()),float(v.sum())
print('U15 raw',stat(d,np.arange(n),np.ones(n,bool)))
print('U15 skip duplicate clock',stat(d,np.arange(n)-np.cumsum(rep),~rep))
y=x[~rep];print('U15 delete repeats then difference',stat(np.r_[0,np.diff(y)%29],np.arange(len(y)),np.ones(len(y),bool)))
# If missing duplicates advanced clock, predicted cumulative random drift under a simple iid model.
# calibrate deletion fraction using same written order as section-level count
xs=[seq(text(s)) for s in range(7,16)]; N=sum(map(len,xs)); R=sum(np.sum(q[1:]==q[:-1]) for q in xs); T=N-len(xs); r=R/T;p=1/29; loss=(p-r)/(1-r); print('N',N,'T',T,'R',R,'r',r,'loss',loss,'expected removed',N*loss/(1-loss)); print('U15 expected missing',n*loss/(1-loss),'prob no deletions in 80 raw draws',(1-loss)**80)
# fixed 80 gate per block, and compressed gate; scores shown per groups of 5 original frames
for name,q in [('raw',x),('compressed',y)]:
 d=np.r_[0,np.diff(q)%29];i=np.arange(37,len(q));i=i[(i%80>=8)&(i%80<36)];v=LL[(d[i]-d[i-28]-24)%29];print(name,'groups',[(int(k),len(v[i//400==k]),round(float(v[i//400==k].mean()),5)) for k in np.unique(i//400)])
