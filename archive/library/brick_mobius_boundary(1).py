import zipfile,json,re,numpy as np
from sympy import primerange
from collections import Counter
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; seq=lambda t:np.array([a.index(c) for c in t if c in a],int); text=lambda s:''.join(p['text'] for p in D[s]['pages']); primes=np.array(list(primerange(2,50000))); gp=primes[:29]%29
P={p['number']:p['text'] for s in range(7,18) for p in D[s]['pages']}; lens=[len(seq(P[i])) for i in range(58)]; starts=np.r_[0,np.cumsum(lens)]; book=np.concatenate([seq(P[i]) for i in range(58)]); off=848; end=9519; boundary=int(starts[15]); m=book[off:end].reshape(299,29)
print('span',off,end,'boundary',boundary,'row',divmod(boundary-off,29));print('Parable len',lens[57]); print('Other solved page length',lens[56]);
for i in (3,8,15,23,27,33,40,54): print('section',i,'coordinates',divmod(int(starts[i])-off,29))
for row in (7,30,37,60,67,88,95,204,214,299):
 n=off+29*row; p=int(np.searchsorted(starts,n,side='right')-1); print('candidate row',row,'page',p,'local index',n-starts[p])
# Count exact row aligned boundaries for all possible origins mod29 (page boundaries within span); compare fixed origin
inside=starts[(starts>off)&(starts<end)]; residues=(inside-off)%29; print('Internal page boundary residues',Counter(residues)); print('aligned',sum(residues==0),'out of',len(inside),'mean',len(inside)/29)
# Actual delay line: fixed U15 start, target phase [8,36), source 28 earlier. Exclude heading and any cross-region pairs.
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
LL=np.stack([np.log(29*np.bincount(delta.ravel(),weights=(w[:,None]*w[None,:]).ravel(),minlength=29)) for w in [f,np.ones(29)/29]])
d=np.r_[0,np.diff(book)%29]; rng=np.random.default_rng(330195); B=10000
for label,lo,hi in [('pre',off,boundary),('U15',boundary+9,int(starts[23])),('post',int(starts[23]),end)]:
 ix=np.arange(lo+28,hi); e=ix[((ix-boundary)%80>=8)&((ix-boundary)%80<36)]; src=e-28
 obs=LL[:,(d[e]-d[src]-24)%29].mean(1); q=rng.permuted(np.tile(d[lo:hi],(B,1)),axis=1); sim=LL[:,(q[:,e-lo]-q[:,src-lo]-24)%29].mean(2); p=(1+(sim>=obs[:,None]).sum(1))/(B+1)
 scores=[]
 for phase in range(80):
  j=ix[((ix-boundary-phase)%80>=8)&((ix-boundary-phase)%80<36)]; scores.append(LL[0,(d[j]-d[j-28]-24)%29].mean())
 print('fixed delay',label,'pairs',len(e),'mean log likelihood',obs,'p',p,'phase rank',1+sum(np.array(scores)>scores[0]),'best offset',np.argmax(scores))
 # compare fixed delay to grid-specific 28 and 29 lags, gate maintained
 for lag in (27,28,29,30):
  j=e[e-lag>=lo]; print(' lag',lag,'score',LL[0,(d[j]-d[j-lag]-24)%29].mean())
# fixed phase continues backward/forward from U15; compare U15 physical row boundaries
ix=np.arange(boundary+37,starts[23]); e=ix[((ix-boundary)%80>=8)&((ix-boundary)%80<36)]; cols=(e-off)%29
print('U15 covered target columns',len(np.unique(cols)), 'count range',np.bincount(cols,minlength=29).min(),np.bincount(cols,minlength=29).max(),'80 row/col',divmod(80,29))
# Compare 95 Parable columns to potential page boundary numbers; no new choice of parameter.
print('Parable row landmarks', [7,37,67,95]); print('row positions in parable at page boundary',[(int((s-off)//29),int((s-off)%29)) for s in inside if s<=boundary]); print('3301,1033 residues',3301%29,1033%29)
# Inspect all shift values at the already fixed gate, separately before, inside and after U15.
for label,lo,hi in [('pre',off,boundary),('U15',boundary+9,int(starts[23])),('post',int(starts[23]),end)]:
 ix=np.arange(lo+28,hi); e=ix[((ix-boundary)%80>=8)&((ix-boundary)%80<36)]; dlt=(d[e]-d[e-28])%29
 sc=np.array([LL[0,(dlt-k)%29].mean() for k in range(29)]); print('shift ranks',label,'24 rank',1+sum(sc>sc[24]),'top',[(int(k),round(float(sc[k]),5)) for k in sc.argsort()[-3:][::-1]])
# Check whether early and late cycles agree on the known shift, with no phase fit.
for label,lo,hi in [('U15 first half',boundary+9,boundary+951),('U15 second half',boundary+951,int(starts[23]))]:
 ix=np.arange(lo+28,hi); e=ix[((ix-boundary)%80>=8)&((ix-boundary)%80<36)]; dlt=(d[e]-d[e-28])%29; sc=np.array([LL[0,(dlt-k)%29].mean() for k in range(29)]); print(label,'pairs',len(e),'shift24 score',sc[24],'shift rank',1+sum(sc>sc[24]),'top shift',sc.argmax())
