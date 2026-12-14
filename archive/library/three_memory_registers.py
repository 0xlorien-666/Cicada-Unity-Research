import zipfile,json,re,numpy as np
from pathlib import Path
from scipy.stats import fisher_exact
from sympy import primerange
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
P={p['number']:p['text'] for s in range(7,18) for p in D[s]['pages'] if p['number']<56}
def seq(t):return np.array([a.index(c) for c in t if c in a],int)
W={p:[w for t in re.split(r'[-.<>0-9]+',P[p]) if len(w:=seq(t))] for p in P}
# Exact observed counts and word rotations that preserve composition, circular ordering, and adjacent doublet and echo counts.
rng=np.random.default_rng(3301);B=20000
obs=np.zeros((2,2,2),int);null=np.zeros((B,2,2,2),int)
# Table parity x any adjacent doublet within the five movements x echo
for p,ws in W.items():
 for w in ws:
  if len(w)<6:continue
  b=w.sum()%2
  def feat(x):
   e=x[5:]==x[:-5]; d=x[1:]==x[:-1]; nearby=np.convolve(d.astype(int),np.ones(5,int),'valid')>0
   return np.bincount(nearby.astype(int)*2+e,minlength=4).reshape(2,2)
  o=feat(w);obs[b]+=o
  ds=(w[1:]==w[:-1]).sum();es=(w[5:]==w[:-5]).sum()
  if ds and es:
   pools=[]
   for _ in range(20):
    vv=w[np.argsort(rng.random((2048,len(w))),axis=1)]
    ok=((vv[:,1:]==vv[:,:-1]).sum(1)==ds)&((vv[:,5:]==vv[:,:-5]).sum(1)==es)
    pools.extend(vv[ok]);
    if len(pools)>=256:break
   print('overlap control pool',p,len(w),len(pools))
   pool=np.array([feat(v) for v in pools]) if len(pools) else o[None,:,:]
  else:pool=np.array([feat(v) for j in range(len(w)) if ((v:=np.roll(w,j))[1:]==v[:-1]).sum()==ds and (v[5:]==v[:-5]).sum()==es]);
  null[:,b]+=pool[rng.integers(len(pool),size=B)]
print('parity x doublet in five-step window x echo [no,yes]',obs.tolist()); print('control means',null.mean(0).round(3).tolist())
for b in range(2):
 v=obs[b,1,1]; q=null[:,b,1,1];print('parity',b,'overlap',v,'expected',q.mean(),'two-sided randomization p',min(1,2*min((1+sum(q>=v))/(B+1),(1+sum(q<=v))/(B+1))))
# Fixed U15 source/dest masks: report phase [8,36), heading 9; source 28 positions back, no unknown initial differential.
x=np.concatenate([seq(P[p]) for p in range(15,23)]);wid=[];bp=[]; pp=[];jword=[]
for p in range(15,23):
 for w in W[p]:
  wid.extend([len(wid)]*len(w));bp.extend([w.sum()%2]*len(w));pp.extend([p]*len(w));jword.extend(range(len(w)))
wid=np.array(wid);bp=np.array(bp);pp=np.array(pp);jword=np.array(jword);assert len(x)==len(wid)==1903
idx=np.arange(len(x));dest=(idx%80>=8)&(idx%80<36)&(idx>=37);src=np.zeros(len(x),bool);src[idx[dest]-28]=1;zone=np.where(dest,2,np.where(src,1,0));echo=(x==np.roll(x,5))&(jword>=5);dbl=(x==np.roll(x,1))&(idx>0)
for k in range(3):
 for b in range(2):
  m=(zone==k)&(bp==b)&(jword>=5);print('U15 zone',k,'parity',b,'echo',echo[m].sum(),'of',m.sum())
# Comparison of delay likelihood in windows with and without observed echoes. Uniform GP letters as a conservative model.
G=np.array(list(primerange(2,110)))%29; f=np.bincount(G,minlength=29)/29
L=29*np.bincount(((G[:,None]-G[None,:])%29).ravel(),minlength=29)/29**2
# reuse scores for single steps, conditioning on zone. Circular shift scores within each page's eligible target rows.
d=np.r_[0,np.diff(x)%29];t=idx[dest];score=np.log(L[(d[t]-d[t-28]-24)%29]);print('U15 delay pairs',len(t),'logLR uniform GP',score.sum());
for name,mask in [('echo target',echo[t]),('echo source',echo[t-28]),('doublet target or source',dbl[t]|dbl[t-28]),('even word target',bp[t]==0)]:
 if not mask.any() or mask.all():continue
 obsval=score[mask].mean()-score[~mask].mean(); sim=np.tile(score,(B,1))
 for p in range(15,23):
  loc=np.flatnonzero(pp[t]==p);n=len(loc)
  if n:sim[:,loc]=score[loc[(np.arange(n)[None,:]+rng.integers(n,size=(B,1)))%n]]
 q=sim[:,mask].mean(1)-sim[:,~mask].mean(1);print(name,'N',mask.sum(),'contrast',obsval,'null mean',q.mean(),'two-sided p',(1+sum(abs(q-q.mean())>=abs(obsval-q.mean())))/(B+1))
# Sum of five consecutive linked key steps: distribution for 5 independent prime differences.
q=L/29; q5=np.fft.ifft(np.fft.fft(q)**5).real
print('5 independent prime-difference sum distribution min max',q5.min(),q5.max(),'uniform',1/29,'TV',abs(q5-1/29).sum()/2)
# Empirical full linked five-step windows: same-word echo at both endpoints, target and source.
valid=np.array([i for i in t if dest[i-4:i+1].all() and jword[i]>=5 and jword[i-28]>=5]);print('full linked windows in words on both sides',len(valid),'echo target',echo[valid].sum(),'source',echo[valid-28].sum(),'both',sum(echo[valid]&echo[valid-28]))
