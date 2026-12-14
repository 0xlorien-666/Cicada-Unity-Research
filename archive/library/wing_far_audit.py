from pathlib import Path
import re, numpy as np, sympy as sp, math,itertools,hashlib
R=Path(__file__).parent
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';GP=np.array(list(sp.primerange(2,110)))
raw={int(p):t for p,t in re.findall(r'#(\d+)\n([^#]+)',(R/'wing_transcription.txt').read_text())};P={p:np.array([A.index(c) for c in t if c in A]) for p,t in raw.items()}; x=np.concatenate(list(P.values())); pg=np.repeat(list(P),[len(v) for v in P.values()]); F=x==0
print('Input SHA256',hashlib.sha256((R/'wing_transcription.txt').read_bytes()).hexdigest());assert len(x)==1433 and GP[x].sum()==74431
# Unit data, use whole sentences, heading included, with actual punctuation.
T=''.join(raw.values()).replace('\n',''); cuts=[]; edges=[]; wordcuts=[];i=0;prev=False
for ch in T:
 if ch in A:
  if prev:edges.append(i-1)
  i+=1;prev=True
 else:
  if prev:wordcuts.append(i)
  prev=False
  if ch=='.' and i and (not cuts or cuts[-1]!=i):cuts.append(i)
if cuts[-1]!=i:cuts.append(i)
starts=np.r_[0,cuts[:-1]];ends=np.array(cuts);lens=ends-starts; sums=np.add.reduceat(GP[x],starts);fc=np.add.reduceat(F.astype(int),starts);primes=np.array(list(sp.primerange(2,300000))); prime=np.zeros(300000,bool);prime[primes]=True; odd=sums%2==1; plen=prime[lens];obs=prime[sums]
print('Odd-eligible units: index,length,F,sum,prime-length,prime-sum')
for j in np.flatnonzero(odd):print(j+1,lens[j],fc[j],sums[j],int(plen[j]),int(obs[j]))
print('prime length among eligible',sum(odd&plen),'/',sum(odd),'among prime sums',sum(obs&plen),'/',sum(obs))
# conditional exact randomization using local shuffle, preserving page and F locations.
rng=np.random.default_rng(1211433);N=40000;groups=[np.flatnonzero((pg==p)&~F) for p in raw];joint=0;eligible=0;joint_given=0;tot=0; exactmask=0
for _ in range(N//250):
 q=np.tile(GP[x],(250,1))
 for g in groups:q[:,g]=rng.permuted(q[:,g],axis=1)
 z=prime[np.add.reduceat(q,starts,axis=1)];n=z.sum(1);k=z[:,plen].sum(1)
 joint+=sum((n>=obs.sum())&(k>=sum(obs&plen))); eligible+=sum(n==obs.sum());joint_given+=sum((n==obs.sum())&(k>=sum(obs&plen)));tot+=sum(n>=obs.sum());exactmask+=sum(z[:,obs].all(1))
print('joint tail',joint,N,'prime-count tail',tot,'conditional exactly seven',joint_given,eligible,'fixed selected seven',exactmask)
# p32 punctuation vs actual candidate word boundaries; both F balance and 11-cell alignment.
v=P[32];q=raw[32].replace('\n','');j=0;w=[];prev=False;pun=[]
for ch in q:
 if ch in A:j+=1;prev=True
 else:
  if prev and 0<j<len(v):w.append(j)
  prev=False
  if ch=='.' and 0<j<len(v):pun.append(j)
w=sorted(set(w));bal=[k for k in w if sum(v[:k]==0)==2];align=[k for k in w if k%11==0];print('p32 actual line rune counts',[sum(c in A for c in l) for l in raw[32].splitlines()]);print('p32 punctuation',pun,'word boundaries',len(w),'11-aligned',align,'F-balanced boundaries',bal,'both',sorted(set(align)&set(bal)))
# Get hollow from exact previous script literals, without executing it.
import ast
hsrc=ast.parse((R/'wing_hollow_compare.py').read_text());d={}
for s in hsrc.body:
 if isinstance(s,ast.Assign) and isinstance(s.targets[0],ast.Name) and s.targets[0].id in ['h54','h55']:d[s.targets[0].id]=ast.literal_eval(s.value)
h=np.array([A.index(c) for c in d['h54']+d['h55'] if c in A]); ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel();w=h[ids[ids<232]]; assert len(w)==121 and len(h)==308
# Ring tests: two fixed 11x11 layouts, 6 ring sums, modular 29, primes; control inventory and F positions.
ring=np.maximum(abs(np.arange(11)[:,None]-5),abs(np.arange(11)[None,:]-5)).ravel(); masks=np.array([ring==k for k in range(5,-1,-1)],int)
print('ring size',masks.sum(1).tolist())
for name,seq in [('p32',v),('Hollow',w)]:
 s=masks@GP[seq];print(name,'ring GP',s.tolist(),'prime',prime[s].astype(int).tolist(),'mod29',(s%29).tolist(),'F', (masks@(seq==0)).tolist())
 # fixed two layouts (row-major and serpentine), 3 statistics; compare joint max standardized score with simulated control.
 serp=np.arange(121).reshape(11,11);serp[1::2]=serp[1::2,::-1]; mm=np.stack([masks,masks[:,serp.ravel()]])
 def stat(a):
  z=a@mm.reshape(12,121).T;z=z.reshape(-1,2,6)[:,:,:5];return np.stack([prime[z].sum(2),(z%29==0).sum(2),(z%7==0).sum(2)],-1).reshape(-1,6)
 actual=stat(GP[seq][None])[0];q=np.tile(GP[seq],(20000,1));ix=np.flatnonzero(seq!=0);q[:,ix]=rng.permuted(q[:,ix],axis=1);ns=stat(q);mu=ns[:4000].mean(0);sd=ns[:4000].std(0);zs=(actual-mu)/np.maximum(sd,1e-9);p=(1+sum(((ns[4000:]-mu)/np.maximum(sd,1e-9)).max(1)>=zs.max()))/16001;print(name,'ring family observed',actual.tolist(),'null means',mu.round(3).tolist(),'family p',p)
# Checksum-derived clock: seed from each unit, using independent corpus frequency model. Test only fixed rule family, split early and late before optimizing. No guessed plaintext.
import textblob
f=next(Path(textblob.__file__).parent.rglob('en-spelling.txt'));L=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','NG','OE','D','A','AE','Y','IA','EA'];mp={s.lower():i for i,s in enumerate(L)};mp.update(k=5,q=5,v=1,z=15)
def enc(s):
 out=[];i=0
 while i<len(s):
  ch=s[i:i+2] if s[i:i+2] in mp else s[i];i+=len(ch)
  if ch in mp:out.append(mp[ch])
 return np.array(out,int)
counts=np.ones((29,29))*10
for line in f.read_text().splitlines():
 p=line.split()
 if len(p)==2 and p[1].isdigit():
  a=enc(p[0]);np.add.at(counts,(a[:-1],a[1:]),int(p[1]))
log=np.log2(counts/counts.sum(1,keepdims=True)*29);edge=np.array(edges);tr=edge[(edge+1)<780];te=edge[edge>=780];unit=np.repeat(np.arange(len(lens)),lens);pcount=np.searchsorted(primes,sums,side='right');phi=np.array([int(sp.totient(int(s))) for s in sums]);seeds={'length':lens,'sum':sums,'sum mod29':sums%29,'prime count':pcount,'totient':phi,'F count':fc,'unit start':starts,'unit ordinal':np.arange(1,len(lens)+1)}
# use current unit or previous unit, avoiding dependence on current text in the previous variant; previous first unit seed=0.
res=[]
for sn,sv in seeds.items():
 for prev,skip,direction,offset,stream,sign,reflect in itertools.product([False,True],[False,True],[1,-1],[-1,0,1],['prime','totient','linear'],[-1,1],[False,True]):
  seed=np.r_[0,sv[:-1]] if prev else sv; idx=np.zeros(len(x),int)
  for u,(a,b) in enumerate(zip(starts,ends)):
   active=~F[a:b] if skip else np.ones(b-a,bool);j=np.cumsum(active)-active
   if direction==-1:j=active.sum()-1-j
   idx[a:b]=np.maximum(0,seed[u]+j+offset)
  k=primes[idx] if stream=='prime' else primes[idx]-1 if stream=='totient' else idx
  y=((28-x if reflect else x)+sign*k)%29
  if skip:y[F]=x[F]
  res.append((float(log[y[tr],y[tr+1]].mean()),float(log[y[te],y[te+1]].mean()),(sn,prev,skip,direction,offset,stream,sign,reflect)))
res.sort(reverse=True);print('checksum-clock candidates',len(res),'best training',res[0],'best heldout retrospective',max(res,key=lambda a:a[1]));print('raw train/test',log[x[tr],x[tr+1]].mean(),log[x[te],x[te+1]].mean())
# The exact checksum is independent of transposition, regardless of key.
print('p32 last sentence order multiplicity log10', (math.lgamma(89)-sum(math.lgamma(int(i)+1) for i in np.bincount(v[33:],minlength=29)))/math.log(10))
