import numpy as np, json, zipfile, itertools, math, collections
from pathlib import Path
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).with_name('cicada_tools-main.zip'))
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110))); prime_set=set(gp.tolist()); pi={int(v):i for i,v in enumerate(gp)}
def load(i):return json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and f'/{i:03d}_' in n)))
def seq(t):return np.array([a.index(x) for x in t if x in a],int)
def known(i):
 d=load(i); c=seq(''.join(p['text'] for p in d['pages'])); t=d['transformers'][0]; k=seq(t['key']); ix=np.setdiff1d(np.arange(len(c)),t['interrupt_indices']); p=c.copy(); p[ix]=(c[ix]-np.resize(k,len(ix)))%29;return c,p,k,t['interrupt_indices']
def reconstruct(s,n,w):
 # All overlapping sums, not plaintext, enter this calculation.
 delta=np.diff(s); opts=[]; offsets=[]
 for j in range(w):
  ix=np.arange(j,n,w); off=np.r_[0,np.cumsum(delta[ix[:-1]])]; offsets.append(off); opts.append([int(v) for v in gp if all(int(v+d) in prime_set for d in off)])
 sols=[]
 for head in itertools.product(*opts):
  if sum(head)!=s[0]:continue
  v=np.zeros(n,int)
  for j in range(w):v[j::w]=head[j]+offsets[j]
  sols.append(np.array([pi[x] for x in v]))
 return opts,sols
# Unknown mask and key via DFS: skip only when both plain and cipher F, or consume.
def recover(c,p,period):
 dif=(c-p)%29; states={(tuple([-1]*period),0,() )}
 for i,d in enumerate(dif):
  nxt=set()
  for k,phase,skip in states:
   if c[i]==0 and p[i]==0:nxt.add((k,phase,skip+(i,)))
   if k[phase] in (-1,d):
    kk=k if k[phase]==d else k[:phase]+(int(d),)+k[phase+1:];nxt.add((kk,(phase+1)%period,skip))
  states=nxt
  if not states:break
 return states
for i in [1,5]:
 c,p,k,sk=known(i);print('SECTION',i,'length',len(c),'F count',int(sum(c==0)))
 for w in [3,7,13,17,23,29]:
  s=np.convolve(gp[p],np.ones(w,int),'valid');opts,sols=reconstruct(s,len(c),w);print('window',w,'sums',len(s),'chain options',[len(o) for o in opts],'plaintext candidates',len(sols),'exact',len(sols)==1 and np.array_equal(sols[0],p))
  if w==7: recovered=sols
 for q in recovered:
  for L in range(1,30):
   out=recover(c,q,L)
   if out:print('period',L,'solutions',len(out),'key indices and skipped positions (1-based)',[(kk,tuple(j+1 for j in skip)) for kk,phase,skip in sorted(out)][:3],'matches archived key/mask',any(tuple(k)==kk and tuple(sk)==skip for kk,phase,skip in out))
# Reversible power-affine mappings (includes ordinary affine)
q=seq(load(9)['pages'][5]['text']); fr=[q[17:38],q[38:45],q[45:68]];print('ROOTS',[(len(f),int(gp[f].sum())) for f in fr]);
exps=[e for e in range(1,28) if math.gcd(e,28)==1];params=np.array(list(itertools.product(exps,range(1,29),range(29))));powtab=np.array([[pow(x,e,29) for x in range(29)] for e in exps]);base=np.repeat(powtab,28*29,axis=0);maps=(base*params[:,1,None]+params[:,2,None])%29;assert len(np.unique(maps,axis=0))==len(maps);weights=gp[maps]; F=np.stack([np.bincount(f,minlength=29) for f in fr]);vals=weights@F.T
print('power-affine maps',len(maps),'self target survivors',params[np.all(vals==[1033,279,1229],axis=1)].tolist());
for u,v in itertools.permutations([1031,1229,1259],2):
 m=(vals[:,0]==u)&(vals[:,2]==v);print('targets',u,v,'survivors',int(m.sum()),'parameters and B sum',list(zip(params[m].tolist(),vals[m,1].tolist())))
# Independent oracle not available for Branches. Test rank plus invariance classes.
print('rank',np.linalg.matrix_rank(F),'symbols',np.sum(F.sum(0)>0),'lower bound permuting equal nonzero columns',math.prod(math.factorial(n) for n in collections.Counter(tuple(col) for col in F.T if col.sum()).values()))
# Candidate chosen only by two target sums; score on disjoint data, not fit to language.
exec(open(str(Path(__file__).with_name('lp1_branches_followup.py'))).read().split('T={')[0])
counts=np.ones((29,29))
for i in solved:
 v=decode(i);np.add.at(counts,(v[:-1],v[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True));score=lambda v:log[v[:-1],v[1:]].mean()
m=np.array([(5*pow(x,17,29)+21)%29 for x in range(29)]);print('candidate indices',m.tolist());print('fragment score raw/decoded',[(round(score(f),6),round(score(m[f]),6)) for f in fr]);print('page score raw/decoded',[(p['filename'],round(score(r),6),round(score(m[r]),6)) for p,t,r in page_arrays(9)]);print('section score',score(raw(9)),score(m[raw(9)]));print('solved controls score',[(i,round(score(decode(i)),6)) for i in solved]);
# Randomize assignment of runes to three fragments, preserving combined composition. Search same full mapping family.
span=np.concatenate(fr);rng=np.random.default_rng(1031); hits=0; exact_pair=0; total_surv=[]
for _ in range(999):
 r=rng.permutation(span);fc=np.stack([np.bincount(r[:21],minlength=29),np.bincount(r[28:],minlength=29)]);v=weights@fc.T; b=np.isin(v[:,0],[1031,1229,1259])&np.isin(v[:,1],[1031,1229,1259])&(v[:,0]!=v[:,1]);hits+=b.any();exact_pair+=np.any((v[:,0]==1031)&(v[:,1]==1229));total_surv.append(b.sum())
print('null any ordered pair from Parable',hits,'of 999','exact 1031,1229',exact_pair,'mean survivors',np.mean(total_surv))
# Hybrid oracle: overlapping checksums only on prefix; ordinary line sums thereafter.
for i in [1,5]:
 c,p,k,sk=known(i); d0=load(i); lens=[len(seq(l)) for pg in d0['pages'] for l in pg['text'].splitlines() if len(seq(l))]; edges=np.r_[0,np.cumsum(lens)];w=7
 for cutoff in range(1,len(lens)):
  n=int(edges[cutoff]);
  if n<28:continue
  s=np.convolve(gp[p[:n]],np.ones(w,int),'valid');opts,sols=reconstruct(s,n,w)
  if len(sols)!=1:continue
  candidates=[]
  for L in range(1,30):
   res=recover(c[:n],sols[0],L)
   if res:
    candidates=list(res);break
  if len(candidates)!=1:continue
  kk,phase,skip=candidates[0]
  if -1 in kk:continue
  key=np.array(kk); states={(phase,skip)}
  for lo,hi in zip(edges[cutoff:-1],edges[cutoff+1:]):
   block=c[lo:hi]; target=gp[p[lo:hi]].sum(); fs=np.flatnonzero(block==0); nxt=set()
   for bits in itertools.product([0,1],repeat=len(fs)):
    skips=fs[np.array(bits,bool)]; ids=np.setdiff1d(np.arange(len(block)),skips)
    for ph,old in states:
     dec=block.copy();dec[ids]=(dec[ids]-key[(ph+np.arange(len(ids)))%len(key)])%29
     if gp[dec].sum()==target:nxt.add(((ph+len(ids))%len(key),old+tuple(lo+skips)))
   states=nxt
   if not states:break
  print('HYBRID section',i,'prefix length',n,'prefix window checksums',len(s),'remaining line checksums',len(lens)-cutoff,'recovered period',L,'final solutions',len(states),'exact',len(states)==1 and tuple(k)==kk and next(iter(states))[1]==tuple(sk))
  if states:break
