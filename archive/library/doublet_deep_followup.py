import zipfile,json,numpy as np
from scipy.stats import fisher_exact,binomtest,chisquare
from sympy import primerange
from collections import defaultdict
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip')
D=[json.loads(z.read(n)) for n in sorted(z.namelist()) if n.endswith('section.json')]
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
seq=lambda t:np.array([a.index(c) for c in t if c in a],int)
text=lambda s:''.join(p['text'] for p in D[s]['pages'])
primes=np.array(list(primerange(2,50000)));gp=primes[:29]%29
rng=np.random.default_rng(330186)
# classify each adjacent pair by all separators between it; preserve page/line boundaries as independent flags
stats=defaultdict(lambda:np.zeros(2,int)); records=[]
for s in range(7,16):
 prev=None; gap=''; vals=[]
 for k,p in enumerate(D[s]['pages']):
  if k:gap+='|'
  for ch in p['text']:
   if ch not in a:gap+=ch;continue
   x=a.index(ch);vals.append(x)
   if prev is not None:
    eq=int(x==prev); word=any(c in gap for c in '-.'); line='\n' in gap;page='|' in gap
    for key in ('all','separator' if word else 'no separator','line' if line else 'no line','page' if page else 'no page','clause' if '.' in gap else 'no clause','F involved' if x==0 or prev==0 else 'no F'):
     stats[key]+=[eq,1]
    records.append((s,prev,x,word,line,page))
   prev=x;gap=''
  
print('Boundary counts (repeat, total)')
for k,v in stats.items():print(k,v.tolist(),round(v[0]/v[1]*100,4))
for k,l in [('separator','no separator'),('line','no line'),('page','no page'),('clause','no clause'),('F involved','no F')]:
 v,w=stats[k],stats[l];print('Fisher',k,fisher_exact([[v[0],v[1]-v[0]],[w[0],w[1]-w[0]]]))
r=np.array(records,int); x=r[:,1];y=r[:,2];print('repeat counts per rune',np.bincount(x[x==y],minlength=29).tolist())
# test equal doublet hazard per predecessor; condition on 86 occurrences
exp=np.bincount(x,minlength=29)*np.sum(x==y)/len(x);obs=np.bincount(x[x==y],minlength=29);score=np.sum((obs-exp)**2/exp);sim=rng.multinomial(sum(obs),exp/sum(exp),size=50000);print('rune dependence statistic',score,'MC p',np.mean(np.sum((sim-exp)**2/exp,axis=1)>=score))
# distinguish pairwise rejection from longer-memory exclusion using ABA conditional on adjacent nonrepeats
N=H=0; runs=0;trip=0
for s in range(7,16):
 x=seq(text(s));mask=(x[1:-1]!=x[:-2])&(x[2:]!=x[1:-1]);N+=sum(mask);H+=sum(mask&(x[2:]==x[:-2]));trip+=sum((x[:-2]==x[1:-1])&(x[1:-1]==x[2:]));runs+=sum(x[1:]==x[:-1])
print('ABA among nonrepeat transitions',H,N,'expected',N/28,'p',binomtest(H,N,1/28).pvalue,'AAA',trip,'expected',sum(len(seq(text(s)))-2 for s in range(7,16))*(runs/stats['all'][1])**2)
# Show collapse changes only zero differences, no nonzero differences
for s in range(7,16):
 x=seq(text(s));diff=np.diff(x)%29; y=x[np.r_[True,diff!=0]]; assert np.array_equal(np.diff(y)%29,diff[diff!=0])
print('nonzero differences invariant across all sections')
# fixed U15 key-link model used previously, score hypothetical inserted hidden duplicates which advance clock
# LL source same as previous audit

def dec(s):
 x=seq(text(s));
 for tr in D[s]['transformers']:
  mask=np.ones(len(x),bool);mask[tr.get('interrupt_indices',[])]=False
  if tr['type']=='AtbashTransformer':x=28-x
  elif tr['type']=='ShiftTransformer':x=(x+tr['shift'])%29
  elif tr['type']=='VigenereTransformer':x[mask]=(x[mask]-np.resize(seq(tr['key']),mask.sum()))%29
  elif tr['type']=='TotientPrimeTransformer':x[mask]=(x[mask]-primes[:mask.sum()]+1)%29
 return x
f=np.bincount(np.concatenate([dec(s) for s in range(7)]),minlength=29)+1;f=f/f.sum();delta=(gp[:,None]-gp[None,:])%29
LL=np.log(29*np.bincount(delta.ravel(),weights=(f[:,None]*f[None,:]).ravel(),minlength=29))
x=seq(text(10));d=np.r_[0,np.diff(x)%29];n=len(d)
# fix originally observed positions, use only pairs which remain valid after added hidden clock positions
# for comparable scale use score per retained pair, not total. Insertion points chosen among gaps uniformly.
def stat(clock):
 inv=np.full(clock[-1]+1,-1,int);inv[clock]=np.arange(n);i=np.flatnonzero((clock>=37)&(clock%80>=8)&(clock%80<36));j=inv[clock[i]-28];good=j>=0;return LL[(d[i[good]]-d[j[good]]-24)%29].mean(),sum(good)
raw=stat(np.arange(n));print('U15 raw',raw)
for m in (1,2,5,10,28,55):
 v=[];counts=[]
 for b in range(3000):
  added=np.bincount(rng.integers(1,n,m),minlength=n);score,c=stat(np.arange(n)+np.cumsum(added));v.append(score);counts.append(c)
 print('hidden insertions',m,'median',np.median(v),'95pct range',np.quantile(v,[.025,.975]),'fraction >= raw',np.mean(np.array(v)>=raw[0]),'mean pairs',np.mean(counts))
