from pathlib import Path
import numpy as np,itertools
from collections import Counter
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
D8=seq(D[1]['transformers'][0]['key']); C13=seq(D[5]['transformers'][0]['key'])
def spans(t):
 n=0; start=0; w=[]
 for c in t:
  if c in A:n+=1
  elif c in '-.<>':
   if n>start:w.append((start,n));start=n
 if n>start:w.append((start,n))
 return w
lex=Counter(); sources={}
for s in range(7):
 x=decode(s)
 for l,r in spans(text(s)):
  if r-l>=3:
   w=tuple(x[l:r]);lex[w]+=1;sources.setdefault(w,[]).append((s,l,r))
roman=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','ING','OE','D','A','AE','Y','IA','EA']
def render(x):return ''.join(roman[v] for v in x)
x=seq(text(13));i=np.arange(len(x));y=(x-D8[i%8]+C13[i%13]-1)%29
pagebounds=np.cumsum([0]+[len(seq(p['text'])) for p in D[13]['pages']]);
for l,r in spans(text(13)):
 if r-l>=3 and tuple(y[l:r]) in lex:
  j=np.searchsorted(pagebounds,l,side='right')-1
  print('CUNEIFORM MATCH', 'page',D[13]['pages'][j]['number'],'section span',l,r,'page offset',l-pagebounds[j], 'cipher',render(x[l:r]), 'decoded',render(y[l:r]),'indices',y[l:r].tolist(),'sources',sources[tuple(y[l:r])])
  print('context candidate',render(y[max(0,l-12):l]),'|',render(y[l:r]),'|',render(y[r:r+12]))
print('phase counts',Counter(sum(tuple(((x-D8[(i+a)%8]+C13[(i+b)%13]-1)%29)[l:r]) in lex for l,r in spans(text(13)) if r-l>=3) for a in range(8) for b in range(13)))
# Select among established functions using pre-specified ternary selectors.
from sympy import mobius
maxn=max(len(seq(text(s))) for s in range(7,16));mu=np.array([int(mobius(j)) for j in range(1,maxn+1)])+1
bc=np.ones((29,29));tc=np.zeros((29,29,29))
for s in range(7):
 q=decode(s);np.add.at(bc,(q[:-1],q[1:]),1);np.add.at(tc,(q[:-2],q[1:-1],q[2:]),1)
bp=bc/bc.sum(-1,keepdims=True);L=np.log((tc+8*bp[None,:,:])/(tc.sum(-1,keepdims=True)+8))
ops=['I','Atbash','Atbash+3','DIVINITY','CIRCUMFERENCE','totient','combined']
triples=np.array(list(itertools.permutations(range(len(ops)),3)))
def features(x, page):
 i=np.arange(len(x));f=np.cumsum(x==0);fprev=f-(x==0)
 sels={'mobius-address':mu[:len(x)],'mobius-page-address':mu[i-np.repeat(np.r_[0,np.cumsum(np.bincount(page))[:-1]],np.bincount(page))], 'F-count':fprev%3,'address-mod3':i%3,'page-mod3':page%3,'prime-mod3':P[:len(x)]%3}
 vals=np.array([x,28-x,31-x,x-D8[i%8],x-C13[i%13],x-P[:len(x)]+1,x-D8[i%8]+C13[i%13]-1])%29
 return sels,vals
# split by contiguous section midpoint; exclude crossing trigrams and words.
def sc(y,mask):return L[y[...,:-2],y[...,1:-1],y[...,2:]][...,mask].mean(-1)
rng=np.random.default_rng(122935);B=999
for s in range(7,18):
 x=seq(text(s));pages=np.repeat(np.arange(len(D[s]['pages'])),[len(seq(p['text'])) for p in D[s]['pages']]);i=np.arange(len(x));cut=len(x)//2;tr=i[2:]<cut;te=i[:-2]>=cut; sels,vals=features(x,pages)
 # exact positive control with Möbius selector & three known operations
 if s==16:
  plain=decode(s);sel=sels['mobius-address'];t=np.array([0,1,5]);q=np.choose(sel,[plain,28-plain,(plain+P[:len(x)]-1)%29]);_,vv=features(q,pages);out=vv[t[sel],i];print('PLANTED EXACT',np.array_equal(out,plain));continue
 if s==17:continue
 best=(-np.inf,None,None)
 for name,sel in sels.items():
  yy=vals[triples[:,sel],i];scores=sc(yy,tr);j=int(scores.argmax())
  if scores[j]>best[0]:best=(scores[j],name,triples[j])
 _,name,t=best;sel=sels[name];y=vals[t[sel],i];gain=float(sc(y,te)-sc(x,te));
 # Conditional circular rotations of selector, no refit; preserves ciphertext transitions & original key schedules.
 offsets=rng.integers(1,len(x),B);null=[]
 for batch in np.array_split(offsets,10):
  yy=vals[t[sel[(i[None,:]-batch[:,None])%len(x)]],i];null.extend(sc(yy,te)-sc(x,te))
 wh=[(l,r) for l,r in spans(text(s)) if l>=cut and r-l>=3];hits=[(l,render(y[l:r])) for l,r in wh if tuple(y[l:r]) in lex];rawhits=sum(tuple(x[l:r]) in lex for l,r in wh)
 print('SWITCH',s,'models',len(sels)*len(triples),'selected',name,[ops[z] for z in t], 'test_gain',round(gain,5),'selector_rotation_tail',round((1+sum(np.array(null)>=gain-1e-12))/(B+1),4),'word_hits',hits,'raw',rawhits,'word_denominator',len(wh))
# Fixed F-switch rule selected on the first half of Hollow. Transfer without refitting.
t=np.array([4,6,3]);print('F-SWITCH TRANSFER: CIRCUMFERENCE, combined, DIVINITY')
for s in range(7,16):
 x=seq(text(s));n=len(x);i=np.arange(n);pages=np.repeat(np.arange(len(D[s]['pages'])),[len(seq(p['text'])) for p in D[s]['pages']]);sels,vals=features(x,pages);sel=sels['F-count'];y=vals[t[sel],i];mask=i[:-2]>=n//2 if s==15 else np.ones(n-2,bool);gain=float(sc(y,mask)-sc(x,mask));q=[];fpos=np.flatnonzero(x==0);ntrial=1999
 # randomize positions of interruptions within each page, preserve their counts, ciphertext itself stays fixed
 for batch in range(0,ntrial,100):
  b=min(100,ntrial-batch);switches=np.zeros((b,n),int)
  for p in np.unique(pages):
   ids=np.flatnonzero(pages==p);cnt=np.sum(x[ids]==0)
   if cnt:
    k=np.argpartition(rng.random((b,len(ids))),cnt-1,axis=1)[:,:cnt];switches[np.arange(b)[:,None],ids[k]]=1
  qsel=(np.cumsum(switches,axis=1)-switches)%3;yy=vals[t[qsel],i];q.extend(sc(yy,mask)-sc(x,mask))
 print('TRANSFER',s,'F',len(fpos),'gain',round(gain,5),'page-F-placement-tail',round((1+sum(np.array(q)>=gain-1e-12))/(ntrial+1),4))
 if s==15:
  for l,r in zip(np.r_[0,fpos+1],np.r_[fpos+1,n]):
   if r-l>=3:print('HOLLOW segment',l+1,r,'op',ops[t[sel[l]]],'gain',round(float(L[y[l:r-2],y[l+1:r-1],y[l+2:r]].mean()-L[x[l:r-2],x[l+1:r-1],x[l+2:r]].mean()),5))
