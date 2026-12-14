from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
from scipy.stats import chi2_contingency, binomtest
rng=np.random.default_rng(3301)
log=np.full(29,-1,int)
for k in range(28):log[pow(27,k,29)]=k
# Fixed periods from earlier report. Use within-page transitions only.
for s,lag in [(9,8),(10,28),(10,80),(12,28),(13,80),(15,50)]:
 data=[]
 for p in D[s]['pages']:
  q=seq(p['text']).astype(int); k=log[np.diff(q)%29]; a,b=k[:-lag],k[lag:]; mask=(a>=0)&(b>=0); data.append((a[mask],b[mask]))
 a,b=map(np.concatenate,zip(*data)); n=len(a)
 print('section',s,'lag',lag,'nonzero pairs',n)
 for m in (4,7):
  ob=np.sum(a%m==b%m); null=[]
  for _ in range(4000):
   # global random relabeling of nonzero differences: preserve exact repeat/transition graph
   perm=rng.permutation(28)%m;null.append(np.sum(perm[a]==perm[b]))
  mu=np.mean(null);pv=(1+sum(abs(np.array(null)-mu)>=abs(ob-mu)))/(1+len(null));print('  mod',m,'observed',ob,'nullmean',round(mu,2),'two-sided p',round(pv,4))
# Wing fixed lag-28 reported deficit. Check class after removing preselected difference 20.
s=12;lag=28
q=seq(text(s)).astype(int);d=(q[lag:]-q[:-lag])%29
print('Wing concatenated lag28 histogram',np.bincount(d,minlength=29).tolist())
for m in (4,7):
 k=log[d];k=k[(d!=0)&(d!=20)]; count=np.bincount(k%m,minlength=m); targets=log[20]%m; expected=len(k)*(28//m-1)/27; print('Wing excluding 20 mod',m,'counts',count.tolist(),'target',targets,'expected conditional',round(expected,2),'p',binomtest(int(count[targets]),len(k),(28//m-1)/27).pvalue)
# Roots separator periodicity: count hyphens and clause dots after each rune, dedup, no final page edge. body offset 12.
rows=[];off=0
for p in D[9]['pages']:
 q=seq(p['text']).astype(int);sep=set();i=0
 for c in p['text']:
  if c in A:i+=1
  elif c in '-.' and i>0:sep.add(i)
 for i in range(1,len(q)):
  if off+i<=12:continue
  rows.append((p['number'],(off+i-12)%8, int(i in sep),log[(q[i]-q[i-1])%29]))
 off+=len(q)
r=np.array(rows);print('Roots per page sep phase counts, exposures, preferred vs rest')
for p in range(8,15):
 t=r[r[:,0]==p];print(p,np.bincount(t[t[:,2]==1,1],minlength=8).tolist(),np.bincount(t[:,1],minlength=8).tolist())
# Train phase on alternating pages, held-out other pages; include page12 in training (known exception).
train=r[r[:,0]%2==0];test=r[r[:,0]%2==1]
rate=lambda t:np.bincount(t[t[:,2]==1,1],minlength=8)/np.bincount(t[:,1],minlength=8)
print('phase rates train',rate(train),'test',rate(test),'correlation',np.corrcoef(rate(train),rate(test))[0,1])
# Conditional test: is the separator related to the 4- or 7-channel after accounting for phase, page? preserve both by shuffling separator indicators within strata.
t=r[r[:,3]>=0];groups=[np.flatnonzero((t[:,0]==p)&(t[:,1]==j)) for p in range(8,15) for j in range(8)]
for m in (4,7):
 k=t[:,3]%m;y=t[:,2];exp=np.zeros(m)
 for ids in groups:
  if len(ids):exp+=np.bincount(k[ids],minlength=m)*y[ids].mean()
 ob=np.bincount(k,weights=y,minlength=m);stat=np.sum((ob-exp)**2/exp);null=[]
 for _ in range(4000):
  yy=y.copy()
  for ids in groups:yy[ids]=rng.permutation(yy[ids])
  nn=np.bincount(k,weights=yy,minlength=m);null.append(np.sum((nn-exp)**2/exp))
 print('Roots conditional sep vs mod',m,'observed',ob.tolist(),'expected',exp.round(2).tolist(),'p',(1+sum(np.array(null)>=stat))/(1+len(null)))
# Roots boundary rhythm vs 809 geometric mapping. Use actual gap addresses, no gaps across pages.
Y=np.full(1729,-1,int);phase=np.full(1729,-1,int);pg=np.full(1729,-1,int);off=0
for p in D[9]['pages']:
 q=seq(p['text']);sep=set();i=0
 for c in p['text']:
  if c in A:i+=1
  elif c in '-.' and i>0:sep.add(i)
 for i in range(1,len(q)):
  if off+i<=12:continue
  a=off+i-1;Y[a]=int(i in sep);phase[a]=(off+i-12)%8;pg[a]=p['number']
 off+=len(q)
groups=[np.flatnonzero((pg==p)&(phase==j)) for p in range(8,15) for j in range(8)]
ix=np.arange(1729)
# preserve per-page phase counts; do not rediscover known period.
for mult in (809,666):
 j=(1+mult*(ix-1))%1729; m=(Y>=0)&(Y[j]>=0)&(j!=ix); a=ix[m];b=j[m];obs=np.sum(Y[a]*Y[b]);null=[]
 for _ in range(10000):
  yy=Y.copy()
  for ids in groups:yy[ids]=rng.permutation(yy[ids])
  null.append(np.sum(yy[a]*yy[b]))
 print('Roots gap overlap mult',mult,'pairs',len(a),'observed',obs,'nullmean',np.mean(null),'upper p',(1+sum(np.array(null)>=obs))/(1+len(null)))
# Compare phase rhythm global vs resets: choose phase on even pages, test odd pages using Bernoulli likelihood.
rr=[];off=0
for p in D[9]['pages']:
 q=seq(p['text']);i=0;sep=set();line=0;ln={}
 for c in p['text']:
  if c in A:i+=1;ln[i]=line;line+=1
  elif c in '-.' and i>0:sep.add(i)
  elif c=='\n':line=0
 for i in range(1,len(q)):
  if off+i>12:rr.append([p['number'],int(i in sep),(off+i-12)%8,i%8,(ln[i]+1)%8])
 off+=len(q)
rr=np.array(rr);tr=rr[rr[:,0]%2==0];te=rr[rr[:,0]%2==1];base=tr[:,1].mean();ll0=np.sum(te[:,1]*np.log(base)+(1-te[:,1])*np.log(1-base));print('Roots held-out baseline',ll0)
for col,name in [(2,'section'),(3,'page'),(4,'line')]:
 rates=(np.bincount(tr[:,col],weights=tr[:,1],minlength=8)+1)/(np.bincount(tr[:,col],minlength=8)+2);pr=rates[te[:,col]];ll=np.sum(te[:,1]*np.log(pr)+(1-te[:,1])*np.log(1-pr));print('Roots reset',name,'heldout gain nats',ll-ll0,'rates',rates.round(3).tolist())
# Does global phase add predictive power once distance since prior separator is known?
# Crossfit on alternating pages; categorical smoothed hazard per capped gap and phase.
from scipy.special import expit
from scipy.optimize import minimize
rows=[];off=0
for p in D[9]['pages']:
 q=seq(p['text']);i=0;sep=set();
 for c in p['text']:
  if c in A:i+=1
  elif c in '-.' and i>0:sep.add(i)
 last=0
 for i in range(1,len(q)):
  if off+i>12:rows.append((p['number'],int(i in sep),(off+i-12)%8,min(i-last,10)))
  if i in sep:last=i
 off+=len(q)
r=np.array(rows);n=len(r)
for testpar in (0,1):
 tr=r[:,0]%2!=testpar;te=~tr;y=r[:,1];X0=np.c_[np.ones(n),np.eye(10)[r[:,3]-1][:,1:]];X1=np.c_[X0,np.eye(8)[r[:,2]][:,1:]]
 vals=[]
 for X in (X0,X1):
  def loss(b):
   z=X[tr]@b;return np.sum(np.logaddexp(0,z)-y[tr]*z)+.5*np.sum(b[1:]**2)
  b=minimize(loss,np.zeros(X.shape[1]),method='BFGS').x;z=X[te]@b;vals.append(np.sum(y[te]*z-np.logaddexp(0,z)))
 print('Roots separator hazard holdout parity',testpar,'gap only vs gap+phase',vals,'gain',vals[1]-vals[0])
