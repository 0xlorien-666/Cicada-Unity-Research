from pathlib import Path
import numpy as np
from itertools import product
exec((Path(__file__).parent/'lp1_f_reset_audit.py').read_text().split('rng=np.random')[0])
def diff(x,m,inv=False):
 y=x.copy(); starts=np.r_[0,np.flatnonzero(m)+1,len(x)]
 for a,b in zip(starts[:-1],starts[1:]):
  b-=int(b>a and m[b-1]);
  if b>a:
   if inv:y[a:b]=np.cumsum(x[a:b])%29
   else:y[a+1:b]=(x[a+1:b]-x[a:b-1])%29
 return y
def switch(x,m,k,g):
 i=np.arange(len(x))+k; f=(np.cumsum(m)-m+g)%3
 shift=np.choose(f,[-C13[i%13],-D8[i%8]+C13[i%13]-1,-D8[i%8]])
 return np.where(m,x,(x+shift)%29)
def transform(x,k,g,mode):
 m=x==0
 if mode=='plain':return switch(x,m,k,g)
 inv=mode.startswith('integrate'); before=mode.endswith('before')
 return switch(diff(x,m,inv),m,k,g) if before else diff(switch(x,m,k,g),m,inv)
sections=list(range(7,16)); data={s:seq(text(s)) for s in sections}; raw={s:score(x).mean() for s,x in data.items()}; modes=['plain','difference-before','difference-after','integrate-before','integrate-after']
for x in data.values():assert np.array_equal(diff(diff(x,x==0),x==0,True),x)
print('Reversible differences/integration verified; original F mask fixed.')
def run(direction,policy,mode,phase=0,gear=0):
 k,g=phase,gear;out={};states={}
 for s in sections[::direction]:
  x=data[s];m=x==0;states[s]=(k%104,g%3);y=transform(x,k,g,mode);out[s]=float(score(y).mean()-raw[s]);
  if policy=='reset':k,g=phase,gear
  elif policy=='carry-clock':k,g=k+len(x),gear
  elif policy=='carry-gear':k,g=phase,g+int(m.sum())
  elif policy=='carry-both':k,g=k+len(x),g+int(m.sum())
  elif policy=='cipher-sum':k,g=phase+int(gp[x].sum()),gear+int(m.sum())
  elif policy=='output-sum':k,g=phase+int(gp[y].sum()),gear+int(m.sum())
  elif policy=='output-last':k,g=phase+int(y[-1]),gear+int(m.sum())
  k%=104;g%=3
 return np.array([out[s] for s in sections]),states
policies=['reset','carry-clock','carry-gear','carry-both','cipher-sum','output-sum','output-last']; configs=[(d,p,m) for d,p,m in product([1,-1],policies,modes) if not(d==-1 and p=='reset')]; vals=np.array([run(*c)[0] for c in configs]); tr=np.arange(9)%2==0;te=~tr;j=vals[:,tr].mean(1).argmax(); print('models',len(configs),'sections',sections); print('reset/plain',np.round(vals[configs.index((1,'reset','plain'))],5));
for d,p in product([1,-1],policies):
 if d==-1 and p=='reset':continue
 v,st=run(d,p,'plain');print('plain',d,p,'mean',round(v.mean(),5),'Hollow',round(v[-1],5),'Hollow state',st[15]);
for m in modes:
 v,_=run(1,'reset',m);print('order',m,'mean',round(v.mean(),5),'Hollow',round(v[-1],5))
print('train-selected',configs[j],'train',vals[j,tr].mean(),'test',vals[j,te].mean(),'per-section',np.round(vals[j],5))
# Sample distinct initial states, then reselect on training sections. Retrospective consistency test.
rng=np.random.default_rng(3301);obs=vals[j,te].mean();null=[]
for k in rng.choice(np.arange(1,312),39,replace=False):
 v=np.array([run(*c,int(k//3),int(k%3))[0] for c in configs]);pick=v[:,tr].mean(1).argmax();null.append(v[pick,te].mean())
print('39 phase/gear controls with reselection:',sum(v>=obs-1e-12 for v in null),'median',float(np.median(null)))
_,st=run(*configs[j]);print('winner states',st)
for s in sections:
 y=transform(data[s],*st[s],configs[j][2]);print('words',s,hits(y,spans(text(s))))
