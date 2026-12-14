import zipfile,json,re,numpy as np
from pathlib import Path
from scipy.special import logsumexp
from sklearn.metrics import average_precision_score
from scipy.optimize import minimize
from numba import njit
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages']}
W={p:[np.array([a.index(c) for c in w if c in a],int) for w in re.split(r'[-.<>0-9]+',t)] for p,t in P.items()};W={p:[w for w in ws if len(w)] for p,ws in W.items() if p<56 and any(len(w) for w in ws)}
# Fixed maximum candidate length, covers all observed words (not tuned on test performance).
L=32
assert max(len(w) for ws in W.values() for w in ws)<=L
print('pages,words,runes,max length',len(W),sum(map(len,W.values())),sum(len(w) for ws in W.values() for w in ws),max(len(w) for ws in W.values() for w in ws),flush=True)
def page(ws):
 x=np.concatenate(ws);n=len(x);f=np.zeros((n,L,2));valid=np.zeros((n,L),bool);cuts=np.r_[0,np.cumsum(list(map(len,ws)))]
 for i in range(n):
  for l in range(1,min(L,n-i)+1):
   valid[i,l-1]=True
   if l>=6:
    w=x[i:i+l];c=np.bincount(w,minlength=29);q=(c*(c-1)).sum()/(l*(l-1));b=w.sum()%2
    f[i,l-1,b]=(w[5:]==w[:-5]).sum()-(l-5)*q
 return x,f,valid,cuts
D={p:page(ws) for p,ws in W.items()}
@njit
def dp(s):
 n,L=s.shape;F=np.full(n+1,-np.inf);V=F.copy();F[0]=0.;V[0]=0.;prev=np.zeros(n+1,np.int64);B=np.full(n+1,-np.inf);B[n]=0.
 for j in range(1,n+1):
  for l in range(1,min(j,L)+1):
   i=j-l;v=s[i,l-1];F[j]=np.logaddexp(F[j],F[i]+v)
   if V[i]+v>V[j]:V[j]=V[i]+v;prev[j]=i
 for i in range(n-1,-1,-1):
  for l in range(1,min(n-i,L)+1):B[i]=np.logaddexp(B[i],s[i,l-1]+B[i+l])
 pred=np.zeros(n+1,np.bool_);j=n
 while j>0:
  pred[j]=True;j=prev[j]
 return F,B,pred

def scores(p,prior,beta):
 x,f,v,c=D[p];return np.where(v,prior[None,:]+f@beta,-np.inf)
def loglik(p,prior,beta):
 s=scores(p,prior,beta);F,B,pred=dp(s);c=D[p][3];return s[c[:-1],np.diff(c)-1].sum()-F[-1]
def evalpages(ps,prior,beta):
 out=[]
 for p in ps:
  s=scores(p,prior,beta);F,B,pred=dp(s);c=D[p][3];n=len(s);y=np.zeros(n+1,bool);y[c]=True;y=y[1:-1];pred=pred[1:-1];pr=np.exp(F[1:-1]+B[1:-1]-F[-1]);ll=s[c[:-1],np.diff(c)-1].sum()-F[-1]
  out.append((p,ll,y,pred,pr))
 return out

def metrics(out):
 y=np.concatenate([r[2] for r in out]);pred=np.concatenate([r[3] for r in out]);pr=np.concatenate([r[4] for r in out]);tp=(y&pred).sum();return dict(ll=sum(r[1] for r in out),true=int(y.sum()),pred=int(pred.sum()),tp=int(tp),precision=tp/max(pred.sum(),1),recall=tp/y.sum(),F1=2*tp/(y.sum()+pred.sum()),AP=average_precision_score(y,pr),brier=np.mean((y-pr)**2))

def local(ps,prior,beta):
 hit=0;total=0;ll=0;ranks=[];hit_inf=0;n_inf=0
 for p in ps:
  s=scores(p,prior,beta);c=D[p][3]
  for k in range(0,len(c)-2,2):
   i,j,end=c[k:k+3];opts=np.arange(max(i+1,end-L),min(end-1,i+L)+1);v=s[i,opts-i-1]+s[opts,end-opts-1];t=np.where(opts==j)[0][0];best=np.isclose(v,v.max());hit+=best[t]/best.sum();total+=1;ll+=v[t]-logsumexp(v);ranks.append(1+(v>v[t]+1e-9).sum()+.5*(np.isclose(v,v[t]).sum()-1))
   if end-i>=7:n_inf+=1;hit_inf+=best[t]/best.sum()
 return total,hit/total,ll,np.mean(ranks),n_inf,hit_inf/n_inf

allout={k:[] for k in ['length','echo_without_parity','fixed_echo','fitted_echo']};alllocal={k:[] for k in allout}
for h in [0,1]:
 train=[p for p in D if (p>=27)==h];test=[p for p in D if (p>=27)!=h]
 cnt=np.ones(L)*.5
 for p in train:
  for w in W[p]:cnt[len(w)-1]+=1
 prior=np.log(cnt/cnt.sum());zero=np.zeros(2);fixed=np.log([2.21,.81] if h==0 else [1.89,.76]);fit=minimize(lambda b:-sum(loglik(p,prior,b) for p in train),fixed,method='L-BFGS-B',bounds=[(-3,3)]*2).x
 print('TRAIN HALF',h,'prior mode',cnt.argmax()+1,'fixed',fixed,'fit',fit,flush=True)
 base=evalpages(test,prior,zero)
 shared=minimize(lambda t:-sum(loglik(p,prior,np.repeat(t,2)) for p in train),[.3],method='L-BFGS-B',bounds=[(-3,3)]).x; print('shared beta',shared,flush=True)
 for name,beta in [('length',zero),('echo_without_parity',np.repeat(shared,2)),('fixed_echo',fixed),('fitted_echo',fit)]:
  out=evalpages(test,prior,beta);allout[name]+=out;
  # use only the training length distribution to estimate the number of cuts per held-out page
  meanlen=np.sum(np.arange(1,L+1)*cnt)/cnt.sum();tp=0;npred=0;nt=0
  for p,ll,y,pred,pr in out:
   k=max(0,round((len(y)+1)/meanlen)-1);ix=np.argsort(-pr,kind='stable')[:k];tp+=y[ix].sum();npred+=len(ix);nt+=y.sum()
  print('budget',name,'pred',npred,'true',nt,'hits',tp,'F1',2*tp/(npred+nt),flush=True)
  m=metrics(out);delta=np.array([r[1]-q[1] for r,q in zip(out,base)]);rng=np.random.default_rng(421+h);boot=delta[rng.integers(len(delta),size=(20000,len(delta)))].sum(1);lo=local(test,prior,beta);alllocal[name].append(lo)
  print(name,m,'LL gain',delta.sum(),'bits',delta.sum()/np.log(2),'pages improved',sum(delta>1e-8),'bootstrap95',np.quantile(boot,[.025,.975]),'local',lo,flush=True)
for name,out in allout.items():
 delta=np.array([r[1]-q[1] for r,q in zip(out,allout['length'])]);lo=alllocal[name];rng=np.random.default_rng(1033);boot=delta[rng.integers(len(delta),size=(20000,len(delta)))].sum(1);print('COMBINED',name,metrics(out),'bits',delta.sum()/np.log(2),'pages improved',sum(delta>1e-8),'bits bootstrap95',np.quantile(boot,[.025,.975])/np.log(2),'local N, accuracy, bits gain',sum(x[0] for x in lo),sum(x[0]*x[1] for x in lo)/sum(x[0] for x in lo),(sum(x[2] for x in lo)-sum(x[2] for x in alllocal['length']))/np.log(2),'local >=7 accuracy',sum(x[4]*x[5] for x in lo)/sum(x[4] for x in lo),flush=True)
