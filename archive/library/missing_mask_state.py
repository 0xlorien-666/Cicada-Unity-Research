from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from scipy.stats import fisher_exact
rng=np.random.default_rng(464)
M=(np.arange(464)>=20)&(np.arange(464)<200)
print('historical mask row counts',M.reshape(16,29).sum(1).tolist(),'column counts',M.reshape(16,29).sum(0).tolist())
print('base intervals',[(j,int(M[j::29].sum())) for j in range(29)])
# F context predictors, frozen feature set. Leave one solved cipher section out.
features=[]; labels=[]; groups=[]
ops=np.isin(np.arange(29),[2,12,21,22,25,27,28]); hi=np.arange(29)>=20
for i in [1,5,16]:
 r=raw(i); t=np.arange(len(r)); k=np.flatnonzero(r==0); truth=np.isin(k,d[i][1]['transformers'][0]['interrupt_indices']); labels.extend(truth);groups.extend([i]*len(k))
 prev=np.maximum(k-1,0); nxt=np.minimum(k+1,len(r)-1); h=hi[r]; o=ops[r]
 f=np.stack([h[prev],h[nxt],np.cumsum(h)[k]%2,h[t[k]//29*29],M[k%464],M[(k+1)%464],o[prev],o[nxt],np.cumsum(o)[k]%2],1); features.extend(f)
 print('F control',i,'n',len(k),'skip',truth.sum(),'positions',k[truth]+1)
X=np.array(features,bool); y=np.array(labels,bool); g=np.array(groups)
names=['previous high','next high','cumulative high parity','start of 29 block high','historical positional mask','historical mask +1','previous digraph','next digraph','digraph parity']
for j,n in enumerate(names):
 tab=np.array([[sum(X[:,j]&y),sum(X[:,j]&~y)],[sum(~X[:,j]&y),sum(~X[:,j]&~y)]])
 print(n,tab.tolist(),'Fisher',round(fisher_exact(tab).pvalue,5),'balanced accuracy',round(max((tab[0,0]/y.sum()+tab[1,1]/(~y).sum())/2,(tab[1,0]/y.sum()+tab[0,1]/(~y).sum())/2),3))
for test in [1,5,16]:
 tr=g!=test;te=~tr
 pred=np.concatenate([X,~X],axis=1); ba=lambda p,ix:(p[ix&y].mean(0)+(~p[ix&~y]).mean(0))/2
 j=ba(pred,tr).argmax();print('holdout',test,names[j%len(names)],'invert',j>=len(names),'train',ba(pred,tr)[j],'test',ba(pred,te)[j],'correct',sum(pred[te,j]==y[te]),'total',sum(te))
# candidate key stream generators, use mask as switch only, not as numeric keystream
starts=[0,20,173,200]; fib=np.zeros(10000,dtype=int);fib[1]=1
for j in range(2,len(fib)):fib[j]=(fib[j-1]+fib[j-2])%29
streams={'prime':ps%29,'totient':(ps-1)%29,'linear':np.arange(10000)%29,'fib':fib}
# keep candidate set compact enough for exact repeated null search
# baseline: no mask; gate selects sign, local counter, or F interrupt; complement included.
def candidates(r,lens,known=None):
 out=[];labels=[];t=np.arange(len(r)); base=np.concatenate([np.arange(n) for n in lens]); masks={'rune':r>=20,'historical':M[t%464],'historical_transpose':M.reshape(16,29).T.ravel()[t%464],'history_page':M[base%464]}
 masks['rune_parity']=np.cumsum(masks['rune'])%2==1
 masks['prev_rune']=np.r_[False,masks['rune'][:-1]]
 ks=streams if known is None else {'known':known}
 for mn,m0 in [('none',np.zeros(len(r),bool)),*masks.items()]:
  for invert in ([False] if mn=='none' else [False,True]):
   m=m0^invert
   for mode in (['normal','F-all'] if mn=='none' else ['sign','dual-clock','masked-F','hold-clock']):
    skip=((r==0)&m) if mode=='masked-F' else (r==0) if mode=='F-all' else np.zeros(len(r),bool)
    clock=t-np.cumsum(skip)
    if mode=='dual-clock':clock=np.where(m,np.cumsum(m)-1,np.cumsum(~m)-1)
    if mode=='hold-clock':clock=np.cumsum(~m)-1;clock=np.maximum(clock,0)
    clock=np.maximum(clock,0)
    for name,k in ks.items():
     for start in ([0] if known is not None else starts):
      key=k[(clock+start)%len(k)];key=key*np.where(m,-1,1) if mode=='sign' else key
      for sgn in [-1,1]:
       v=(r+sgn*key)%29;v[skip]=r[skip];out.append(v.astype(np.int8));labels.append((mn,invert,mode,name,start+1,sgn))
 return np.array(out),labels

def logs(ex):
 c=np.full((29,29),.5)
 for j in solved:
  if j!=ex:
   x=decode(j);np.add.at(c,(x[:-1],x[1:]),1)
 L=np.log(c/c.sum(1,keepdims=True)); U=np.log(c.sum(0)/c.sum());return L,L-U
for i in [1,5,16]:
 r=raw(i); k=d[i][1]['transformers'][0];known=seq(k['key']) if 'key' in k else ps-1;v,l=candidates(r,[len(q) for _,_,q in page_arrays(i)],known); eq=(v==decode(i)).mean(1); j=eq.argmax();print('known clock',i,len(l),'exact',sum(eq==1),'best accuracy',eq[j],l[j],flush=True)
for i in range(7,16):
 r=raw(i); lens=[len(q) for _,_,q in page_arrays(i)];v,l=candidates(r,lens);L,Q=logs(i);mask=np.array([x[0]!='none' for x in l]);
 def score(v,T):return T[v[:,:-1],v[:,1:]].mean(1)
 s=score(v,L);p=score(v,Q);j=np.argmax(np.where(mask,s,-np.inf));b=np.argmax(np.where(~mask,s,-np.inf));q=np.argmax(np.where(mask,p,-np.inf));obs=np.array([s[j],s[j]-s[b],p[q]])
 hits=np.zeros(3,int);N=39
 for _ in range(N):
  x=r.copy(); off=0
  for n in lens:
   ix=np.arange(off,off+n);ix=ix[x[ix]!=0];x[ix]=rng.permutation(x[ix]);off+=n
  w,_=candidates(x,lens);ss=score(w,L);pp=score(w,Q);h=ss[mask].max();hits+=np.array([h,h-ss[~mask].max(),pp[mask].max()])>=obs
 print('unsolved',i,'models',len(l),'best',l[j],'score',np.round(obs,5).tolist(),'null_ge',hits.tolist(),'/',N,flush=True)
