from pathlib import Path
root=Path(__file__).parent
exec((root/'word_boundary_reconstruction.py').read_text().split('allout={')[0])
G=['end state','next state','crossing movement','word net movement','within-word net movement']
C={}
for p,(x,f,valid,cuts) in D.items():
 n=len(x); codes=np.full((n,L,5),29,np.int64)
 for l in range(1,min(L,n)+1):
  j=np.arange(l,n+1);i=j-l
  codes[i[:-1],l-1,0]=x[j[:-1]-1];codes[i[:-1],l-1,1]=x[j[:-1]];codes[i[:-1],l-1,2]=(x[j[:-1]]-x[j[:-1]-1])%29
  codes[i[1:],l-1,3]=(x[j[1:]-1]-x[i[1:]-1])%29
  if l>1:codes[i,l-1,4]=(x[j-1]-x[i])%29
 C[p]=codes
models=['length','parity']+G+['all five'];out={k:[] for k in models};ww=[]
for h in [0,1]:
 train=[p for p in D if (p>=27)==h];test=[p for p in D if (p>=27)!=h];cnt=np.full(L,.5)
 for p in train:
  for w in W[p]:cnt[len(w)-1]+=1
 prior=np.log(cnt/cnt.sum());beta=np.log([2,.8]);obs=np.zeros((5,30));exp=obs.copy()
 for p in train:
  x,f,v,cuts=D[p];co=C[p];lengths=np.diff(cuts)
  for g in range(5):
   obs[g]+=np.bincount(co[cuts[:-1],lengths-1,g],minlength=30)
   for l in np.unique(lengths):
    vals=co[:len(x)-l+1,l-1,g];exp[g]+=np.bincount(vals,minlength=30)*(lengths==l).sum()/len(vals)
 # Shrink 29 category weights toward no effect; fixed 30 pseudo counts per category.
 weight=np.log((obs+30)/(exp+30));weight[:,29]=0;ww.append(weight)
 print('TRAIN HALF',h,flush=True)
 for g,name in enumerate(G):print(name,'best',np.argsort(-weight[g,:29])[:5],np.round(np.sort(weight[g,:29])[-5:][::-1],3),'worst',np.argsort(weight[g,:29])[:5],flush=True)
 for p in test:
  x,f,v,cuts=D[p];co=C[p];n=len(x);y=np.zeros(n+1,bool);y[cuts]=True;y=y[1:-1];base=scores(p,prior,beta)
  extra=np.stack([weight[g,co[:,:,g]] for g in range(5)])
  for name in models:
   s=scores(p,prior,np.zeros(2)) if name=='length' else base if name=='parity' else base+extra.sum(0) if name=='all five' else base+extra[G.index(name)]
   F,B,_=dp(s);ll=s[cuts[:-1],np.diff(cuts)-1].sum()-F[-1];pr=np.exp(F[1:-1]+B[1:-1]-F[-1]);out[name].append((p,ll,y,pr))
base=out['parity'];rng=np.random.default_rng(421);boot=rng.integers(len(base),size=(20000,len(base)))
for name,r in out.items():
 d=np.array([q[1]-z[1] for q,z in zip(r,base)])/np.log(2);y=np.concatenate([q[2] for q in r]);pr=np.concatenate([q[3] for q in r]);halves=[sum(t for t,q in zip(d,r) if (q[0]>=27)==h) for h in [0,1]]
 print('COMBINED',name,'bits vs parity',d.sum(),'test halves',halves,'AP',average_precision_score(y,pr),'bootstrap95',np.quantile(d[boot].sum(1),[.025,.975]),flush=True)
for g,name in enumerate(G):print('training weight correlation',name,np.corrcoef(ww[0][g,:29],ww[1][g,:29])[0,1])
# Descriptive crossing rates, plus a specific fixed test: zero net movement versus nonzero.
for h in [0,1]:
 hit=np.zeros(29,int);total=np.zeros(29,int);zero=0;expected=0;words=0
 for p,(x,f,v,cuts) in D.items():
  if (p>=27)!=h:continue
  vals=np.diff(x)%29;total+=np.bincount(vals,minlength=29);hit+=np.bincount(vals[cuts[1:-1]-1],minlength=29)
  for i,j in zip(cuts[1:-1],cuts[2:]):
   l=j-i;zero+=int(x[j-1]==x[i-1]);expected+=np.mean(x[l:]==x[:-l]);words+=1
 print('half',h,'crossing zero',hit[0],total[0],'all',hit.sum(),total.sum(),'word net zero',zero,'expected',expected,'words',words,'cross rates',np.round(hit/np.maximum(total,1),3))
