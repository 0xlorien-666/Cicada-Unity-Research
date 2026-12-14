from pathlib import Path
import numpy as np
root=Path(__file__).parent
exec((root/'counter_family_zoom.py').read_text().split("print('RADIX")[0])
rng=np.random.default_rng(4211033)
# conditional likelihood of left movement given delta and nonzero endpoints.
x=np.arange(29); inv=np.array([0]+[pow(i,-1,29) for i in range(1,29)])
f=np.bincount(G,weights=weights,minlength=29)
L=f[(x[:,None]-x[None,:])%29]
models=[('add',0)]+[(s,a) for s in (1,-1) for a in range(29)]
# transformed key = a + s*inv(X-a) + known offset. inv(0)=0 explicitly.
def tables(shift):
 out=[]
 for s,a in models:
  fun=x if s=='add' else (a+s*inv[(x-a)%29])%29
  R=f[(x[:,None]-fun[None,:]-shift)%29]; J=L@R.T/29
  mat=J[x[None,:],(x[:,None]+x[None,:])%29];mat[:,0]=0;mat[(x[:,None]+x[None,:])%29==0]=0;mat/=mat.sum(1,keepdims=True);out.append(mat)
 return np.stack(out,axis=-1)
# freeze same pairs as previous experiment
spec=[('Mobius',10,0,1903,9,24),('Cuneiform',13,91,1559,8,15),('Hollow',15,0,308,9,12)]
# p33 first and second heading sums: index, GP, first word of second heading index/GP
import re
head=[seq(s) for s in re.findall(r'<(.*?)>',D[13]['pages'][0]['text'],re.S)];word=head[1][:3]
centres=sorted(set(int(q)%29 for w in [*head,word] for q in [w.sum(),P[w].sum(),(P[w]-1).sum()]))
print('p33 tag-derived centres (index, GP, totient sums of two headings and lower first word):',centres)
print('model uses solved LP1 residue frequencies; conditional null uniform left movement given delta and nonzero endpoints; no claim of iid manuscript data')
B=20000
for name,s,a,b,h,shift in spec:
 d=np.r_[-1,np.diff(seq(text(s))[a:b])%29];n=len(d)
 if name=='Mobius':
  t=np.arange(n);t=t[(t%80>=8)&(t%80<36)&(t>=h+28)];e=np.c_[t-28,t]
 elif name=='Cuneiform': e=edges(n,h,80,79,28,1)
 else:e=edges(n,h,50,11,25,0)
 seen=set();keep=[]
 for l,r in e:
  if l not in seen and r not in seen:keep.append((l,r));seen.update((l,r))
 e=np.array(keep);u,v=d[e[:,0]],d[e[:,1]];delta=(v-u)%29;valid=(u>0)&(v>0)
 Q=tables(shift);base=Q[:,:,0];rat=np.divide(Q,base[:,:,None],out=np.ones_like(Q),where=base[:,:,None]>0)
 # choose pure/partial inversion mixture on training data, including additive null
 cand=[(j,w) for j in range(1,len(models)) for w in [.25,.5,.75,1.]]+[(0,0.)]; jj,ww=np.array(cand).T;jj=jj.astype(int)
 scores=np.log2(1+ww*(rat[:,:,jj]-1)); vals=scores[delta,u]
 print('\n',name,'pairs',len(e),'candidates',len(cand))
 for tr in [0,1]:
  m0=valid&(e[:,1]<n//2);m1=valid&(e[:,0]>=n//2);train,test=(m0,m1) if tr==0 else (m1,m0)
  trainval=vals[train].sum(0);ids=np.arange(len(cand));ti=ids[np.array([models[j][1] in centres or j==0 for j,w in cand])]
  for label,ind in [('all',ids),('tag',ti)]:
   k=ind[trainval[ind].argmax()];j,w=cand[k];obs=vals[test,k].sum();dd=delta[test];cdf=np.cumsum(base[dd],axis=1);cdf[:,-1]=1
   null=[]
   for _ in range(B//1000):
    uu=(rng.random((1000,len(dd),1))>cdf[None,:,:]).sum(-1);null.extend(scores[dd[None,:],uu,k].sum(1))
   p=(1+np.sum(np.array(null)>=obs-1e-12))/(B+1)
   print(label,'train half',tr,'train/test N',sum(train),sum(test),'sign centre',models[j],'mixture',w,'train bits',round(trainval[k],3),'test bits',round(obs,3),'conditional p',round(p,5))
