from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('I=[];K=[];labs=[]')[0])
from sympy import mobius,divisors
rng=np.random.default_rng(129)
def magic(n):
 r,c=np.indices((n,n));h=n//2;out=np.empty((n,n),int);out[(r+c-h)%n,(c-r+h)%n]=np.arange(n*n).reshape(n,n);return out
M=magic(7)+1;print('Hartmann order 7',M.tolist(), 'line sums',M.sum(0),M.sum(1),np.trace(M),np.trace(M[:,::-1]))
assert np.array_equal(M[0],[22,47,16,41,10,35,4])
print('3x3',magic(3)+1)
core=G[3:11,3:19].ravel(); regions={'page55 three 5x5':(np.flatnonzero(H[232:]!=20)+232).reshape(3,5,5),'ring6 3x3x3':rings[5][~np.isin(H[rings[5]],E)].reshape(3,3,3),'inner p54 11x11':core[core<232].reshape(1,11,11)}
for name,arr in regions.items():
 x=H[arr.ravel()];n=arr.shape[-1];npn=arr.shape[0];g=magic(n);ii=np.arange(n*n).reshape(n,n);I=[];K=[];lab=[]
 for tag,b in [('ordinary',ii),('heart',g),('inverse',np.argsort(g.ravel()).reshape(n,n))]:
  for rot in range(4):
   for flip in range(2):
    q=np.rot90(b,rot)[:,::(-1 if flip else 1)].ravel();ind=(np.arange(npn)[:,None]*n*n+q).ravel()
    for k in range(5):
     for reset in [False,True]:
      key=np.array([pow(int(p),k,29)-1 for p in P[:len(x)]])%29
      if reset:key=np.tile(key[:n*n],npn)
      for sign in [-1,1]:I.append(ind);K.append(sign*key);lab.append((tag,rot,flip,k,reset,sign))
 I=np.array(I);K=np.array(K);_,idx=np.unique(np.c_[I,K],axis=0,return_index=True);I,K=I[idx],K[idx];lab=[lab[i] for i in idx]
 obs=score((x[I]+K)%29);base=np.array([v[0]=='ordinary' for v in lab]);gain=obs[~base].max()-obs[base].max();best=obs.argmax();N=1000;hits=gh=0
 for _ in range(N//50):
  z=np.tile(x,(50,1))
  for k in range(npn):
   ids=np.flatnonzero((np.arange(len(x))//(n*n)==k)&(x!=0));z[:,ids]=rng.permuted(z[:,ids],axis=1)
  v=score((z[:,I]+K)%29);hits+=(v.max(1)>=obs.max()).sum();gh+=((v[:,~base].max(1)-v[:,base].max(1))>=gain).sum()
 print(name,'models',len(I),'best',lab[best],obs[best],'ordinary best',obs[base].max(),'heart/inverse best',obs[~base].max(),'gain',gain,'family tail',hits,N,'gain tail',gh,N,flush=True)
for label,x in [('Hollow full',H),('Hollow body',H[9:])]:
 n=len(x);Z=np.zeros((n,n),np.int16);B=Z.copy();mu=np.array([0]+[int(mobius(i)) for i in range(1,n+1)])
 for d in range(1,n+1):
  for j in range(d,n+1,d):Z[j-1,d-1]=1;B[j-1,d-1]=mu[j//d]
 assert np.array_equal(B@Z,np.eye(n));print(label,'divisor inverses exact')
 addr=np.arange(1,n+1);keylist={'none':np.zeros(n,int),'address':addr,'mu address':mu[1:]}
 for k in range(1,5):
  jp=np.array([(pow(int(p),k,29)-1)%29 for p in P[:n]])
  ja=np.array([sum(mu[int(d)]*(int(i)//int(d))**k for d in divisors(int(i)))%29 for i in addr]);keylist[f'J{k} prime']=jp;keylist[f'J{k} addr']=ja
  for b in ['b','o']:
   keylist[f'J{k} prime then radix {b}']=np.array([int(format(int(p)**k-1,b))%29 for p in P[:n]])
   keylist[f'radix {b} prime then power{k}']=np.array([(pow(int(format(int(p),b)),k,29)-1)%29 for p in P[:n]])
 for name,v in list(keylist.items()):
  if name!='none':keylist['Mobius '+name]=(B@v)%29;keylist['zeta '+name]=(Z@v)%29
 K=np.array([sign*v%29 for v in keylist.values() for sign in [-1,1]]);names=[(s,sign) for s in keylist for sign in [-1,1]];_,ids=np.unique(K,axis=0,return_index=True);K=K[ids];names=[names[i] for i in ids]
 cut=n-76;obs=[];test=[];bestname=[]; mats={'identity':np.eye(n,dtype=int),'Mobius':B,'zeta':Z}
 for nm,Mx in mats.items():
  for order in ['transform then shift','shift then transform']:
   C=(K+(Mx@x)[None,:])%29 if order=='transform then shift' else ((x[None,:]+K)@Mx.T)%29
   obs.extend(score(C[:,:cut]));test.extend(score(C[:,cut:]));bestname.extend((nm,order,name) for name in names)
 obs=np.array(obs);test=np.array(test);w=obs.argmax();print(label,'schedule models',len(obs),'selected',bestname[w],'train',obs[w],'holdout',test[w],'raw holdout',score(x[cut:]))
 nm,order,key=bestname[w];mat=mats[nm];kk=K[names.index(key)];N=2000;hits=0
 for _ in range(N//100):
  a=np.tile(x,(100,1));g=np.flatnonzero((np.arange(n)>=cut)&(x!=0));a[:,g]=rng.permuted(a[:,g],axis=1);c=(a@mat.T+kk)%29 if order=='transform then shift' else ((a+kk)@mat.T)%29;hits+=(score(c[:,cut:])>=test[w]).sum()
 print('heldout fixed-model tail',hits,N,flush=True)
