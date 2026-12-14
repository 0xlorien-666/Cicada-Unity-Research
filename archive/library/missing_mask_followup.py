from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
rng=np.random.default_rng(464); masks=[np.arange(29)>=20,(np.arange(29)>=20)&(np.arange(29)<26),np.arange(29)>=26];
for i in [1,5,16]:
 r=raw(i); f=np.flatnonzero(r==0); actual=np.isin(f,d[i][1]['transformers'][0]['interrupt_indices']); C=np.array([np.bincount(r[:p+1],minlength=29)%2 for p in f]); print('section',i,'all F',f+1,'actual',f[actual]+1)
 for m in masks:
  pred=(C@m)%2==1;print('mask',np.flatnonzero(m)+1,'pred',f[pred]+1,'correct',sum(pred==actual),'/',len(f),'exact',np.all(pred==actual))
 # random 9 masks; preserve F excluded since original mask excludes F
 n=100000;hit=0; best=0;hist=np.zeros(len(f)+1,int)
 for _ in range(10):
  sel=np.argpartition(rng.random((n//10,28)),8,axis=1)[:,:9]+1; pred=C[:,sel].sum(2).T%2==1; match=(pred==actual).sum(1);hist+=np.bincount(match,minlength=len(f)+1)
 print('random nine excluding F exact',hist[-1],n,'hist',hist.tolist())
# fixed best roots model plus frequency-adjusted score; compare alternative phase offsets and known sections
c=np.full((29,29),.5)
for i in solved:
 x=decode(i);np.add.at(c,(x[:-1],x[1:]),1)
L=np.log(c/c.sum(1,keepdims=True));Q=L-np.log(c.sum(0)/c.sum())
r=raw(9);t=np.arange(len(r));M=(t%464>=20)&(t%464<200);j=np.maximum(np.cumsum(M)-1,0);k=(ps[200+j]-1)%29;v=(r-k)%29
score=lambda x,T:T[x[:-1],x[1:]].mean();obs=np.array([score(v,L),score(v,Q)]);hits=np.zeros(2,int);N=1999
for _ in range(N):
 x=r.copy();off=0
 for _,_,q in page_arrays(9):
  ix=np.arange(off,off+len(q));ix=ix[x[ix]!=0];x[ix]=rng.permutation(x[ix]);off+=len(q)
 x=(x-k)%29;hits+=np.array([score(x,L),score(x,Q)])>=obs
print('roots fixed score',obs,'null',hits,N)
latin=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','NG','OE','D','A','AE','Y','IA','EA'];print('roots candidate first 90',''.join(latin[x] for x in v[:90]))
# Is ANY alphabet membership mask sufficient to match all known F interrupt labels?
def gf2(A):
 A=A.copy().astype(np.uint8);row=0;piv=[]
 for j in range(A.shape[1]-1):
  ix=np.flatnonzero(A[row:,j]);
  if not len(ix):continue
  h=row+ix[0];A[[h,row]]=A[[row,h]];ii=np.flatnonzero(A[:,j]);ii=ii[ii!=row];A[ii]^=A[row];piv.append(j);row+=1
  if row==len(A):break
 return row, bool(np.any(A[row:,-1])),piv
rows=[]
for i in [1,5,16]:
 r=raw(i); f=np.flatnonzero(r==0); actual=np.isin(f,d[i][1]['transformers'][0]['interrupt_indices']); C=np.array([np.bincount(r[:p+1],minlength=29)%2 for p in f]); A=np.c_[C[:,1:],actual];rows.append(A);print('GF2 section',i,'rank,inconsistent',gf2(A)[:2])
print('GF2 combined rank,inconsistent',gf2(np.concatenate(rows))[:2])
print('historical extra six',gp[20:26].tolist(),int(gp[20:26].sum()),'last three',gp[26:].tolist(),int(gp[26:].sum()),'first five',int(gp[20:25].sum()))
