from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
rng=np.random.default_rng(180)
H=np.arange(29)>=20; E=(np.arange(29)>=20)&(np.arange(29)<26)
print('2013 blocks',[(lo+1,hi,int(ps[lo:hi].sum())) for lo,hi in [(0,10),(10,20),(20,200),(200,460),(460,464)]])
# Historical 10/10/9 ternary groups, fixed; compare all nine sections simultaneously against page-shuffles.
def stats(r):
 g=np.where(r<10,0,np.where(r<20,1,2)); return np.bincount(3*g[:-1]+g[1:],minlength=9).reshape(3,3)
P=[[r for _,_,r in page_arrays(i)] for i in range(7,16)];obs=np.array([sum(map(stats,p)) for p in P]);N=1999;null=np.empty((N,9,3,3),int)
for k in range(N):
 for j,pg in enumerate(P):
  s=np.zeros((3,3),int)
  for r in pg:
   x=r.copy();ix=np.flatnonzero(x!=0);x[ix]=rng.permutation(x[ix]);s+=stats(x)
  null[k,j]=s
mu=null.mean(0);sd=null.std(0);z=(obs-mu)/sd;zz=(null-mu)/sd;print('ternary transition global max abs z',np.max(abs(z)),'null',int(np.sum(np.max(abs(zz),axis=(1,2,3))>=np.max(abs(z)))),'/',N)
for i in range(9):print('section',i+7,'transition z',z[i].round(2).tolist())
# Mayfly: test whether the historical nine are especially dispersed compared to random nine masks, preserving F excluded.
pg=P[4];A=np.zeros((29,29),int);counts=[]
for r in pg:
 np.add.at(A,(r[:-1],r[1:]),1)
 counts.append(np.bincount(r,minlength=29))
# Expected adjacency given frequencies, and fixed F positions, non-F adjacency only.
B=np.zeros((29,29),float)
for r,c in zip(pg,counts):
 c=c.copy();c[0]=0;n=c.sum();m=np.sum((r[:-1]!=0)&(r[1:]!=0));B+=m*(np.outer(c,c)-np.diag(c))/(n*(n-1))
def diff(M):return np.einsum('bi,ij,bj->b',M,A-B,M)
M=np.zeros((100000,29),np.int8);ix=np.argpartition(rng.random((len(M),28)),8,axis=1)[:,:9]+1;np.put_along_axis(M,ix,1,axis=1);v=diff(H[None,:])[0];print('Mayfly historical mask observed',int(H@A@H),'expected',float(H@B@H),'diff',v,'random masks as or more depleted',int(np.sum(diff(M)<=v)),len(M));
for p,t,r in page_arrays(11):
 h=H[r];n=np.sum(r!=0);m=np.sum((r[:-1]!=0)&(r[1:]!=0));k=h.sum();print('Mayfly page',p['number'],'missing',int(k),'adjacent',int(np.sum(h[:-1]&h[1:])),'expected',round(float(m*k*(k-1)/(n*(n-1))),2))
# Fixed rules on two known positives and application without tuning to all artwork groups.
for i in [1,5,16,*range(7,16)]:
 r=raw(i);f=r==0;pred1=f&(np.cumsum(H[r])%2==1);pred2=f&(np.cumsum(E[r])%2==0);print('mask F counts',i,int(f.sum()),int(pred1.sum()),int(pred2.sum()))
