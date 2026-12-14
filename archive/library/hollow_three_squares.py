from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('I=[];K=[];labs=[]')[0])
from itertools import product
x=H[232:]; print('L position (1 based)',np.where(x==20)[0]+1); x=x[x!=20]; q=x.reshape(3,5,5)
print('GP grids',gp[q].tolist()); print('index grids',q.tolist());print('layer index/GP totals',q.sum((1,2)),gp[q].sum((1,2)));print('central runes',q[:,2,2],gp[q[:,2,2]])
print('sum columns across layers', (q.sum(0)%29).tolist()); print('F positions',np.argwhere(q==0).tolist());print('GP lines',[(gp[a].sum(0).tolist(),gp[a].sum(1).tolist(),int(np.trace(gp[a])),int(np.trace(gp[a][:,::-1]))) for a in q])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
A0=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
pi=np.vectorize(lambda n:int(primepi(int(n)))); phi=np.vectorize(lambda n:int(totient(int(n))))
keys={'B':B,'A_candidate':A0,'B-A':B-A0,'A+B':A0+B,'A xor B':A0^B,'pi(B)':pi(B),'phi(B)':phi(B),'pi(phi(B))':pi(phi(B)),'phi(pi(B))':phi(pi(B)),'pi(B)+phi(B)':pi(B)+phi(B),'pi(B)-phi(B)':pi(B)-phi(B),'pi(A)+pi(B)':pi(A0)+pi(B),'phi(A)+phi(B)':phi(A0)+phi(B),'sum compositions B':pi(phi(B))+phi(pi(B)),'difference compositions B':pi(phi(B))-phi(pi(B))}
def orient(a):return [np.rot90(a,r)[:,::(-1 if f else 1)] for r in range(4) for f in range(2)]
idx=np.arange(25).reshape(5,5); sp=[]
for k in range(2):sp.extend(np.r_[idx[k,k:5-k],idx[k+1:5-k,4-k],idx[4-k,k:4-k][::-1],idx[k+1:4-k,k][::-1]])
sp=np.array(sp+[12]); paths=[idx.ravel(),sp,sp[::-1]]
# same key on all layers or rotate key by 90 degrees on each successive layer; two squares A,B,A / A,B,B-A
I=[];K=[];labels=[]
for name,mat in keys.items():
 for oi,m in enumerate(orient(mat)):
  for mode in ['repeat','rotate90','rotate180']:
   mats=[np.rot90(m,i*{'repeat':0,'rotate90':1,'rotate180':2}[mode]) for i in range(3)]
   for path in paths:
    for sign in [-1,1]:
     I.append((np.arange(3)[:,None]*25+path).ravel());K.append(sign*np.stack([v.ravel()[path] for v in mats]).ravel()%29);labels.append((name,oi,mode,paths.index(path) if False else next(i for i,p in enumerate(paths) if p is path),sign))
for name,ms in [('A,B,A',[A0,B,A0]),('A,B,B-A',[A0,B,B-A0]),('piB,phiB,combined',[pi(B),phi(B),pi(B)+phi(B)]),('pi_phiB,phi_piB,difference',[pi(phi(B)),phi(pi(B)),pi(phi(B))-phi(pi(B))])]:
 for oi in range(8):
  for path in paths:
   for sign in [-1,1]:
    I.append((np.arange(3)[:,None]*25+path).ravel());K.append(sign*np.stack([orient(v)[oi].ravel()[path] for v in ms]).ravel()%29);labels.append((name,oi,'mixed',next(i for i,p in enumerate(paths) if p is path),sign))
I=np.array(I,dtype=np.int16);K=np.array(K,dtype=np.int16);_,ii=np.unique(np.c_[I,K],axis=0,return_index=True);I,K=I[ii],K[ii];labels=[labels[i] for i in ii];obs=score((x[I]+K)%29);print('key models',len(I),'raw score',score(x),'best',[(labels[i],obs[i]) for i in np.argsort(obs)[-3:][::-1]])
# Check cross-layer matches under square symmetries, with six fixed rune maps.
F=np.array([np.arange(29),-np.arange(29)%29,np.array([0]+[pow(i,-1,29) for i in range(1,29)]),np.array([0]+[(-pow(i,-1,29))%29 for i in range(1,29)]),14*np.arange(29)%29,27*np.arange(29)%29]); U=[];V=[];lab=[]
for a,b in [(0,1),(0,2),(1,2)]:
 for j,t in enumerate(orient(idx)):
  U.append(a*25+idx.ravel());V.append(b*25+t.ravel());lab.append((a,b,j))
U=np.array(U);V=np.array(V)
def compare(z):
 a=z[:,U];b=z[:,V];return ((F[:,a].transpose(1,2,0,3)==b[:,:,None,:])&(a[:,:,None,:]!=0)&(b[:,:,None,:]!=0)).sum(-1)
c=compare(x[None])[0]; print('max pair relation',c.max(),[(lab[i],int(j)) for i,j in zip(*np.where(c==c.max()))]);print('identity aligned matches',[(lab[i],c[i].tolist()) for i in [0,8,16]])
# Null preserves each 25-rune layer inventory and F positions; all search choices reapplied.
rng=np.random.default_rng(55075); groups=[np.where((np.arange(75)//25==i)&(x!=0))[0] for i in range(3)]; hits=np.zeros(2,int);N=2000
for _ in range(N//20):
 z=np.tile(x,(20,1));
 for ids in groups:z[:,ids]=rng.permuted(z[:,ids],axis=1)
 y=score((z[:,I]+K)%29);hits+=np.array([(y.max(1)>=obs.max()).sum(),(compare(z).max((1,2))>=c.max()).sum()])
print('null hits key and cross-layer',hits,N)
# compare raw 3x25 splitting with alternate one-deletion positions, score double balance across outer layers
orig=H[232:]; vals=[]
for i in range(76):
 a=np.delete(orig,i).reshape(3,25); vals.append((abs(int(gp[a[0]].sum()-gp[a[2]].sum())),abs(int(a[0].sum()-a[2].sum()))))
print('outer plane gaps L',vals[np.where(orig==20)[0][0]],'min GP',min(v[0] for v in vals),'min index',min(v[1] for v in vals))
