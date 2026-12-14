from pathlib import Path
import zipfile,json,numpy as np
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages']}
seq=lambda t: np.array([A.index(c) for c in t if c in A],int)
gp=np.array(list(primerange(2,110)))
x={p:seq(P[p]) for p in (21,22,32,33,38,39)}
# differences computed before cropping, with actual preceding rune across a page break
D={p:np.diff(np.r_[x[p-1][-1] if p-1 in x else seq(P[p-1])[-1],x[p]])%29 for p in (22,32,33,39)}
print('page lengths',[(p,len(x[p])) for p in (22,32,33,39)])
for p in (33,39):print('page divider',p,[len(seq(t)) for t in P[p].split('\n\n')])
base=np.arange(121).reshape(11,11)
T=np.array([np.rot90(base,k).ravel() for k in range(4)]+[np.rot90(base[:,::-1],k).ravel() for k in range(4)])
names=['identity','rot90','rot180','rot270','horizontal','horizontal+rot90','horizontal+rot180','horizontal+rot270']
aidx=np.array([np.arange(s,s+121) for s in (0,10)])
bidx=np.array([np.arange(s,s+121) for s in (91,93)])
cidx=np.arange(119,240)
# Stage 1: choose crop and orientation using 22/33 only. Stage 2: apply exactly same orientation to 33/39 (no re-fit).
# Full target vector 39 not used in selecting. All 32 candidate models per representation.
models=[(i,j,k) for i in range(2) for j in range(2) for k in range(8)]
ix=np.array(models)
def pair_scores(a,b,c):
 aa=a[:,aidx[ix[:,0]]]; bb=b[:,bidx[ix[:,1]]]; tt=T[ix[:,2]]
 rotb=np.take_along_axis(bb,tt[None,:,:],axis=-1)
 train=(aa==rotb).sum(-1)
 test=(bb==c[:,cidx[tt]]).sum(-1)
 return train,test
# Stage 2 alternative: two source pages supply sum/difference key for terminal page. 256 source crop/orientation pairs x4 signs=1024.
# Candidate key built from raw rune indexes or written differences or GP residue or phi(GP) residue (4096 total).
KIDX=np.array([(i,j,k,l,s,t,m) for i in range(2) for j in range(2) for k in range(8) for l in range(8) for s in (1,-1) for t in (1,-1) for m in range(4)])
ai=aidx[KIDX[:,0,None],T[KIDX[:,2]]];bi=bidx[KIDX[:,1,None],T[KIDX[:,3]]]
sg=KIDX[:,4,None];tg=KIDX[:,5,None];typ=KIDX[:,6]
support=np.isin(np.arange(29),gp%29)
def keys(a,b,da,db):
 aa=np.stack([a,da,gp[a]%29,(gp[a]-1)%29],axis=1);bb=np.stack([b,db,gp[b]%29,(gp[b]-1)%29],axis=1)
 return (aa[:,typ[:,None],ai]*sg+bb[:,typ[:,None],bi]*tg)%29
# Fixed 60/61 split, select on training only. No sign/phase/rotation tuning on test.
def score(K,d):
 bad=~support[(d[:,None,:]-K)%29];tr=bad[:,:,:60].sum(-1);te=bad[:,:,60:].sum(-1);i=tr.argmin(1);return tr.min(1),te[np.arange(len(i)),i],i
rng=np.random.default_rng(223339)
def rot(y,n):return y[(np.arange(len(y))[None,:]+rng.integers(len(y),size=(n,1)))%len(y)]
N=10000
for label,vs in [('raw',x),('written differences',D)]:
 a,b,c=[vs[p][None,:] for p in (22,33,39)];tr,te=pair_scores(a,b,c);i=int(tr.argmax());obs=[tr[0,i],te[0,i]];null=[]
 for _ in range(N//200):
  t,e=pair_scores(*(rot(vs[p],200) for p in (22,33,39)));j=t.argmax(1);null.extend(np.c_[t.max(1),e[np.arange(len(j)),j]])
 null=np.array(null);print(label,'selected',models[i],names[models[i][2]],'train/test',obs,'p',((1+(null>=obs).sum(0))/(N+1)).round(5),'null test mean',null[:,1].mean())
# Preserve joint raw/diff source order by common circular rotations of each source's paired values.
K=keys(x[22][None,:],x[33][None,:],D[22][None,:],D[33][None,:]);tr,te,i=score(K,D[39][None,cidx]);print('sum-key models',len(KIDX),'winner',KIDX[i[0]].tolist(),'train/test violations',tr.tolist(),te.tolist());null=[]
for _ in range(100):
 n=10
 ia=(np.arange(len(x[22]))[None,:]+rng.integers(len(x[22]),size=(n,1)))%len(x[22]);ib=(np.arange(len(x[33]))[None,:]+rng.integers(len(x[33]),size=(n,1)))%len(x[33]);
 kk=keys(x[22][ia],x[33][ib],D[22][ia],D[33][ib]);t,e,_=score(kk,rot(D[39][cidx],n));null.extend(np.c_[t,e])
null=np.array(null);print('sum-key rotation controls',len(null),'p train/test',((1+(null<=np.c_[tr,te]).sum(0))/(len(null)+1)).round(5),'mean train/test',null.mean(0))
# check fixed p32 as independent reference for matching row/column sums only (not selecting model)
for p,arr in [(22,x[22][:121]),(22,x[22][-121:]),(33,x[33][91:212]),(33,x[33][93:]),(39,x[39][119:]),(32,x[32])]:
 g=gp[arr].reshape(11,11);print('square',p,'GP total',g.sum(),'row1',g[0].sum(),'col1',g[:,0].sum(),'diagonal',g.trace())
