from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
from sympy import mobius,divisors
L=np.ones((29,29))
for s in range(7):
 x=decode(s);np.add.at(L,(x[:-1],x[1:]),1)
L=np.log(L/L.sum(1,keepdims=True))
def score(x):return L[x[...,:-1],x[...,1:]].mean(-1)
rng=np.random.default_rng(121012)
T=np.array([[1,1],[-1,1]]); S=np.array([[1,12],[1,-12]]);Si=(pow(-24%29,-1,29)*np.array([[-12,-12],[-1,1]]))%29
assert np.array_equal(S@Si%29,np.eye(2,dtype=int));print('S, inverse, diagonal',S.tolist(),Si.tolist(),(S@T@Si%29).tolist())
H=seq(text(15)).astype(int); G=np.arange(308).reshape(14,22);ix=G[3:7,3:-3].ravel();iy=ix+88;x=H[ix];y=H[iy];a=y==14*x%29;print('anchors',a.sum())
def diagsc(y):return (score((x+12*y)%29)+score((x-12*y)%29))/2
N=20000;Y=np.tile(y,(N,1));Y[:,~a]=rng.permuted(Y[:,~a],axis=1);Y=Y[~np.any(Y[:,~a]==14*x[~a]%29,axis=1)];obs=diagsc(y);ns=diagsc(Y);print('diagonal score',obs,'null mean',ns.mean(),'tail',sum(ns>=obs),len(ns))
def schedules(dims):
 n=int(np.prod(dims));pos=np.arange(n);keys=[];tags=[]
 for layout in ['CRT','radix']:
  co=np.stack([pos%d for d in dims]) if layout=='CRT' else np.array(np.unravel_index(pos,dims))
  for base in [0,1]:
   t=co+base;funcs={'identity':t,'prime':P[t]}
   for k in [1,2,4]:
    funcs['primeJ'+str(k)]=(P[t].astype('int64')**k-1)%29
    f=np.array([0]+[sum(int(mobius(d))*(j//d)**k for d in divisors(j))%29 for j in range(1,t.max()+1)]);funcs['addressJ'+str(k)]=f[t]
   f=np.array([0]+[int(mobius(j)) for j in range(1,t.max()+1)]);funcs['mobius']=f[t]
   for b in [2,8]:
    f=np.array([int(format(j,'b' if b==2 else 'o'))%29 for j in range(t.max()+1)]);funcs['digit'+str(b)]=f[t]
   for name,v in funcs.items():
    for op in ['sum','product']:
     k=(v.sum(0) if op=='sum' else v.prod(0))%29
     for sign in [-1,1]:keys.append(sign*k);tags.append((layout,base,name,op,sign))
 return np.array(keys),tags
Q=seq(text(16)).astype(int);plain=decode(16).astype(int);print('real page56 raw/known',score(Q),score(plain))
K,tags=schedules((5,17));target=tags.index(('CRT',1,'primeJ2','sum',-1));sim=(plain-K[target])%29
for name,q in [('real',Q),('synthetic',sim)]:
 sc=score((q+K)%29);w=sc.argmax();print('p56',name,'best',tags[w],sc[w],'exact',np.array_equal((q+K[w])%29,plain),'target rank',1+sum(sc>sc[target]),flush=True)
def test(name,q,dims,cut,groups):
 K,tags=schedules(dims);K=K.astype(np.int16);q=q.astype(np.int16);v=(q+K)%29;train=score(v[:,:cut]);te=score(v[:,cut:]);w=train.argmax();obs=te[w];null=[];best=[]
 for _ in range(25):
  z=np.tile(q,(10,1))
  for g in groups:
   ids=g[q[g]!=0];z[:,ids]=rng.permuted(z[:,ids],axis=1)
  b=(z[:,None,:]+K)%29;tr=score(b[:,:,:cut]);ts=score(b[:,:,cut:]);ws=tr.argmax(1);null.extend(ts[np.arange(len(z)),ws]);best.extend(score(b).max(1))
 print(name,'models',len(K),'unique',len(np.unique(K%29,axis=0)),'selected',tags[w],'train',train[w],'test',obs,'raw test',score(q[cut:]),'holdout tail',sum(np.array(null)>=obs),len(null),'full best tail',sum(np.array(best)>=score(v).max()),len(best),flush=True)
test('Hollow body',H[9:],(13,23),223,[np.arange(223),np.arange(223,299)])
R=seq(text(9)).astype(int);lens=[len(seq(p['text'])) for p in D[9]['pages']];edges=np.r_[0,np.cumsum(lens)];test('Roots',R,(7,13,19),int(edges[4]),[np.arange(a,b) for a,b in zip(edges[:-1],edges[1:])])
for n,ds in [(299,(13,23)),(308,(4,7,11)),(1729,(7,13,19)),(8671,(13,23,29))]:
 print('CRT',n,ds,'idempotents',[(n//d)*pow(n//d,-1,d)%n for d in ds], '809/919 residues', [[v%d for d in ds] for v in [809,919]],'phi',int(totient(n)))
# Transfer ONLY the already identified order-three action on the shared mod-13 coordinate.
# Test two natural origins, excluding fixed points; choose best standardized result with control correction.
from sympy.ntheory.modular import crt
PAGES={p['number']:seq(p['text']).astype(int) for s in range(7,18) for p in D[s]['pages']}
book=np.concatenate([PAGES[i] for i in range(56)]); boundaries=np.r_[0,np.cumsum([len(PAGES[i]) for i in range(56)])]
assert len(book[848:9519])==8671
for name,q,ds,groups,exclude in [('Hollow body',H[9:],(13,23),[np.arange(223),np.arange(223,299)],np.zeros(299,bool)),('marker span (excluding Roots)',book[848:9519],(13,23,29),[np.arange(max(0,a-848),min(8671,b-848)) for a,b in zip(boundaries[:-1],boundaries[1:]) if b>848 and a<9519],(np.arange(8671)+848>=boundaries[8])&(np.arange(8671)+848<boundaries[15]))]:
 n=len(q);mult=int(crt(ds,[3 if d==13 else 1 for d in ds])[0]);inv=pow(mult,-1,n);p=np.arange(n);pairs=[]
 for o in [0,1]:
  t=(o+mult*(p-o))%n;m=(p!=t)&~exclude&~exclude[t]&(q!=0)&(q[t]!=0);pairs.append((p[m],t[m]))
 def stat(z):return np.stack([(z[...,a]==z[...,b]).sum(-1) for a,b in pairs],-1)
 obs=stat(q);ns=[]
 for _ in range(50):
  zz=np.tile(q,(100,1))
  for g in groups:
   ids=g[q[g]!=0];zz[:,ids]=rng.permuted(zz[:,ids],axis=1)
  ns.append(stat(zz))
 ns=np.concatenate(ns);mu=ns[:1000].mean(0);sd=ns[:1000].std(0);zs=(obs-mu)/sd;nullz=(ns[1000:]-mu)/sd
 print('CRT transfer',name,'mult',mult,'inv',inv,'order3',pow(mult,3,n),'pairs',[len(a) for a,b in pairs],'observed',obs.tolist(),'expected',mu.tolist(),'max corrected tail',int((nullz.max(1)>=zs.max()).sum()),len(nullz))
