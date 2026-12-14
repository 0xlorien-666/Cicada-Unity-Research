import zipfile,json,numpy as np
from sympy import primitive_root, isprime
z=zipfile.ZipFile('/mnt/data/cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(i):return np.array([a.index(c) for p in d[i]['pages'] for c in p['text'] if c in a],dtype=np.int64)
print('training metadata',[(i,d[i]['transformers']) for i in [2,4,6,17]])
c=np.ones((29,29))
for i in [2,4,6]:
 s=seq(i); np.add.at(c,(s[:-1],s[1:]),1)
l=np.log(c/c.sum(axis=1,keepdims=True))
def score(s):return l[s[:-1],s[1:]].mean()
def matrices(n,p):
 g=int(primitive_root(p)); r=pow(g,(p-1)//n,p);f=np.array([[pow(r,i*j,p) for j in range(n)] for i in range(n)]);v=np.array([[pow(r,-i*j,p) for j in range(n)] for i in range(n)])*pow(n,-1,p)%p;assert np.array_equal(f@v%p,np.eye(n,dtype=int));print('root',n,p,r);return f,v
A=matrices(28,29);B=matrices(60,61);C=matrices(28,421);D=matrices(60,421)
def candidates(s):
 x=s.reshape(60,28)
 yield 'raw',s
 for i in range(2):
  for j in range(2):
   u=x@A[i]%29; v=B[j]@x%61
   yield f'29then61/{i}{j}',(B[j]@u%61%29).ravel()
   yield f'61then29/{i}{j}',((v%29)@A[i]%29).ravel()
   yield f'421/{i}{j}',(D[j]@(x@C[i]%421)%421%29).ravel()
 for j in range(2):yield f'61only/{j}',(B[j]@x%61%29).ravel()
 for j in range(2):yield f'29only/{j}',(x@A[j]%29).ravel()
def run(s):return sorted(((score(t),n) for n,t in candidates(s)),reverse=True)
s=seq(13);print('length',len(s),'control',score(seq(17)));res=run(s);print('results',res)
rng=np.random.default_rng(3301); null=[]
for _ in range(300):null.append(run(rng.permutation(s))[0][0])
print('null',sum(v>=res[0][0] for v in null),len(null),np.mean(null))
print('common primes',[(p,isprime(p)) for p in [421,1681,3361,5041,6721]])
