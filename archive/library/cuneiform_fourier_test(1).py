import zipfile,json,numpy as np
z=zipfile.ZipFile('/mnt/data/cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(i):return np.array([a.index(c) for p in d[i]['pages'] for c in p['text'] if c in a],dtype=np.int64)
# plaintext training sections only, no guessed decryptions
counts=np.ones((29,29));
for i in [2,4,6]:
 s=seq(i);np.add.at(counts,(s[:-1],s[1:]),1)
log=np.log(counts/counts.sum(axis=1,keepdims=True))
def score(s):return log[s[:-1],s[1:]].mean()
# 2 has order 28, 16 order 7; use artwork spectra as separable additive or multiplicative masks
M=lambda n,r:np.array([[pow(r,i*j,29) for j in range(n)] for i in range(n)])
A=M(4,12);B=M(7,16);F=M(28,2);I=M(28,pow(2,-1,29))*pow(28,-1,29)%29
v=np.array([17,13,55,1]);vs=[np.array(t) for t in [[10,7,10,3,50,5,1],[1,7,1,3,5,5,1],[600,420,10,3,3000,300,1]]]
print('spectra',A@v%29,A@v[::-1]%29,[(B@w%29).tolist() for w in vs], 'order', [i for i in range(1,29) if pow(2,i,29)==1]);assert np.array_equal(F@I%29,np.eye(28,dtype=int))
# use CRT indexing: n=7i+4j, output k=7p+4q: factors 2^49=12? verify
print('CRT roots',pow(2,49,29),pow(2,16,29))
idx=(7*np.arange(4)[:,None]+4*np.arange(7))%28
assert np.array_equal(F[np.ix_(idx.ravel(),idx.ravel())],np.kron(M(4,pow(2,49,29)),M(7,pow(2,16,29)))%29)
keys=[]
for rev in [False,True]:
 u=A@(v[::-1] if rev else v)%29
 for j,w in enumerate(vs):
  q=B@(w[::-1] if rev else w)%29
  for op in ['sum','product']:
   k=np.empty(28,dtype=int);k[idx]=((u[:,None]+q) if op=='sum' else (u[:,None]*q))%29
   keys.append((f'{j}/{rev}/{op}',k))
# fixed complete blocks, compare all 4 unkeyed/keyed operations, no discarded edges
names=['raw','forward','inverse'];
def candidates(s):
 x=s.reshape(-1,28);f=x@F%29;iv=x@I%29
 yield 'raw',s;yield 'forward',f.ravel();yield 'inverse',iv.ravel()
 for name,k in keys:
  for sign in [-1,1]:
   yield f'{name}/{sign}/direct',((x+sign*k)%29).ravel()
   yield f'{name}/{sign}/spectral',(((f+sign*k)%29)@I%29).ravel()
   yield f'{name}/{sign}/postinverse',((iv+sign*k)%29).ravel()
  if np.all(k):yield f'{name}/spectraldivision',((f*np.array([pow(int(t),-1,29) for t in k])%29)@I%29).ravel()
def run(s):return sorted([(score(t),n) for n,t in candidates(s)],reverse=True)
rng=np.random.default_rng(3301)
print('control',score(seq(17)))
for i in [13,15]:
 s=seq(i);print('section',i,len(s),'count',len(run(s)), 'top',run(s)[:5], 'raw',score(s));best=run(s)[0][0];null=np.array([run(rng.permutation(s))[0][0] for _ in range(300)]);print('null',sum(null>=best),np.mean(null),np.quantile(null,[.05,.95]));
