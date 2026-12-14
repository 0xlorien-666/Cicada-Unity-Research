import zipfile,json,numpy as np
from sympy import primitive_root,prime
from math import gcd
z=zipfile.ZipFile('/mnt/data/cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(i):return np.array([a.index(c) for p in d[i]['pages'] for c in p['text'] if c in a],dtype=np.int64)
c=np.ones((29,29))
for i in [2,4,6]:
 s=seq(i);np.add.at(c,(s[:-1],s[1:]),1)
l=np.log(c/c.sum(axis=1,keepdims=True))
def score(s):return l[s[:-1],s[1:]].mean()
# GF(41^2), u^2=3, a quadratic nonresidue
assert pow(3,20,41)==40
def mul(x,y):
 a,b=x%41,x//41;c,d=y%41,y//41
 return (a*c+3*b*d)%41+41*((a*d+b*c)%41)
g=next(g for g in range(42,1681) if len(set(__import__('functools').reduce(lambda L,_:L+[mul(L[-1],g)],range(1679),[1])))==1680)
p=np.empty(1680,dtype=np.int64);p[0]=1
for i in range(1,1680):p[i]=mul(p[i-1],g)
idx=np.arange(1680); E=idx[:,None]*idx%1680
F=p[E]; I=p[-E%1680]; del E
# 1680=-1 mod41, inverse normalization -1
A=F%41; B=F//41; C=-I%41 # componentwise negate below, not packed
IA=-(I%41)%41;IB=-(I//41)%41
r=int(primitive_root(421));t=np.array([[pow(r,i*j,421) for j in range(420)] for i in range(420)],dtype=np.int64); ti=np.array([[pow(r,-i*j,421) for j in range(420)] for i in range(420)],dtype=np.int64)*pow(420,-1,421)%421
s=seq(13); assert len(s)==1680
# exact extension roundtrip
x=A@s%41;y=B@s%41
assert np.array_equal((IA@x+3*(IB@y))%41,s%41) and np.all((IA@y+IB@x)%41==0)
assert np.array_equal((s.reshape(4,420)@t%421)@ti%421,s.reshape(4,420))
print('root',g%41,g//41,'421 root',r,'control',score(seq(17)),flush=True)
def run(s):
 out=[('raw',score(s))]
 for name,m in [('forward',t),('inverse',ti)]:
  for layout in ['contiguous','interleaved']:
   q=(s.reshape(4,420) if layout=='contiguous' else s.reshape(420,4).T)@m%421
   q=q.ravel() if layout=='contiguous' else q.T.ravel()
   out.append(('421/'+name+'/'+layout,score(q%29)))
 for name,m,n in [('forward',A,B),('inverse',IA,IB)]:
  x=m@s%41;y=n@s%41
  for label,q in [('real',x),('imaginary',y),('packed',x+41*y),('sum',x+y),('difference',x-y)]:out.append(('41^2/'+name+'/'+label,score(q%29)))
 return sorted(out,key=lambda x:x[1],reverse=True)
res=run(s);print('actual',res,flush=True)
rng=np.random.default_rng(3301);null=[run(rng.permutation(s))[0][1] for _ in range(100)]
print('null >= actual',sum(v>=res[0][1] for v in null),len(null),'mean',np.mean(null),flush=True)
