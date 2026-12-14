import sympy as s
import numpy as np
from collections import deque
A=s.Matrix([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=s.Matrix([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
C=s.Matrix([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]])
def blocks(M):
 n=M.rows;k=n//2; E=s.eye(n); J=E[:,::-1]; one=s.ones(n,1)
 assert M*J==J*M and M*one==sum(M[0,:])*one and one.T*M==sum(M[0,:])*one.T
 P=s.Matrix.hstack(one,*[E[:,i]+E[:,n-1-i]-2*E[:,k] for i in range(k)],*[E[:,i]-E[:,n-1-i] for i in range(k)])
 X=P.inv()*M*P
 S,D=X[1:k+1,1:k+1],X[k+1:,k+1:]
 assert X==s.diag(sum(M[0,:]),S,D)
 assert s.trace(S)==s.trace(D)==0
 return X,S,D
D={}
for name,M in [('Wisdom',A),('Instruction',B),('Audio',C)]:
 X,S,T=blocks(M);D[name]=(S,T)
 print(name,'block',X,'\n even det',S.det(),'odd det',T.det(),'\n mod29',S.applyfunc(lambda x:x%29),T.applyfunc(lambda x:x%29),'det mod29',S.det()%29,T.det()%29)
 print('char polys',S.charpoly().as_expr(),T.charpoly().as_expr())
for i,n in enumerate(['even','odd']):
 U,V=D['Wisdom'][i],D['Instruction'][i]
 print(n,'squares',U*U,V*V,'anticommutator',U*V+V*U,'commutator',U*V-V*U,'prod',U*V,'mod29',(U*V).applyfunc(lambda x:x%29))
 print('scalar values mod29',(-U.det())%29,(-V.det())%29,s.trace(U*V)%29)
 print('rank span',s.Matrix.hstack(*[s.Matrix(list(t)) for t in [s.eye(2),U,V,U*V]]).rank(), 'det span mod29',s.Matrix.hstack(*[s.Matrix(list(t)) for t in [s.eye(2),U,V,U*V]]).det()%29)
 def projective(M):
  a=tuple(int(v)%29 for v in M); z=next(v for v in a if v); return tuple(v*pow(z,-1,29)%29 for v in a)
 def prod(a,b):
  w,x,y,z=a;h,i,j,k=b;return projective([w*h+x*j,w*i+x*k,y*h+z*j,y*i+z*k])
 I=projective(s.eye(2));g=[projective(U),projective(V)]; seen={I};q=deque([I]);
 while q:
  a=q.popleft()
  for b in g:
   c=prod(a,b)
   if c not in seen:seen.add(c);q.append(c)
 x=prod(*g); y=x; order=1
 while y!=I:y=prod(y,x);order+=1
 print('projective group size',len(seen),'product order',order)
from collections import Counter
p=29
# projective action on 30 points, None denotes infinity
def act(m,x):
 a,b,c,d=[int(v)%p for v in m]
 u,v=(a,c) if x==p else ((a*x+b)%p,(c*x+d)%p)
 return p if v==0 else u*pow(v,-1,p)%p
def cycles(m):
 remaining=set(range(p+1)); out=[]
 while remaining:
  x=min(remaining); chain=[]
  while x in remaining:
   remaining.remove(x);chain.append(x);x=act(m,x)
  out.append(chain)
 return out
for i,n in enumerate(['even','odd']):
 U,V=D['Wisdom'][i],D['Instruction'][i]
 print(n,'projective cycles U*V',cycles(U*V))
# Uniform independent traceless invertible matrices over F29.
rng=np.random.default_rng(20261213); N=20000
orders=Counter(); bins=Counter()
def random_involution():
 while True:
  a,b,c=map(int,rng.integers(0,p,3))
  if (a*a+b*c)%p: return (a,b,c,-a%p)
for _ in range(N):
 a,b,c,d=random_involution();e,f,g,h=random_involution()
 m=((a*e+b*g)%p,(a*f+b*h)%p,(c*e+d*g)%p,(c*f+d*h)%p)
 from math import lcm
 order=lcm(*map(len,cycles(m)))
 orders[order]+=1
print('Random projective product orders',sorted(orders.items()),'N',N)
print('P(order28)',orders[28]/N,'P(order14)',orders[14]/N,'joint if independent',orders[28]*orders[14]/N**2)
# uploaded orientation montage: compare 180-degree-labelled pairs using direct RGB pixel error, no rotational registration
from PIL import Image
im=np.asarray(Image.open('/mnt/data/F9D6E184-3E8D-45D3-87CF-586641C05244.jpeg').convert('RGB'),float)
# art occupies roughly 180x180, on grid of 208x224; compare central panels only, without captions
panels=[im[20+224*(i//4):190+224*(i//4),208*(i%4)+8:208*(i%4)+200] for i in range(16)]
def error(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(a),np.linalg.norm(b)))
for i,j in [(0,4),(1,5),(2,6),(3,7),(8,10),(9,11),(12,14),(13,15)]:print('montage pair',i+1,j+1,'normalized pixel error',round(error(panels[i],panels[j]),3))
print('median pairwise montage error',np.median([error(panels[i],panels[j]) for i in range(16) for j in range(i+1,16)]))
for n,M in zip(['even','odd'],D['Audio']):
 m=np.asarray(M,dtype=np.int64)%29; cur=np.eye(3,dtype=np.int64); ident=cur.copy()
 for k in range(1,29**3+1):
  cur=(cur@m)%29
  if np.array_equal(cur,ident*cur[0,0]) and cur[0,0]:break
 print('Audio',n,'projective order',k,'characteristic polynomial mod29',s.factor(M.charpoly().as_expr(),modulus=29))
# Positive control: no mixing, and test each derived block as an additional transformation
# of adjacent active ciphertext or key symbols, before or after the documented clock.
import pandas as pd,zipfile,hashlib
from pathlib import Path
zpath=Path(__file__).parent/'cicada_work/cicada5-research.zip'
with zipfile.ZipFile(zpath) as z:
 q=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos']); q=q[q.page==56]
c=q.rune.to_numpy(); alphabet='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
assert hashlib.sha256(''.join(alphabet[i] for i in c).encode()).hexdigest()=='c7fbf793ff74c949c7e250d1ed4e9d420a48f4ceef604dc00b10f02971c6bb6e'
ct=np.delete(c,56); key=(np.array(list(s.primerange(2,1000)))[:84]-1)%29; ref=(ct-key)%29
print('page56 active control',len(ct),'correct',sum((ct-key)%29==ref))
for name,bs in D.items():
 for mode,M in zip(['even','odd'],bs):
  variants=[M,M.inv_mod(29),M.T,M.T.inv_mod(29)]
  best=0
  for T in variants:
   t=np.array(T,dtype=np.int64)%29; size=t.shape[0]
   def mix(v):return (v.reshape(-1,size)@t.T).ravel()%29
   best=max(best,*(int(np.sum(a%29==ref)) for a in [mix(ct)-key,ct-mix(key),mix(ct-key)]))
  print('page56 additional block',name,mode,'best active matches/84',best)
# Compare the two 3x3 orders against uniformly sampled traceless invertible matrices.
# PGL(3,q) order and its prime factors give exact order by modular exponentiation.
G=29**3*(29**3-1)*(29**2-1); factors=list(s.factorint(G)); I=np.eye(3,dtype=np.int64)
def det3(m):
 a,b,c=m[0];d,e,f=m[1];g,h,i=m[2];return int(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))%29
def power(m,n):
 out=I.copy()
 while n:
  if n&1:out=out@m%29
  m=m@m%29;n//=2
 return out
def scalar(m):return m[0,0]!=0 and np.array_equal(m,m[0,0]*I)
def order3(m):
 n=G
 for f in factors:
  while n%f==0 and scalar(power(m,n//f)):n//=f
 return n
N3=3000; hist=Counter()
for _ in range(N3):
 while True:
  m=rng.integers(0,29,(3,3));m[2,2]=(-m[0,0]-m[1,1])%29
  if det3(m):break
 hist[order3(m)]+=1
print('Audio control',N3,'order70',hist[70],'order280',hist[280],'orders dividing280',sum(v for k,v in hist.items() if 280%k==0),'hist',sorted(hist.items()))
