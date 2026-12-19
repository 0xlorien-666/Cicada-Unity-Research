import json,sys,hashlib,math,numpy as np
from pathlib import Path
from collections import Counter
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';raw=Path(sys.argv[1]).read_bytes();d=json.loads(raw);assert [x['number'] for x in d['pages']]==list(range(15,23));
# Pinned JSON hash from canonical equivalent content and exact parsed source; direct local copy appends newline if necessary.
blob='7f1c54d7b55f7f7043a250f86f3225d7cf571b1a';assert any(hashlib.sha1(f'blob {len(q)}\0'.encode()+q).hexdigest()==blob for q in [raw,raw[:-1]])
primes=[]
for n in range(2,10001):
 if all(n%p for p in primes if p*p<=n):primes.append(n)
rank={p:i+1 for i,p in enumerate(primes)};F=[0,1]
for i in range(15):F.append(F[-1]+F[-2]);Fskip=F[:2]+F[3:]
G=np.array([[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]])
ix=[f+1 for f in Fskip];P=np.array([primes[f] for f in Fskip]);gs=np.abs(3301-P);assert sorted(gs)==sorted(G.ravel())
print('grid ranks',ix,'mod29 Fibonacci residues',[f%29 for f in Fskip])
# Exact eigen/Binet connections; no inference of design, contrast all four-digit emirps.
print('anchor ranks',[(i,rank[i],i%29) for i in [1103,1033,3301]]);print('gcd',math.gcd(2*3301-1-1033,1033**2-5));print('roots',[(x,(x*x-x-1)%29) for x in [3301,1103-3301]],'sqrt5',(1033*1033)%29)
for n in range(-28,29):
 fn=F[n] if 0<=n<len(F) else None
 # direct Fibonacci incl negative via recurrence
 a,b=0,1
 for _ in range(abs(n)):a,b=b,a+b
 expected=a if n>=0 else (-1)**(abs(n)+1)*a
 assert ((pow(3301,n,29)-pow(1-3301,n,29))*pow(1033,-1,29))%29==expected%29
Q=np.array([[1,1],[1,0]]);M=np.eye(2,dtype=int);period=None
for n in range(1,29):
 M=M@Q%29
 if n==7:print('Q^7',M.tolist())
 if (M==np.eye(2)).all():period=n;break
print('Q period',period,'negative powers invert','source Binet all n -28..28 exact');print('emirp Binet pairs',[(r,s) for r in primes if r>=1000 and (s:=int(str(r)[::-1])) in rank and r!=s and (2*s-1-r)%29==0 and (r*r-5)%29==0]);
PAGES=[];coords=[];line=[];word=[]
for pg in d['pages']:
 local=0
 for l in pg['text'].splitlines():
  li=True;wo=True if local==0 else last_wo # line break not separator
  for c in l:
   if c in A:
    local+=1;PAGES.append(A.index(c));coords.append((pg['number'],local));line.append(li);word.append(wo);li=wo=False
   elif c in '-.':wo=True
  last_wo=wo
x=np.array(PAGES)[9:];coords=np.array(coords)[9:];line=np.array(line)[9:];word=np.array(word)[9:];assert len(x)==1894 and tuple(coords[184])==(16,35)
# Source header and p15 numeric grid confirmed visually. Blank lines/numerals contribute no runes.
def comb(n,k):return math.prod(n-i for i in range(k))//math.factorial(k)
W=np.array([[[comb(i*s,k) for k in [2,3]] for i in range(7)] for s in [1,-1]])
def show(n):
 j=n-1;w=x[j:j+7];print('address',n,'page/local',coords[j].tolist(),'line start',bool(line[j]),'word start',bool(word[j]),'cross page',coords[j,0]!=coords[j+6,0],'T+/T-',(w@W).tolist())
for a in [1103,3299,3301,1033]:show(rank[a])
print('grid address metrics');
for n in ix:show(n)
I=np.array(ix[1:])-1;obs=np.array([line[I].sum(),word[I].sum()]);null=np.array([[line[(I+k)%len(x)].sum(),word[(I+k)%len(x)].sum()] for k in range(len(x))]);print('grid rank alignments excluding rank1',obs,'null means',null.mean(axis=0),'upper tails',(null>=obs).mean(axis=0))
