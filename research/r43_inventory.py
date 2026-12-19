"""R43 oracle checksum calibration, not decipherment."""
import sys,json,hashlib,itertools,math,re
from collections import Counter
from functools import lru_cache
import numpy as np
from pathlib import Path
data=json.loads(Path(sys.argv[1]).read_text())
H={'000_a_warning':'8a47614e0afe135437aa36c4bfb1127f0d23f4c9ecde63c07247948c20e83fa8','001_welcome':'bfb44f76bbd9f561277bb9dffd8ad46a3272042c75d6763b7cbef6f7a1879dae','002_some_wisdom':'f7341bb871310e220c4db04337ab1202d9a40e591d5c478f87540a2186265c4c','003_a_koan':'4dd074a0108c06d1037e5cad6cb4bcf83358def3220a3821c8ef0d4522c01969','004_the_loss_of_divinity':'f997ebfcdbbe45d9ff508e0f501d2d82215ae6502276405f8656d11b43ec8cc2','005_a_koan':'71e7aeca4cc026bb8c111e9c8a16befa1d70af195b71fe548544571a990a96bf','006_an_instruction':'0c9387219f3ed2334863d551d7f8c6ed6661bb0719b402df00eaa5c60cef6a95','007_sign_post_cross':'73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73','016_an_end':'7a9469c823127490fbdf036a638d085689b51837f2efc6f7491d54a6e1304c3f','017_parable':'dfd2297554e399c2131b003537e1613109495af969d7c427da5bd2ae3dde5455'}
for k,v in data.items():
    h=hashlib.sha256(json.dumps(v['data'],sort_keys=True).encode()).hexdigest()
    assert h==H[k],(k,h); print('input',k,v['blob'],h)
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
P=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109],dtype=np.int64)
def seq(s):return np.array([A.index(c)for c in s if c in A],dtype=np.int64)
def section(k):return ''.join(p['text']for p in data[k]['data']['pages'])
x=seq(section('007_sign_post_cross')); assert len(x)==729
v=np.sort(x[376:383]);assert len(set(v))==7 and v.sum()==111 and P[v].sum()==419
print('positions1-based 377..383 target checks',v.sum(),P[v].sum(),'adjacent convention shifted',x[377:384].sum(),P[x[377:384]].sum())
@lru_cache(None)
def dp(n,s,t):
    if n==0:return int(s==t==0)
    if s<0 or s>28*n or t<2*n or t>109*n:return 0
    return sum(dp(n-1,s-i,t-int(p))for i,p in enumerate(P))
total=dp(7,111,419); print('ordered all',total)
N=math.comb(29,7)
C=np.fromiter(itertools.chain.from_iterable(itertools.combinations(range(29),7)),dtype=np.int16,count=N*7).reshape(N,7).astype(np.int64)
m=C.sum(1); p=P[C].sum(1); s2=(C**2).sum(1); s3=(C**3).sum(1);s4=(C**4).sum(1)
mask=(m==111)&(p==419); n=int(mask.sum()); print('distinct sets all',N,'dual target sets',n,'ordered distinct',n*math.factorial(7),'ordered non-distinct',total-n*math.factorial(7))
U=C[mask]; gp=P[U]
checks=[('index squared',(U**2).sum(1),(v**2).sum()),('GP squared',(gp**2).sum(1),(P[v]**2).sum()),('index*GP',(U*gp).sum(1),(v*P[v]).sum()),('index cubes',(U**3).sum(1),(v**3).sum()),('GP cubes',(gp**3).sum(1),(P[v]**3).sum()),('sorted gap squared',(np.diff(U,axis=1)**2).sum(1),(np.diff(v)**2).sum())]
for name,arr,target in checks:
    n=int(sum(arr==target)); print('third check',name,'target',int(target),'sets',n,'ordered',n*5040,'matches 131040',n==26)
# Estimate distinct inventory ambiguity on exact source seven-rune groups, not decrypted text.
# Queries only, no fitting; vectorized direct count across global 1.56M sets for dual, triple.
def key2(a,b):return a*1024+b
def key3(a,b,c):return key2(a,b)*8192+c
h2=np.bincount(key2(m,p))
# sorted scalar exact encoding; indexes within generating key bases
assert p.max()<1024 and s2.max()<8192
k3=np.sort(key3(m,p,s2))
def count3(a,b,c):
    k=key3(a,b,c);return int(np.searchsorted(k3,k,'right')-np.searchsorted(k3,k,'left'))
def stats(a):
    if not a:return 'none'
    return {'n':len(a),'unique':sum(i==1 for i in a),'median':float(np.median(a)),'max':max(a)}
for k in data:
    g=[seq(s)for s in re.split('[-.]',section(k))]
    all7=[u for u in g if len(u)==7]
    elig=[u for u in all7 if len(set(u))==7]
    d2=[int(h2[key2(u.sum(),P[u].sum())])for u in elig]
    d3=[count3(u.sum(),P[u].sum(),(u**2).sum())for u in elig]
    d5=[int(sum((m==u.sum())&(p==P[u].sum())&(s2==(u**2).sum())&(s3==(u**3).sum())&(s4==(u**4).sum())))for u in elig]
    print('groups',k,'all7',len(all7),'distinct7',len(elig),'dual',stats(d2),'triple',stats(d3),'five',stats(d5))
# Count uniqueness for all sets, by successive exact moment channels.
for name,fields in [('dual',[m,p]),('triple',[m,p,s2]),('four',[m,p,s2,s3]),('five',[m,p,s2,s3,s4])]:
    order=np.lexsort(tuple(fields))
    same=np.logical_and.reduce([a[order][1:]==a[order][:-1]for a in fields])
    start=np.r_[0,np.flatnonzero(~same)+1,N];counts=np.diff(start)
    print('global',name,'distinct keys',len(counts),'unique sets',int(sum(counts==1)),'of',N,'max bucket',int(counts.max()))
