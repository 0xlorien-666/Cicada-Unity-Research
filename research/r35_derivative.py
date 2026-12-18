"""R35. Pass the pinned 007_sign_post_cross/section.json as argument."""
import hashlib, itertools, json, math, re, sys
from pathlib import Path
import numpy as np

data = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
assert hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest() == "73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73"
ab = "ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
gp = np.array([n for n in range(2,110) if all(n%d for d in range(2,math.isqrt(n)+1))])
def words(group):
    text = ''.join(p['text'] for p in group).replace('\n','').replace('<','').replace('>','')
    matches = list(re.finditer('[ᚠ-᛿]+',text))
    values = [np.array([ab.index(c) for c in m[0]]) for m in matches]
    dots = np.array([int(m.start()>0 and text[m.start()-1]=='.') for m in matches])
    return values,dots


v,_ = words(data["pages"])
w = v[83:92]
assert len(v)==158 and len(w[3])==7

def weights(n,k):
    return np.array([math.factorial(k)*math.comb(i,k) for i in range(n)])

def der(p,k):
    return int(p @ weights(len(p),k))

def determinant(words):
    out = np.zeros(sum(map(len,words))+1,dtype=np.int64)
    for p in itertools.permutations(range(3)):
        term = np.array([1])
        for i,j in enumerate(p):
            term = np.convolve(term,words[3*i+j])
        inv = sum(p[i]>p[j] for i,j in itertools.combinations(range(3),2))
        out[:len(term)] += (-1)**inv * term
    return out

def minor(w,a,b,c,d):
    u,z = np.convolve(w[a],w[b]),np.convolve(w[c],w[d])
    n = max(len(u),len(z))
    return np.pad(u,(0,n-len(u))) - np.pad(z,(0,n-len(z)))

c31 = minor(w,1,5,2,4)
c21 = minor(w,2,7,1,8)
# Replace the entire target with the known constant and slope at 1.
masked = list(w)
masked[3] = np.array([111-345,345])
base = determinant(masked)
assert der(base,0)%729==0 and der(base,1)%729==der(c31,0)%729
print("C31, C31 prime, C21, base D2",der(c31,0),der(c31,1),der(c21,0),der(base,2))
pred = [(der(c31,1)*j)%729 for j in [1,2]]
print("D2 predictions",pred)
print("implied word residues",[((r-der(base,2))*pow(der(c21,0),-1,729))%729 for r in pred])

# Enumerate by matching a 3-rune prefix to a 4-rune suffix using R34 totals.
def half(i,j):
    a = np.indices((29,)*(j-i),dtype=np.int32).reshape(j-i,-1).T
    return a,np.column_stack((a.sum(1),gp[a].sum(1),a@np.arange(i,j)))

left,l = half(0,3)
right,r = half(3,7)
need = [111,419,345]-r
ok = (need>=0).all(1)
def pack(rows):
    return rows @ np.array([1000**2,1000,1])
order = pack(l).argsort()
codes = pack(l)[order]
lo,hi = [np.searchsorted(codes,pack(need[ok]),side=s) for s in ['left','right']]
idx = np.flatnonzero(hi>lo)
front = np.concatenate([order[lo[i]:hi[i]] for i in idx])
pool = np.column_stack((left[front],np.repeat(right[ok],hi-lo,axis=0)))
assert len(pool)==49765
assert (pool.sum(1)==111).all() and (gp[pool].sum(1)==419).all()
assert (pool@np.arange(7)==345).all()
vals = pool@weights(7,2)
res = (der(base,2)+der(c21,0)*vals)%729
for y in pred:
    print("prediction, survivors, word D2 values",y,int(sum(res==y)),np.unique(vals[res==y]))
real = determinant(w)
assert der(real,2)==der(base,2)+der(c21,0)*der(w[3],2)
print("actual D2, residue, word D2",der(real,2),der(real,2)%729,der(w[3],2))
for j in range(2,7):
    h = pool@weights(7,j)
    truth = der(w[3],j)
    print("oracle",j,truth,len(pool),int(sum((h-truth)%729==0)),int(sum(h==truth)))
    pool = pool[h==truth]
assert len(pool)==1 and np.array_equal(pool[0],w[3])

# Cross-check exact counts independently. Choose the last three entries.
# Solve the first four by triangular inversion of binomial moments.
tail = np.indices((29,)*3,dtype=np.int64).reshape(3,-1).T
basis = np.array([[math.comb(i,k) for k in range(4)] for i in range(7)])
def recover(y):
    gap = y@basis - tail@basis[4:]
    first = np.zeros_like(gap)
    for k in range(3,-1,-1):
        first[:,k] = gap[:,k]-first[:,k+1:]@basis[k+1:4,k]
    allow = ((first>=0)&(first<29)).all(1)
    candidates = np.column_stack((first[allow],tail[allow]))
    assert np.all(candidates@basis == y@basis)
    valid = candidates[gp[candidates].sum(1)==gp[y].sum()]
    assert np.any((valid==y).all(1))
    return len(candidates),len(valid)

counts = []
for j,y in enumerate(v,1):
    if len(y)==7:
        pair = recover(y)
        counts.append(pair)
        print("group, four moments alone, plus GP",j,*pair)
print("unique excluding discovery",(np.array([recover(y) for j,y in enumerate(v,1) if len(y)==7 and j!=87])==1).sum(0))

# Test the same middle-left placement at every other seven-rune word.
labels = 'F U TH O R C G W H N I J EO P X S T B E M L NG OE D A AE Y IA EA'.split()
for k,y in enumerate(v):
    if len(y)!=7:
        continue
    w = v[k-3:k+6]
    assert len(w)==9
    C = minor(w,1,5,2,4)
    D = determinant(w)
    checks = [der(D,0)%729==0, -der(C,0)-1==gp[y].sum(), (der(D,1)-der(C,0))%729==0]
    if any(checks) or recover(y)[1]==1:
        print("R34 at group",k+1,sum(map(len,v[:k]))+1,' '.join(labels[i] for i in y),list(map(int,checks)))
