"""R33. Give the root of a pinned cicada_tools checkout as argument 1."""
import hashlib
import itertools
import json
from pathlib import Path
import re
import sys

import numpy as np

root = Path(sys.argv[1]) / "liber_primus"
pages = []
for section in range(7, 18):
    source = next(root.glob(f"{section:03d}_*/section.json"))
    pages.extend(json.loads(source.read_text(encoding="utf-8"))["pages"])
digest = hashlib.sha256(json.dumps(pages, sort_keys=True).encode()).hexdigest()
assert digest == "afe8aa27c5fcd366a90ea0fd437828624d6dc8459887f241aa706a4d2ebc3b1d"
import math
ab = "ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
gp = np.array([n for n in range(2,110) if all(n%d for d in range(2,math.isqrt(n)+1))])
def words(group):
    text = ''.join(p['text'] for p in group).replace('\n','').replace('<','').replace('>','')
    matches = list(re.finditer('[ᚠ-᛿]+',text))
    values = [np.array([ab.index(c) for c in m[0]]) for m in matches]
    dots = np.array([int(m.start()>0 and text[m.start()-1]=='.') for m in matches])
    return values,dots

def det(v):
    a,b,c,d,e,f,g,h,i = np.asarray(v).T
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def windows(y,n):
    return np.lib.stride_tricks.sliding_window_view(y,n)

v,dots = words(pages[:3])
w = v[83:92]
A = np.array([x.sum() for x in w]).reshape(3,3)
B = np.array([gp[x].sum() for x in w]).reshape(3,3)
C = A + 4*dots[83:92].reshape(3,3)
for title,m in [('index',A),('GP',B),('dot',C)]:
    print(title,m.tolist(),'rows',m.sum(1),'cols',m.sum(0),
          'diags',m.trace(),np.fliplr(m).trace(),'total',m.sum(),'det',det(m.ravel()))
    print('D rows, cols, half-turn',np.diff(m,axis=0).tolist(),np.diff(m).tolist(),(m-m[::-1,::-1]).tolist())
    print('D4 determinants',[int(det(np.rot90(n,j).ravel())) for n in [m,m.T] for j in range(4)])
    assert all(abs(det(np.rot90(n,j).ravel()))==abs(det(m.ravel())) for n in [m,m.T] for j in range(4))

a=A.ravel()
cof = det(a+np.eye(9,dtype=int))-det(a)
print('cofactors',cof,'mod',cof%729)
print('all +4 remainders',det(a+4*np.eye(9,dtype=int))%729)
print('distributions of four into bottom row passing',[(i,j,4-i-j) for i in range(5) for j in range(5-i)
                  if (cof[6:]@[i,j,4-i-j])%729==0])
masked=a.copy()
masked[3]=0
print('masked determinant',det(masked),'mod',det(masked)%729)
possible=[x for x in range(197) if (det(masked)+x*cof[3])%729==0]
print('possible index total',possible)
assert possible==[111] and det(a)==600*729
for prefix in [(11,26),(13,24),(24,13),(26,11)]:
    y=np.r_[prefix,w[3][2:]]
    print(prefix,y.sum(),gp[y].sum())
perms=np.array(list(itertools.permutations(a)))
valid=det(perms)%729==0
same=(perms.reshape(-1,3,3).sum(2)==A.sum(1)).all(1)
print('permutations',len(perms),valid.sum(),same.sum(),(same&valid).sum())
assert {tuple(y) for y in perms[same&valid]}=={tuple(A[:,order].ravel()) for order in itertools.permutations(range(3))}

hits=[]
nt=0
for section in range(7,18):
    group=json.loads(next(root.glob(f"{section:03d}_*/section.json")).read_text(encoding="utf-8"))['pages']
    vals,_=words(group)
    r=det(windows(np.array([u.sum() for u in vals]),9))
    nt+=len(r)
    hits.extend((section,int(j+1),int(r[j]//729)) for j in np.flatnonzero(r%729==0))
print('all sections',nt,hits)

# Transfer within later 3-page spans. The divisor and targets are the
# actual combined length and individual lengths of each local span.
# Windows in overlapping spans are counted separately.
count=np.zeros(6,dtype=int)
for section in range(8,15):
    group=json.loads(next(root.glob(f"{section:03d}_*/section.json")).read_text(encoding="utf-8"))['pages']
    for k in range(len(group)-2):
        sub=group[k:k+3]
        target=np.array([sum(c in ab for c in p['text']) for p in sub])
        if min(target)==0:continue
        vals,period=words(sub)
        # Exclude first and last words, which can be clipped by page edges.
        if len(vals)<11:continue
        m=windows(np.array([u.sum() for u in vals])[1:-1],9)
        raw=m.reshape(-1,3,3).sum(2)
        extra=4*windows(period[1:-1],9)[:,::3]
        fit=(raw+extra==target).sum(1)
        test=(det(m)%target.sum()==0)
        count+=[1,len(m),test.sum(),(fit>=2).sum(),(fit==3).sum(),(test&(fit>=1)).sum()]
print('spans,windows,divisible,2+ rows,3 rows,divisible with >=1 row',count)

# Single-page transfer, excluding the first and last (possibly partial)
# words. Compare raw vs +4 and all small offsets for marked triples.
diff=[]
for p in pages[3:56]:
    vals,period=words([p])
    if len(vals)<5:continue
    total=sum(map(len,vals))
    triples=windows(np.array([u.sum() for u in vals])[1:-1],3).sum(1)
    diff.extend((total-triples)[period[1:-3].astype(bool)])
print('marked starts',len(diff),'exact hits at offsets 0..5',[diff.count(i) for i in range(6)])
