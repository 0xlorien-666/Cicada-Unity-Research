"""R36. Give the pinned liber_primus directory or a bundled pages JSON list."""
import hashlib, itertools, json, math, re, sys
from pathlib import Path
import numpy as np

root = Path(sys.argv[1])
if root.is_file():
    pages=json.loads(root.read_text())
else:
    pages=[]
    for i in range(7,18):
        path=next(root.glob(f"{i:03d}_*/section.json"))
        pages.extend(json.loads(path.read_text(encoding='utf8'))['pages'])
assert hashlib.sha256(json.dumps(pages,sort_keys=True).encode()).hexdigest()=='afe8aa27c5fcd366a90ea0fd437828624d6dc8459887f241aa706a4d2ebc3b1d'
ab="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
def vals(t): return np.array([ab.index(c) for c in t if c in ab],dtype=int)
basis=np.array([[math.comb(i,k) for k in (2,3)]for i in range(7)])
def breaks(t):
    return [len(vals(t[:m.start()])) for m in re.finditer(r'-\n|\n-',t)]
allbreaks=[breaks(p['text']) for p in pages]
print("Page-local single-dot line joins",[(i,allbreaks[i]) for i in range(32,40)])
print("Single-join runs",[(g[0],g[-1]) for g in [list(k) for v,k in itertools.groupby(range(58),lambda i:len(allbreaks[i])==1) if v]])
odd={}
for i in (36,37,38):
    t=pages[i]['text']
    for m in re.finditer(r'<([1-5])>',t):
        odd[int(m[1])]=len(vals(t[:m.start()]))
print("Red numeral offsets",odd)
def wset(p):
    return {r for b in allbreaks[p] for r in range(b-5,b+1) if 1<=r<=len(vals(pages[p]['text']))-6}
eligible={(p,r)for p in range(33,40)for r in wset(p)}
assert len(eligible)==42
def route(base,step):
    return [(i,base,i+1,base+step) for i in range(33,39) if (i,base) in eligible and (i+1,base+step) in eligible]
print("Layout-only route",route(odd[1],odd[5]))
print("All ordered distinct base/step choices",[(i,j,route(odd[i],odd[j]))for i,j in itertools.permutations(odd,2) if route(odd[i],odd[j])])
def rows(p):
    return np.lib.stride_tricks.sliding_window_view(vals(pages[p]['text']),7)
def coeff(p,r):
    return rows(p)[r-1]@basis
for p,r in sorted(eligible):
    h=coeff(p,r)
    if np.all(h%91==0):
        print("Hit",p,r,rows(p)[r-1],h)
        assert np.array_equal(rows(p)[r-1,2:]@basis[2:],h)
for n in odd.values():
    if n:print('divisor',n,[(p,r)for p,r in sorted(eligible)if np.all(coeff(p,r)%n==0)])
print("Other occurrences of this same two-page address rule")
addresses=[]
for p in range(57):
    if 99 in wset(p) and 156 in wset(p+1):addresses.append(p)
print(addresses)
for p in (38,39):
    a=vals(pages[p]['text'])
    h=np.lib.stride_tricks.sliding_window_view(np.r_[a,a[:6]],7)@basis
    print('circular matches',p,(np.flatnonzero((h%91==0).all(1))+1).tolist())
# Condition on the observed arithmetic hits. Move each page's single line-end
# label to each possible interior line break, leaving its rune stream intact.
def options(p,start):
    ls=[len(vals(l))for l in pages[p]['text'].splitlines() if len(vals(l))]
    ends=np.cumsum(ls)[:-1]
    return int(((ends>=start)&(ends<start+6)).sum()),len(ends)
print('line assignment',options(38,99),options(39,156))
# All valid page-local starts, including solved pages. Count every mark.
size=0
for p in range(58):
    if len(vals(pages[p]['text']))<7:continue
    hs=rows(p)@basis
    size+=len(hs)
    for r in np.flatnonzero((hs%91==0).all(1))+1:
        print('all pages hit',p,int(r),hs[r-1],r in wset(p))
print('page-local windows',size)
for p in range(37,41):
    r=odd[1]+(p-38)*odd[5]
    print('linear extension',p,r,r in wset(p),coeff(p,r),coeff(p,r)%91)
# Direction and off-by-one sensitivity
for change in [-1,0,1]:
    for sign in [1,-1]:
        print('offset/sign',change,sign,route(99+change,sign*57))
# Free choice among the red offsets as address, step and modulus.
# Control: move the single join uniformly among the existing line breaks on
# each page 33..39. Compute all 20 address choices over all six page pairs.
ends={}
for p in range(33,40):
    ends[p]=np.cumsum([len(vals(l)) for l in pages[p]['text'].splitlines() if len(vals(l))])[:-1]
def crosses(p,r):
    return (1<=r<=len(rows(p))) & (ends[p]>=r) & (ends[p]<r+6)
def count_layouts(choices):
    ways=np.ones(len(ends[33]),dtype=np.int64)
    total=ways.sum()
    for p in range(33,39):
        bad=np.zeros((len(ends[p]),len(ends[p+1])),bool)
        for a,b in choices:
            bad|=crosses(p,a)[:,None]&crosses(p+1,a+b)[None,:]
        ways=ways@(~bad).astype(np.int64)
        total*=len(ends[p+1])
    return int(total-ways.sum()),int(total)
print('reassigned joins exact, fixed address',count_layouts([(99,57)]))
print('reassigned joins exact, flexible addresses',count_layouts(list(itertools.permutations(odd.values(),2))))
wide=[(a+delta,sign*b) for a,b in itertools.permutations(odd.values(),2) for sign in (-1,1) for delta in (-1,0,1)]
print('reassigned joins exact, two signs and three offsets',count_layouts(wide))
print('wider observed',sorted(set(q for a,b in wide for q in route(a,b))))
print('alternative offset',coeff(38,98),coeff(39,155))
for p in (33,39):
    t=pages[p]['text']
    split=t.index('\n\n')
    print('large three-dot break, before and after',p,len(vals(t[:split])),len(vals(t[split:])))
assert route(odd[1],odd[5])==[(38,99,39,156)]
assert all(np.all(coeff(p,r)%odd[3]==0) for p,r in [(38,99),(39,156)])
