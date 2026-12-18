"""R32. Give the root of a pinned cicada_tools checkout as argument 1."""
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
ab = "ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"

def runs(t):
    return re.findall("[ᚠ-᛿]+", t)

def lines(page):
    return [tuple(map(len, runs(l))) for l in page["text"].splitlines()]

pairs = [(i, j+1, a, b[::-1]) for i, p in enumerate(pages)
         for j, (a,b) in enumerate(itertools.pairwise(lines(p)))]

def near(a, b):
    return len(a) >= 3 and len(a) == len(b) and sum(a) == sum(b) and sum(abs(x-y) for x,y in zip(a,b)) == 2

print("Pairs, equal length, also equal fragment count", len(pairs),
      sum(sum(a)==sum(b) for _,_,a,b in pairs),
      sum(sum(a)==sum(b) and len(a)==len(b) for _,_,a,b in pairs))
print("Mirrored near matches", [p for p in pairs if near(*p[2:])])
rng = np.random.default_rng(3301)
hit = np.zeros(10000, bool)
for i,j,a,b in pairs:
    if len(a)<3 or len(a)!=len(b) or sum(a)!=sum(b):
        continue
    if sum(abs(x-y) for x,y in zip(sorted(a),sorted(b)))>2:
        continue
    def shuffled(t):
        return rng.permuted(np.broadcast_to(t,(len(hit),len(t))),axis=1)
    hit |= abs(shuffled(a)-shuffled(b)).sum(1)==2
print("Any near match in null", hit.sum(), len(hit))

texts = [p["text"].replace("\n","") for p in pages[:3]]
sizes = [sum(c in ab for c in text) for text in texts]
words = runs("".join(texts))
lengths = np.array(list(map(len,words)))
values = np.array([sum(ab.index(c) for c in w) for w in words])
assert sizes == [262,266,201] and len(words)==158
print("Page lengths",sizes,"groups 84-92",values[83:92],values[89:92].sum())
assert values[83:86].sum()==262 and values[86:89].sum()==266
stream = np.array([ab.index(c) for text in texts for c in text if c in ab])
print("Next 18",stream[394:412].sum())
for data in [stream,values]:
    c = np.r_[0,data.cumsum()]
    print("Half-open triples",[(i,int(j),int(k)) for i in range(len(c))
          for j in np.flatnonzero(c==c[i]+262) for k in np.flatnonzero(c==c[j]+266)])

# For each word boundary, allow any number of full words on either side.
# Sorted cumulative sums are packed into disjoint intervals for searchsorted.
def matches(batch):
    c = np.pad(batch.cumsum(1),((0,0),(1,0)))
    c += np.arange(len(c))[:,None] * 50000
    def present(y):
        flat = c.ravel()
        return flat[np.searchsorted(flat,y).clip(max=len(flat)-1)] == y
    available = {d:present(c+d) for n in sizes for d in (n,-n)}
    fixed = available[-262] & available[266]
    broad = np.logical_or.reduce([available[-a] & available[b] for a,b in itertools.permutations(sizes,2)])
    return np.array([fixed.any(1).sum(), broad.any(1).sum()])

print("Original",matches(values[None,:]))
rng = np.random.default_rng(3301)
totals = np.zeros(2,int)
for _ in range(100):
    batch = np.tile(values,(200,1))
    for length in np.unique(lengths):
        cols = lengths==length
        batch[:,cols] = rng.permuted(batch[:,cols],axis=1)
    totals += matches(batch)
print("20000 length-preserving controls, fixed pair and any ordered pair",totals)

# Post hoc: count a preceding period as four, a hyphen as zero.
# Carry words through line/page breaks. Ignore red markup.
def transfer(group):
    pagestr = [p['text'].replace('\n','').replace('<','').replace('>','') for p in group]
    tgt = np.array([sum(c in ab for c in t) for t in pagestr[:3]])
    text = ''.join(pagestr)
    m = list(re.finditer('[ᚠ-᛿]+',text))
    v = np.array([sum(ab.index(c) for c in w[0]) for w in m])
    bonus = np.array([4*int(bool(w.start() and text[w.start()-1]=='.')) for w in m])
    totals = np.convolve(v,[1,1,1],mode='valid')
    blocks = np.stack([totals[i:i+len(v)-8] for i in [0,3,6]],1)
    add = np.stack([bonus[i:i+len(v)-8] for i in [0,3,6]],1)
    print(group[0]['number'],tgt,len(blocks),np.flatnonzero((blocks==tgt).all(1))+1,np.flatnonzero((blocks+add==tgt).all(1))+1,(blocks+add==tgt).sum(1).max())
    if group[0]['number']==0:
        print("Adjustment",add[83])
        rng = np.random.default_rng(3301)
        ctr = np.zeros(2,int)
        for _ in range(100):
            b = np.tile(v,(200,1))
            for length in np.unique(lengths):
                cols = lengths==length
                b[:,cols] = rng.permuted(b[:,cols],axis=1)
            t = b[:,:-2]+b[:,1:-1]+b[:,2:]
            test = np.stack([t[:,i:i+len(v)-8] for i in [0,3,6]],2)
            ctr += [((test+add==tgt).all(2)).any(1).sum(),((test+add==tgt).all(2))[:,83].sum()]
        print("Post hoc null anywhere and at group 84",ctr)

for section in range(7,15):
    transfer(json.loads(next(root.glob(f"{section:03d}_*/section.json")).read_text(encoding="utf-8"))['pages'])

# Condition on the first two fitted blocks. Last lengths are distinct.
pools = [values[(lengths==n)&((np.arange(158)<83)|(np.arange(158)>=89))] for n in lengths[89:92]]
dist = np.array([sum(t) for t in itertools.product(*pools)])
print("Conditional third block",list(map(len,pools)),len(dist),[(d,int((dist==201-d).sum())) for d in range(6)])
