import hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from sympy import primerange
from itertools import product
ROOT=Path(__file__).parent
Z=ROOT/'cicada_work/cicada5-research.zip'
with zipfile.ZipFile(Z) as z:
    d=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos'])
    good=set(map(tuple,json.loads(z.read('cicada5/geom/good_lines.json'))))
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P=(np.array(list(primerange(2,100000)))-1)%29
q=d[d.page==56].reset_index(drop=True); c=q.rune.to_numpy(); F=np.flatnonzero(c==0)
h=hashlib.sha256(''.join(A[i] for i in c).encode()).hexdigest();assert h=='c7fbf793ff74c949c7e250d1ed4e9d420a48f4ceef604dc00b10f02971c6bb6e'
print('p56 SHA256',h,'F indices',F.tolist())
def decode(c,order,skip,reset=False,lines=None,phase=0):
    y=c.copy(); k=phase; prev=None
    for i in order:
        if reset and lines[i]!=prev:k=phase
        if not skip[i]:y[i]=(c[i]-P[k])%29;k+=1
        if reset:prev=lines[i]
    return y
skip=np.zeros(len(c),bool);skip[F[3]]=True
ref=decode(c,np.arange(len(c)),skip);assert len(c)==85
# Known geometry: change direction of clock assignment, not output reading order.
l=q.line.to_numpy();j=q.pos.to_numpy();x=(q.x0+q.x1).to_numpy()/2; y=q.y0.to_numpy();
routes={'written':np.arange(len(c)),'horizontal reflection':np.lexsort((-j,l)),'vertical reflection':np.lexsort((j,-l)),'half-turn':np.arange(len(c))[::-1], 'alternating rows':np.lexsort((np.where(l%2,-j,j),l)), 'opposite alternating rows':np.lexsort((np.where(l%2,j,-j),l)), 'column by glyph index':np.lexsort((l,j)), 'column by pixel x':np.lexsort((y,x)), 'centre outward':np.argsort(((x-x.mean())/np.ptp(x))**2+((y-y.mean())/np.ptp(y))**2,kind='stable')}
routes['outside inward']=routes['centre outward'][::-1]
print('p56 clock assignment at physical positions, matches of 85 incl unchanged interrupt:')
for name,route in routes.items():
    out=decode(c,route,skip); print(name,int((out==ref).sum()))
for name,mask in [('count every F',np.zeros(len(c),bool)),('skip every F',c==0)]:print(name,int((decode(c,routes['written'],mask)==ref).sum()))
print('reset clock each line',int((decode(c,routes['written'],skip,True,l)==ref).sum()))
print('all F subsets fixed published order',[(sum((decode(c,routes['written'],np.isin(np.arange(len(c)),F[np.array(bits,dtype=bool)]))==ref)),bits) for bits in product([0,1],repeat=5) if sum((decode(c,routes['written'],np.isin(np.arange(len(c)),F[np.array(bits,dtype=bool)]))==ref))>=80])
# LP2 incomplete map: every accepted line independently. Avoid invented missing addresses.
# Candidate model explicitly line-reset (already fails p56), so this is a separate weak hypothesis test.
valid=d[[ (a,b) in good for a,b in zip(d.page,d.line) ]]
print('good lines',len(good),'boxes',len(valid),'unsolved boxes',len(valid[valid.page<56]))
# Fit smoothed unigram model from known p56 plaintext (exclude null) and mapped p57 direct control.
# p57 map incomplete; use only good lines. No plaintext is printed.
train=np.r_[ref[~skip],valid[valid.page==57].rune.to_numpy()]; counts=np.bincount(train,minlength=29); logp=np.log2((counts+2)/(len(train)+58));
# line reset, fixed prime offsets 0..28, clock orientation alternate by page or line, skip every F vs none.
# Score on each page separately; compare to uniform model. Train on roots 8,9,10; held out 11..14; separate dot pages 7/23.
configs=list(product(['forward','reverse','page_alternate','line_alternate'],['count','skip_all'],range(29)))
page_scores={};page_n={}
for pn,pg in valid[valid.page<56].groupby('page'):
    lines=[(ln,r.rune.to_numpy()) for ln,r in pg.groupby('line')]; page_n[pn]=sum(len(v) for _,v in lines); scores=[]
    for route,mode,phase in configs:
        total=0
        for ln,v in lines:
            rev=(route=='reverse' or route=='page_alternate' and pn%2 or route=='line_alternate' and ln%2)
            w=v[::-1] if rev else v; mask=w==0 if mode=='skip_all' else np.zeros(len(w),bool)
            k=np.cumsum(~mask)-(~mask); out=np.where(mask,w,(w-P[phase+k])%29)
            total+=sum(logp[out]+np.log2(29))
        scores.append(total)
    page_scores[pn]=np.array(scores)
def agg(pages):return sum(page_scores[i] for i in pages)/sum(page_n[i] for i in pages)
a=agg([8,9,10]);b=agg([11,12,13,14]);i=a.argmax();print('tree train n',sum(page_n[x] for x in [8,9,10]),'test n',sum(page_n[x] for x in [11,12,13,14]),'candidates',len(configs));print('best train',configs[i],round(a[i],5),'held',round(b[i],5),'held rank',int((b>b[i]).sum()+1),'best held',configs[b.argmax()],round(b.max(),5));print('dot pages same config',[(pn,page_n[pn],round(page_scores[pn][i]/page_n[pn],5)) for pn in [7,23]])
print('baseline uniform gain on known plaintext',round(float(np.mean(logp[train]+np.log2(29))),5))
print('Note: line-local resets not whole-page clocks; limited unigram model, not plaintext verification.')
