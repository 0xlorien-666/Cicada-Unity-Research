"""R40 follow-up. Run after r40_geometry.py, using its raw output and known pinned text JSONs."""
import ast,sys,collections,hashlib,json
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
root=Path(sys.argv[1])
text=Path(sys.argv[2]).read_text()
known=json.load(open(sys.argv[3],encoding='utf8'))
expected={'000_a_warning':'8a47614e0afe135437aa36c4bfb1127f0d23f4c9ecde63c07247948c20e83fa8','001_welcome':'bfb44f76bbd9f561277bb9dffd8ad46a3272042c75d6763b7cbef6f7a1879dae','002_some_wisdom':'f7341bb871310e220c4db04337ab1202d9a40e591d5c478f87540a2186265c4c','003_a_koan':'4dd074a0108c06d1037e5cad6cb4bcf83358def3220a3821c8ef0d4522c01969','004_the_loss_of_divinity':'f997ebfcdbbe45d9ff508e0f501d2d82215ae6502276405f8656d11b43ec8cc2','005_a_koan':'71e7aeca4cc026bb8c111e9c8a16befa1d70af195b71fe548544571a990a96bf','006_an_instruction':'0c9387219f3ed2334863d551d7f8c6ed6661bb0719b402df00eaa5c60cef6a95','016_an_end':'7a9469c823127490fbdf036a638d085689b51837f2efc6f7491d54a6e1304c3f','017_parable':'dfd2297554e399c2131b003537e1613109495af969d7c427da5bd2ae3dde5455'}
for k,h in expected.items():assert hashlib.sha256(json.dumps(known[k]['data'],sort_keys=True).encode()).hexdigest()==h
caps={};bands={}
for line in text.splitlines():
    s=line.split()
    if s[0:1]==['cap']:
        key=(int(s[1]),int(s[2]),int(s[4]))
        caps[key]=(s[3],*map(int,s[5:10]))
    if s[0:1]==['layout']:
        key=tuple(map(int,s[1:4]))
        bands[key]=ast.literal_eval(line.split('capLeft ',1)[1].split(' drop-cap')[0])
def extent(key):
    q=bands[key][:3];g,x,y,w,h,a=caps[key]
    if len(q)!=3 or abs(q[0][0]-y)>15:return None
    if not all(100<=hi-lo<=130 for lo,hi,_,__ in q):return None
    if not all(150<=q[i+1][0]-q[i][0]<=300 for i in [0,1]):return None
    return q[-1][1]-q[0][0]
cal=(2,0,1);margin=caps[cal][4]-extent(cal);print('cal p0 margin pixels',margin)
res=[]
for key,v in caps.items():
    e=extent(key)
    if e is None:print('excluded band layout',key);continue
    r=v[4]-(e+margin)
    print('three-band span',key,'height',v[4],'span',e,'residual',r)
    if key!=cal:res.append((key,r))
print('held-out valid',len(res),'within 4px',sum(abs(r)<=4 for k,r in res),'outside',[(k,r)for k,r in res if abs(r)>4])
# Exact shape crop registered previously, no new threshold tuning.
def mask(k):
    g,x,y,w,h,a=caps[k]
    f=('lp1_'if k[0]==1 else 'p')+str(k[1])+'.jpg'
    d=np.array(Image.open(root/f).convert('RGB'))[y:y+h,x:x+w,:].astype(np.int16)
    r,g,b=d.transpose(2,0,1);m=(r>=80)&(r-g>=30)&(r-b>=30)
    lab,n=ndi.label(m,np.ones((3,3),int));z=np.bincount(lab.ravel());z[0]=0
    m=lab==z.argmax();assert m.sum()==a
    h,w=m.shape;f=220/max(h,w);p=np.array(Image.fromarray(m).resize((max(1,round(w*f)),max(1,round(h*f))),Image.Resampling.NEAREST),bool)
    out=np.zeros((256,256),bool);y=(256-p.shape[0])//2;x=(256-p.shape[1])//2;out[y:y+p.shape[0],x:x+p.shape[1]]=p;return out
for a,b in [((2,3,120),(2,57,1)),((1,13,1),(1,15,1)),((1,12,130),(1,13,1))]:
    va=caps[a];vb=caps[b];ma=mask(a);mb=mask(b)
    rh=vb[4]/va[4];rw=vb[3]/va[3];ra=vb[5]/va[5]
    print('scale',a,b,'height,width,area ratios',rh,rw,ra,'area vs height-squared',ra/(rh*rh),'IoU',(ma&mb).sum()/(ma|mb).sum())
# Known families and exact short prefixes;
# LP1 numbering from sequential section page ordering, LP2 actual filename number.
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
pg={};p1=0
for sec in sorted(known):
    v=known[sec]['data']
    fam='+'.join(t['type'].replace('Transformer','')for t in v['transformers']) or 'identity'
    for p in v['pages']:
        if int(sec[:3])<7:p1+=1;k=(1,p1)
        else:k=(2,p['number'])
        pg[k]=(sec,fam,[A.index(c)for c in p['text'] if c in A])
records=[]
for k,v in caps.items():
    if k[:2] not in pg:continue
    sec,family,raw=pg[k[:2]]
    ix=k[2]-1
    assert raw[ix]==A.index(v[0]);prefix=tuple(raw[ix:ix+3])
    records.append((k,sec,family,prefix))
    print('known cap',k,'section',sec[:3],family,'prefix indices',prefix)
for n in (1,2,3):
    by=collections.defaultdict(set)
    for k,s,f,p in records:by[p[:n]].add(f)
    conflict=[(p,sorted(v)) for p,v in by.items() if len(v)>1]
    anysupport=unique=correct=0
    for k,s,f,p in records:
        v={f2 for k2,s2,f2,q in records if s2!=s and p[:n]==q[:n]}
        anysupport+=bool(v)
        unique+=len(v)==1
        correct+=v=={f}
    print('prefix',n,'distinct',len(by),'conflicting',conflict,'heldout support',anysupport,'unique',unique,'correct',correct,'total',len(records))

# Frozen Hollow holdout: one exact supported prefix model; no forced extrapolation.
h=json.load(open(root/'hollow.json',encoding='utf8'))
assert hashlib.sha256(json.dumps(h,sort_keys=True).encode()).hexdigest()=='2a01c34dd91f771f6f397bbe7474bf3b33174cec0258bc3eaf43b5795d068f82'
p=next(p for p in h['pages'] if p['number']==54)
prefix=tuple(A.index(c)for c in p['text'] if c in A)[:3]
print('Hollow cap prefix',prefix)
for n in (2,3):
    candidates=[(s,f)for _,s,f,q in records if q[:n]==prefix[:n]]
    support=len({s for s,f in candidates})
    fam={f for s,f in candidates}
    print('Hollow prefix length',n,'support',support,'families',list(fam),'nominee',next(iter(fam)) if support>=2 and len(fam)==1 else 'UNASSIGNED')
mh=mask((2,54,1))
for k in [(1,13,1),(1,15,1),(1,12,130)]:
    m=mask(k);print('Hollow cap IoU with',k,'family',pg[k[:2]][1],(m&mh).sum()/(m|mh).sum())
