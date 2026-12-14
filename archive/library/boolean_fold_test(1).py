import zipfile,json,io,itertools,collections
import numpy as np
from PIL import Image,ImageDraw
z=zipfile.ZipFile('/mnt/data/cicada_tools-main.zip')
root='cicada_tools-main/liber_primus/'
alpha='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
pr=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]); pages={}; train=[]
for n in z.namelist():
 if n.endswith('section.json'):
  d=json.loads(z.read(n))
  for p in d['pages']:
   a=np.array([alpha.index(c) for c in p['text'] if c in alpha],dtype=int)
   if 'number' in p: pages[p['number']]=a
   if any(s in n for s in ['002_some','004_the_loss']):train.append(a)
counts=np.ones((29,29));
for a in train: np.add.at(counts,(a[:-1],a[1:]),1)
log=np.log(counts/counts.sum(axis=1,keepdims=True))
def score(a):return float(log[a[:-1],a[1:]].mean())
def rop(a,b,k,m):
 return (np.zeros_like(a)|(~a&~b if k&1 else 0)| (a&~b if k&2 else 0)| (~a&b if k&4 else 0)| (a&b if k&8 else 0))&m
# source artwork: fixed edge strips, four orientations, all 16 operations
ims=[]
for p in [33,34,39]:
 im=Image.open(io.BytesIO(z.read(root+f'013_cuneiform/{p}.jpg'))).convert('RGB').resize((480,720)); ims.append(np.asarray(im).min(2)<110)
a=ims[0][-120:]; b=ims[1][:120][::-1,::-1]; names=['ZERO','NOR','A minus B','NOT B','B minus A','NOT A','XOR','NAND','AND','XNOR','A','A or NOT B','B','B or NOT A','OR','ONE']
out=Image.new('RGB',(1000,680),'white'); d=ImageDraw.Draw(out)
for k in range(16):
 r=rop(a.astype(int),b.astype(int),k,1); x=k%4*250;y=k//4*170; d.text((x+5,y+5),f'{k:X}  {names[k]} | {r.sum()} ink px',fill='black'); out.paste(Image.fromarray((255*(1-r)).astype('uint8')).resize((240,60)),(x+5,y+30));
 # show input overlay
 rgb=np.full((*a.shape,3),255,np.uint8);rgb[a]=[190,55,55];rgb[b]=[55,100,190];rgb[a&b]=[120,55,140];out.paste(Image.fromarray(rgb).resize((240,60)),(x+5,y+100))
out.save('/mnt/data/boolean_flap_atlas.png')
# numeric masks, both base interpretations, reversed reading, two encodings, four bit widths appropriate to encoding
keys=[[17,13,55,1],[1,55,13,17],[23,19,85,1],[71,31,55,1],[1033,3301],[4147,13057],[3301,1033],[13057,4147],[1,0,3,3],[3,3,0,1]]
results=[]; unique=set(); total=0
for ki,key in enumerate(keys):
 for mode in ['index','prime']:
  for width in ([5,8,16] if mode=='index' else [7,8,16]):
   for k in range(16):
    for phase in range(len(key)):
     for rev in [False,True]:
      for swap in [False,True]:
       a=pages[33][::(-1 if rev else 1)]; b=np.resize(np.roll(key,phase),len(a)); x=pr[a] if mode=='prime' else a
       r=rop(b,x,k,2**width-1) if swap else rop(x,b,k,2**width-1); r=r%29
       total+=1
       if len(set(r))<10:continue
       t=tuple(r); 
       if t in unique:continue
       unique.add(t); results.append((score(r),ki,mode,width,k,phase,rev,swap))
results.sort(reverse=True);print('total',total,'unique nondegenerate',len(unique),'baseline',score(pages[33]),'parable',score(pages[57]),'best',results[:5]);
# held-out page 39 and shuffled page 33 controls for best model
s,ki,mode,width,k,phase,rev,swap=results[0]
def apply(a):
 a=a[::(-1 if rev else 1)];b=np.resize(np.roll(keys[ki],phase),len(a));x=pr[a] if mode=='prime' else a;return (rop(b,x,k,2**width-1) if swap else rop(x,b,k,2**width-1))%29
print('p39',score(pages[39]),score(apply(pages[39])),'best runes',''.join(alpha[i] for i in apply(pages[33])[:80]));rng=np.random.default_rng(3301); controls=[score(apply(rng.permutation(pages[33]))) for _ in range(1000)];print('fixed model controls',sum(x>=s for x in controls));print('ink',a.shape if False else int(ims[0][-120:].sum()),int(ims[1][:120].sum()),int((ims[0][-120:]&ims[1][:120][::-1,::-1]).sum()))
