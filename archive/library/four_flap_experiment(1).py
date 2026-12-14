import zipfile,io,numpy as np,itertools
from PIL import Image,ImageDraw
z=zipfile.ZipFile('/mnt/data/cicada_tools-main.zip'); paths={int(p.rsplit('/',1)[1][:-4]):p for p in z.namelist() if p.endswith('.jpg') and '/liber_primus/' in p and p.rsplit('/',1)[1][:-4].isdigit()}
print(len(paths))
for p in [5,22,33,50,34,27]: print(p,paths[p])
ims={p:Image.open(io.BytesIO(z.read(paths[p]))).convert('RGB').resize((480,720)) for p in [5,22,33,50,34,27]}
# four-page prior stack 5,50,22,33; choose edge with most ink, no translation
for p,im in ims.items():
 a=np.asarray(im).min(2)<110; print(p,a[:120].sum(),a[-120:].sum())
# fixed edge orientation, bottom rotated to top
ps=[33,22,27,34]; masks=[]
for p in ps:
 a=np.asarray(ims[p]).min(2)<110; masks.append(a[-120:,::-1][::-1] if a[-120:].sum()>a[:120].sum() else a[:120])
c=sum(a.astype(np.uint8)*2**i for i,a in enumerate(masks)); counts=np.bincount(c.ravel(),minlength=16); print('counts',counts,'distinct',2**np.count_nonzero(counts))
# exact output classes via occupied truth table entries, all 65536 enumerated
occupied=np.flatnonzero(counts); print('classes',len({tuple((op>>int(k))&1 for k in occupied) for op in range(65536)}))
ops=[0xaaaa,0xcccc,0xf0f0,0xff00,0x6996,0x8000,0xfffe,0x0116,0xfee8,0xe880,0x0001,0x9669]
canvas=Image.new('RGB',(1000, 5*155),'white'); d=ImageDraw.Draw(canvas)
for i,(p,a) in enumerate(zip(ps,masks)):
 x=(i%2)*500;y=(i//2)*155; d.text((x+8,y+4),f'Input {i}: page {p}',fill='black');canvas.paste(Image.fromarray((~a*255).astype('uint8')).convert('RGB'),(x+8,y+24))
# second image all selected ops
out=Image.new('RGB',(1000,6*150),'white'); dr=ImageDraw.Draw(out)
for i,op in enumerate(ops):
 a=((op>>c.astype(np.int32))&1).astype(bool); x=i%2*500;y=i//2*150;dr.text((x+8,y+3),f'{op:04X} | {a.sum()} ink pixels',fill='black');out.paste(Image.fromarray((~a*255).astype('uint8')).convert('RGB'),(x+8,y+23))
canvas.crop((0,0,1000,310)).save('/mnt/data/four_flap_inputs.png');out.save('/mnt/data/four_flap_ops.png')
from collections import Counter
hist=Counter(); best=[]
for flips in itertools.product(range(4),repeat=4):
 m=[a[::(-1 if f&2 else 1),::(-1 if f&1 else 1)] for a,f in zip(masks,flips)]
 c=sum(a.astype(np.uint8)*2**i for i,a in enumerate(m)); n=np.bincount(c.ravel(),minlength=16); k=np.count_nonzero(n);hist[k]+=1;best.append((k,flips,int(n[15])))
print(hist,sorted(best,reverse=True)[:8]);print('all4',sum(x[2]>0 for x in best))
for a,b in [(17,13),(13,17),(1033,3301),(3301,1033)]:print(a,b,pow(a,b,29))
