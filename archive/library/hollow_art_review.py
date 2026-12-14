import numpy as np, cv2, zipfile,io
from PIL import Image,ImageDraw
from scipy.ndimage import binary_fill_holes, gaussian_filter
Z=zipfile.ZipFile('/mnt/data/cicada_work/LP2_pages_40_to_57.zip')
a=np.array(Image.open(io.BytesIO(Z.read('page_55.jpg'))).convert('L'))
m=np.array(Image.open('/mnt/data/visual_revisit_motifs.jpg').convert('L'))
# p32 low-res crop from archived contact sheet, p55 original scan crop
p32=m[459:681,680:899]; p55=a[1440:2480,680:1740]
def crop_mask(x,threshold):
 y,xs=np.where(x<threshold); return x[y.min():y.max()+1,xs.min():xs.max()+1]
def resize(x):return cv2.resize(x.astype(np.float32),(160,160),interpolation=cv2.INTER_AREA)
# threshold grid; preserve full shape bounds, fit independent axis scale by normalizing bounds
res=[]
for t in [90,120,150,180,210]:
 q=crop_mask(p32,t); q=resize(q<t)
 for u in [200,210,220,230,240,245]:
  if p55.min()>=u:continue
  v=crop_mask(p55,u); w=(v<u); f=binary_fill_holes(cv2.morphologyEx(w.astype('uint8'),cv2.MORPH_CLOSE,np.ones((9,9),np.uint8))>0)
  for typ,s in [('outline',w),('filled',f)]:
   s=resize(s)
   for sig in [0,2,4,6,8,12]:
    r=gaussian_filter(s,sig)
    for flip in [False,True]:
     r1=r[:,::-1] if flip else r
     corr=np.corrcoef(q.ravel(),r1.ravel())[0,1]
     res.append((corr,t,u,typ,sig,flip))
print('best fit',max(res));print('outline best',max(r for r in res if r[3]=='outline'));print('filled best',max(r for r in res if r[3]=='filled'))
# save visual comparison at fixed thresholds: do not imply registered match
v=crop_mask(p55,225);w=v<225;f=binary_fill_holes(cv2.morphologyEx(w.astype('uint8'),cv2.MORPH_CLOSE,np.ones((9,9),np.uint8))>0)
canvas=Image.new('RGB',(960,390),'white');d=ImageDraw.Draw(canvas)
for i,(name,arr) in enumerate([('p32 archive crop',p32),('p55 original outline',p55),('p55 computational fill',255*(1-f.astype(np.uint8))) ]):
 im=Image.fromarray(arr.astype('uint8')).convert('RGB');im.thumbnail((300,330));canvas.paste(im,(i*320+(320-im.width)//2,30));d.text((i*320+12,8),name,fill='black')
canvas.save('/mnt/data/hollow_tree_comparison.png')
# mask equality across original pages
L=np.c_[a[770:2850,:570],a[770:2850,-570:]]<128
for p in range(40,56):
 b=np.array(Image.open(io.BytesIO(Z.read(f'page_{p}.jpg'))).convert('L'));R=np.c_[b[770:2850,:570],b[770:2850,-570:]]<128
 assert np.array_equal(L,R)
print('16 identical margin threshold masks')
