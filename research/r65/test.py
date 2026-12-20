import numpy as np,subprocess,io
from PIL import Image
old=Image.open('r64/old.jpg').convert('RGB')
data=old.tobytes().hex()
def render(x,y,interp=True):
 ps=f"""<< /PageSize [432 648] >> setpagedevice
 {x} {y} translate 216 {216*322/530} scale
 /DeviceRGB setcolorspace
 << /ImageType 1 /Width 530 /Height 322 /ImageMatrix [530 0 0 -322 0 322]
 /Decode [0 1 0 1 0 1] /BitsPerComponent 8 /Interpolate {str(interp).lower()} /DataSource currentfile /ASCIIHexDecode filter >> image
 {data}>
 showpage"""
 return Image.open(io.BytesIO(subprocess.check_output(['gs','-q','-dSAFER','-dBATCH','-dNOPAUSE','-sDEVICE=jpeg','-r400','-dJPEGQ=92','-sOutputFile=%stdout','-'],input=ps.encode())))
for p,src in [(53,'r57/p53.jpg'),(55,'r56/p55.jpg')]:
 orig=Image.open(src)
 d=0 if p==53 else 12
 box=(620,2680,1780,3120) if p==53 else (686,2747,1846,3187)
 a=np.array(orig.crop(box).convert('L'),int)
 for x,y in [(108.30,64.08),(108.36,64.08),(108.30,64.04),(108.30,64.12)]:
  im=render(x+d,y-d)
  b=np.array(im.crop(box).convert('L'),int)
  v,u=np.where(b<128)
  print(p,x,y,u.min()+box[0],v.min()+box[1],u.max()+box[0],v.max()+box[1],np.corrcoef(a.ravel(),b.ravel())[0,1],abs(a-b).mean(),im.quantization==orig.quantization,im.info.get('icc_profile')==orig.info.get('icc_profile'))
 print('dpi',orig.info['dpi'])
 sim=render(108.30+d,64.08-d)
 shift=render(108.36+66*d*.18/12,64.08-67*d*.18/12)
 print('same output for pixel and point moves',sim.tobytes()==shift.tobytes())
 if p==55:
  g=np.array(orig.convert('L'))
  for th in (128,180,210,240,250):
   j,i=np.where(g[1400:2550,600:1800]<th)
   if not len(i): print("empty",th);continue
   print('tree',th,'x',600+i.min(),600+i.max(),'y',1400+j.min(),1400+j.max(),'blank rows to old image box',2515-1400-j.max()-1)
