from pathlib import Path
import numpy as np
from PIL import Image
import hashlib
SHAS={8:'504f0e193c393f67e16643cbe9b6288190b5a4e4',9:'87a98edc542fec46bf087efd1446f6bbfa342bf2',10:'1c9fd75320b61e4bed7eb70d8c14d2fad4b87923',11:'df68046a383a4a216841552fdcd3979f25612a0f',12:'594ca9b258b15ac1d32497b869d3fa4ef6805ddf',13:'932313ad53dbc18b435b4c43f0e3c827547948c9',14:'2368c574b645782e8ab8f1a5d0f58d0955cb3025'}
S={}
for p,expected in SHAS.items():
 data=Path(f'r56/p{p}.jpg').read_bytes();assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==expected
 y=np.array(Image.open(f'r56/p{p}.jpg').convert('L'));assert y.shape==(3600,2400);S[p]=y[:,0:576] if p%2==0 else y[:,1824:]
def reg(a,t):
 y,x=np.where(a<t);return a[y.min():y.max()+1,x.min():x.max()+1]<t,(x.min(),y.min(),x.max()+1,y.max()+1)
def iou(a,b):
 h=max(a.shape[0],b.shape[0]);w=max(a.shape[1],b.shape[1]);A=np.zeros((h,w),bool);B=A.copy();A[:a.shape[0],:a.shape[1]]=a;B[:b.shape[0],:b.shape[1]]=b;return (A&B).sum()/(A|B).sum()
ops=[lambda x:x,lambda x:x[:,::-1],lambda x:x[::-1,:],lambda x:x[::-1,::-1]]
for t in [80,100,130]:
 ref,rb=reg(S[10],t);print('threshold',t,'ref',rb)
 for p,a in S.items():
  m,b=reg(a,t);print(p,'bbox',(b[0]+(1824 if p%2 else 0),b[1],b[2]+(1824 if p%2 else 0),b[3]),'shift',b[0]+(1824 if p%2 else 0)-rb[0],b[1]-rb[1],'I/H/V/R180',np.round([iou(ref,f(m)) for f in ops],6),'same parity mask',np.array_equal((S[9 if p%2 else 10]<t),a<t))
print('control horizontal reflection',[round(iou(ref,op(ref[:,::-1])),6) for op in ops])
# Exact source equality of raw grayscale crops, distinguish JPEG quantization.
for p in range(8,15):
 a=S[p];b=S[9 if p%2 else 10];print('same side grayscale',p,'identical pixels count',np.sum(a==b),'total',a.size,'mean abs diff',np.mean(np.abs(a.astype(int)-b.astype(int))))
# visual difference p8 vs p10, same side
A=(S[8]<100);B=(S[10]<100);R=np.ones((*A.shape,3),dtype=np.uint8)*255;R[A&B]=[25,25,25];R[A&~B]=[200,0,0];R[B&~A]=[0,140,210];Image.fromarray(R[650:2920,:]).resize((288,1135)).save('r56/p8_p10_overlay.png')
