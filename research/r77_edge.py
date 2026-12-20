from PIL import Image
import numpy as np
import sys, hashlib
path=sys.argv[1]
print(hashlib.sha256(open(path,'rb').read()).hexdigest())
a=255.-np.array(Image.open(path).convert('L'))[2100:3200,600:1800]
for t in (5,10,20,40,80,120):
 m=a>=t
 for side,b in [('left',m),('right',m[:,::-1])]:
  edge=np.argmax(b[b.any(axis=1)],axis=1)
  bins=np.bincount(edge)
  k=bins.argmax()
  print(t,side,'outer',600+edge.min() if side=='left' else 1799-edge.min(),'mode',600+k if side=='left' else 1799-k,'count',bins[k],'of',len(edge))
for x,y in [(600,900),(1500,1800)]:
 s=a[:,x-600:y-600].mean(axis=0)
 j=np.argmax(abs(np.diff(s)))
 print('largest mean jump',x+j,x+j+1,s[j],s[j+1])
for t in (3,5,7,10,12,15,20):
 for side,b in [('left',a),('right',a[:,::-1])]:
  yy,xx=np.where(b>=t)
  k=xx.min()
  rows=yy[xx==k]+2100
  runs=np.split(rows,np.where(np.diff(rows)>1)[0]+1)
  longest=max(runs,key=len)
  print(t,side,600+k if side=='left' else 1799-k,len(rows),longest[0],longest[-1],b[:,k-1].max(),b[:,k].max())
