exec(open('r67/tail.py').read().split('for i in range(220')[0])
sx=x0+par[1]+(2.604+par[3]/100)*X
sy=1100+y0+par[0]+(2.604+par[2]/100)*Y
print('mapped',sx[m].min(),sx[m].max(),sy[m].min(),sy[m].max())
for i,(x,y) in enumerate([(sx,sy),(1728+sx,sy),(629-sx,3577-sy),(2357-sx,3577-sy)]):
 ink=sample(par,Y,X,S[i])>z+.5
 k=((x<600)|(x>=1800))&(x>=0)&(x<2400)
 print(i,'margin,off,central',np.sum(m&k),np.sum(m&((x<0)|(x>=2400))),np.sum(m&(x>=600)&(x<1800)),'wing',stats(Y<130,ink),'prejoin',stats(sy<1789,ink),'post',stats(sy>=1789,ink))
for end in [1789,1800]:
 for k in [sy<end,sy>=end]:
  print(end,stats(k,pred))
from scipy.ndimage import label
for page in [26,57]:
 im=Image.open('r57/p26.jpg' if page==26 else 'r56/p57.jpg')
 a=255-np.asarray(im.convert('L'),float)
 for t in [20,60,127]:
  k=a>t
  if page==26:k[:,590:1810]=False
  else:k[:1900]=False
  j,i=np.where(k)
  print('bounds',page,t,i.min(),i.max(),j.min(),j.max(),i[i<600].max() if page==26 else '',i[i>=1800].min() if page==26 else '')
  if page==26:
   for mask in [k[:,:590],k[:,1810:]] if page==26 else [k]:
    b,n=label(mask,np.ones((3,3)))
    hi=np.argmax(np.bincount(b.ravel())[1:])+1
    j,i=np.where(b==hi);print('connected',len(i),j.min(),j.max(),i.min(),i.max())
