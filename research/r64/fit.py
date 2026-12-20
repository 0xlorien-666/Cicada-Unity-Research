exec(open('r64/logo.py').read().split('for im in [old')[0])
from scipy.ndimage import map_coordinates,gaussian_filter
from scipy.optimize import least_squares
o=np.asarray(old,float);p=np.asarray(a,float);r=np.asarray(b,float)
def calc(k,y,x):
 x0,y0,w,h=k
 return map_coordinates(o,[(y-y0+.5)*322/h-.5,(x-x0+.5)*530/w-.5],order=1)
for name,ix in [('left',(620,1095)),('both',(620,1770)),('right',(1310,1770))]:
 y,x=np.mgrid[2695:3110:3,ix[0]:ix[1]:3]
 def err(k):return (calc(k,y,x)-p[y,x]).ravel()
 k=least_squares(err,[600,2515,1200,729],bounds=([580,2490,1170,700],[620,2540,1230,760])).x
 print(name,k,'center',k[:2]+k[2:]/2)
 for lo,hi in [(620,1095),(1095,1310),(1310,1770),(620,1770)]:
  yy,xx=np.mgrid[2695:3110,lo:hi];z=calc(k,yy,xx)
  print(lo,round(cc(z,p[yy,xx]),6),round(cc(z,r[yy+67,xx+66]),6))
 if name=='both':
  for j in range(-4,5):
   v=calc(k+[j,0,0,0],yy,xx);print('dx',j,round(cc(v,p[yy,xx]),6))
