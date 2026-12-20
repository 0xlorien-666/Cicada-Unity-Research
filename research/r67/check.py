exec(open('r67/test.py').read().split('for train in')[0])
from scipy.special import expit
p[:,590:1810]=0
U,V=np.indices((800,630))
S=np.stack([map_coordinates(p,[1100+U,V]),map_coordinates(p,[1100+U,1728+V]),map_coordinates(p,[2477-U,629-V]),map_coordinates(p,[2477-U,2357-V])])
for i in range(4):
 print('source check',i,np.corrcoef(S[0,:600].flatten(),S[i,:600].flatten())[0,1])
def refine(s):
 y,x=np.where(L);sign=1.-2*m[L];w=z[L]+.5
 def err(par):
  delta=sign*(sample(par,y,x,s)-w)
  return expit(delta/1.5).sum()
 return minimize(err,[.47,.86,-.87,-.47,.866,-.75],method='L-BFGS-B',bounds=[(-4,4)]*4+[(.5,1.5),(-4,4)]).x
for s in [S[0],S.mean(0),np.median(S,axis=0),np.minimum(S[:2].mean(0),S[2:].mean(0))]:
 par=refine(s);print('param',par)
 v=sample(par,Y,X,s)
 print('left right total tail',*[stats(k,v>z+.5) for k in [L,~L,m|~m,Y>=240]])
 for j in [-1,1]:print('shift',j,stats(~L,v>np.roll(z,j,1)+.5))
 print('mirror',stats(~L,v[:,::-1]>z+.5))
