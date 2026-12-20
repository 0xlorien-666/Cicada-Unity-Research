exec(open('r73/match.py').read().split('for z in [V,W]')[0])
old=marks
def marks(z,r,p,y):
 a=old(z,r,p,y)+105
 q=arc(z,r,y)
 return np.array([i-105+np.argmin(q[i:j+1]) for i,j in zip(a,a[1:])])
for z in [V,W]:
 for y in [135,142,149]:
  for p in [.075,.1,.15]:print(y,p,check(z,y,p,3))
 for tol in [2,3,4,7]:
  print(tol,check(z,g=tol),check(z,g=tol,start=85,end=105))
 for r in range(50,126,5): print(r,marks(U,r,.1,142).tolist(),marks(z,r,.1,142).tolist())
