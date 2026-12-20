exec(open('r73/arc.py').read().split('for r in range')[0])
def count(a,b,g):
 i=j=t=0
 while i<len(a) and j<len(b):
  if abs(a[i]-b[j])<=g:t+=1;i+=1;j+=1
  elif a[i]<b[j]:i+=1
  else:j+=1
 return t
def check(z,y=142,p=.1,g=7,start=50,end=126):
 pairs=[(marks(U,r,p,y),marks(z,r,p,y)) for r in range(start,end,5)]
 den=sum(len(a)+len(b) for a,b in pairs)
 def score(k,fl):
  t=sum(count(a,(-b[::-1] if fl else b)+k,g) for a,b in pairs)
  return round(2*t/den,3)
 return sum(len(a) for a,b in pairs),sum(len(b) for a,b in pairs),score(0,0),score(0,1),max((score(k,1),k) for k in range(-25,26))
for z in [V,W]:
 for y in [135,142,149]:
  for p in [.075,.10,.15]:
   print('y p',y,p,check(z,y,p))
 for g in [4,6,8,10]:
  print('tol',g,check(z,g=g))
 for s,e in [(50,85),(85,105),(105,126)]:print(s,e,check(z,start=s,end=e))
for r in [85,90,95,100]:
 for z in [U,V,W]:
  q=arc(z,r);pe=marks(z,r);inds=pe[:-1]+105
  print('gaps',r,pe.tolist(),[int(i-105+np.argmin(q[i:j+1])) for i,j in zip(inds,pe[1:]+105)])
