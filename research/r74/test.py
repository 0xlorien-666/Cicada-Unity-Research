exec(open('r73/match.py').read().split('for z in [V,W]')[0])
def gaps(z,r,p,y):
 a=arc(z,r,y)
 return theta[find_peaks(-a,prominence=p*a.max(),distance=9)[0]]
def test(v,y,p,train,hold):
 pairs=[(gaps(U,r,p,y),gaps(v,r,p,y)) for r in train]
 def fit(sign):
  def score(k):return sum(count(a,np.sort(sign*b)+k,3) for a,b in pairs)
  return max((score(k),-abs(k),k) for k in range(-25,26))
 def evaluate(sign,k):
  rows=[(marks(U,r,p,y),np.sort(sign*marks(v,r,p,y))+k) for r in hold]
  matches=sum(count(a,b,7) for a,b in rows)
  return matches,sum(len(a) for a,b in rows),sum(len(b) for a,b in rows)
 return [(s,fit(s)[0],fit(s)[2],evaluate(s,fit(s)[2])) for s in [1,-1]]
A=range(50,76,5);B=range(105,126,5)
for tr,te in [(A,B),(B,A)]:
 print(tr,te)
 for v in [V,W]:
  for y in [135,142,149]:
   for p in [.075,.10,.15]:
    print('15' if v is V else '30',y,p,test(v,y,p,tr,te))
for band in [A,B]:
 for s in [1,-1]:
  print('zero rotation',band,s,sum(count(marks(U,r),np.sort(s*marks(V,r)),7) for r in band))
