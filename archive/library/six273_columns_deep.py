from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import combinations
pages={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
nums=[11,17,21,25,41,44]; X=np.array([pages[p] for p in nums]); V=gp[X]; S=V.sum(1); targets=[279,308,421]
print('page sums and factors, base60, base29, octal, prime indices of factors')
for p,s in zip(nums,S):
 s=int(s); print(p,s,sp.factorint(s),divmod(s,60),[s//841,s//29%29,s%29],oct(s),[(f,sp.primepi(f)) for f in sp.factorint(s)])
print('541',sp.isprime(541),sp.primepi(541),'83/157 indices',sp.primepi(83),sp.primepi(157))
print('27? counts and composition',[(p,len(pages[p])) for p in nums]);print('differences',[(nums[i],nums[j],int(S[j]-S[i]),sp.factorint(int(S[j]-S[i]))) for i,j in combinations(range(6),2)])
print('7 by 39 grid hits, positions (1-based), values and prime index sums')
for i,p in enumerate(nums):
 m=V[i].reshape(7,39); q=X[i].reshape(7,39)
 for j in np.flatnonzero(np.isin(m.sum(0),targets)):
  print(p,j+1,int(m[:,j].sum()),(j+1+39*np.arange(7)).tolist(),m[:,j].tolist(),int(q[:,j].sum()+7))
print('nested 21 column on page25: positions j=4,17,30 of 7x39')
print(V[3].reshape(7,39)[:,[3,16,29]].sum(0),V[3].reshape(21,13)[:,3].sum())
print('p25 col20 and 22',V[3].reshape(7,39)[:,[19,21]].sum(0),'intervening col21',V[3].reshape(7,39)[:,20].sum())
print('7x39 hits residue mod13:',[(p,(j+1),int(V[i].reshape(7,39).sum(0)[j]),j%13+1) for i,p in enumerate(nums) for j in np.flatnonzero(np.isin(V[i].reshape(7,39).sum(0),targets))])
# Compare exact locations across all six (frozen column numbers)
for k,j in [(7,6),(7,22),(7,10),(21,4),(7,15),(7,35),(7,20)]:
 print('cross-page col',k,j,V.reshape(6,k,-1)[:,:,j-1].sum(1).tolist())
# Preselected combined statistic based on prior observed target types. Repeat same scan on every random book, no location restrictions.
def evals(v):
 m=v.reshape(6,7,39).sum(1); q=v.reshape(6,21,13).sum(1)
 h=(m==279).sum(); both=((m==279).any(1)&(q==1033).any(1)).sum(); all3=((m==279).any(1)&(m==421).any(1)&(q==1033).any(1)).sum()
 return np.array([h,both,all3,((m==308).any(1)&(m==421).any(1)).sum(),np.isin(m,targets).sum(),(q==1033).sum()])
obs=evals(V); B=19999; rng=np.random.default_rng(13031); counts=np.zeros(len(obs));means=np.zeros(len(obs));joint=0
for _ in range(B):
 y=V.copy()
 for i in range(6):
  ix=np.flatnonzero(X[i]!=0); y[i,ix]=rng.permutation(y[i,ix])
 t=evals(y);counts+=t>=obs;means+=t;joint+=np.all(t>=obs)
print('stats columns 279, page both 279 and 1033, page triple 279 421 1033, page both 308 421, all target cols, 21col 1033');print('obs',obs,'mean',means/B,'exceed',counts,'/',B,'joint',joint)
# sum-pattern null: shuffle all six page labels? sums fixed under within-page shuffles, so instead draw six pages of 273 runes from pooled six-page composition, preserving F counts on each page.
# test any palindrome and any adjacent pair across six sums; both properties were selected after looking.
def evals2(s):
 pal=sum(str(x)==str(x)[::-1] for x in s); ds=[abs(int(s[i]-s[j])) for i,j in combinations(range(6),2)]; return np.array([pal,ds.count(1)])
obs2=evals2(S); count2=np.zeros(2); joint2=0; f=(X==0); pool=V[~f];
for _ in range(B):
 y=V.copy();y[~f]=rng.permutation(pool); t=evals2(y.sum(1));count2+=t>=obs2;joint2+=np.all(t>=obs2)
print('pooled null palindrome and adjacent sums, observed',obs2,'exceed',count2,'joint',joint2,'/',B)
# Adjacent three-column block vs strided three-column block, exact 29 difference.
# Also broad test of any two disjoint three-column blocks (adjacent or strided), difference 29.
A=np.array([[i,i+1,i+2] for i in range(37)]); D=np.array([[i,i+13,i+26] for i in range(13)]); disjoint=~(A[:,None,:,None]==D[None,:,None,:]).any((2,3))
def evals3(v):
 m=v.reshape(6,7,39).sum(1); l=m[:,A].sum(2); r=m[:,D].sum(2); diff=np.abs(l[:,:,None]-r[:,None,:]);
 sides=((m[:,:-2]==279)&(m[:,2:]==421))|((m[:,:-2]==421)&(m[:,2:]==279)); mask=(diff==29)&disjoint[None,:,:]; spec=mask&sides[:,:,None]&(r[:,None,:]==1033)
 return np.array([sides.sum(),spec.sum(),mask.sum()])
obs3=evals3(V); c3=np.zeros(3); mu3=np.zeros(3)
for _ in range(B):
 y=V.copy()
 for i in range(6):
  ix=np.flatnonzero(X[i]!=0); y[i,ix]=rng.permutation(y[i,ix])
 t=evals3(y); c3+=t>=obs3; mu3+=t
print('adjacent endpoints279/421, also disjoint 1033 block diff29, any disjoint blocks diff29: obs',obs3,'mean',mu3/B,'exceed',c3,'/',B)
