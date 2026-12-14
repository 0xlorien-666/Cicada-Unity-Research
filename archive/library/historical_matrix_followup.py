from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from functools import reduce
M=ps[20:200].reshape(18,10); A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]]); B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
print('rows',M.sum(1)); print('cols',M.sum(0));print('row differences',np.diff(M.sum(1)));print('column differences',np.diff(M.sum(0)));print('row mirror sum',M.sum(1)[:9]+M.sum(1)[::-1][:9]);print('row mirror difference',M.sum(1)[::-1][:9]-M.sum(1)[:9]); print('column mirror sum',M.sum(0)[:5]+M.sum(0)[::-1][:5]); print('column mirror difference',M.sum(0)[::-1][:5]-M.sum(0)[:5]); print('half sums',M[:9].sum(),M[9:].sum(),M[:,:5].sum(),M[:,5:].sum());print('alt sums',M[::2].sum()-M[1::2].sum(),M[:,::2].sum()-M[:,1::2].sum());print('column XOR',np.bitwise_xor.reduce(M,axis=0));print('row XOR',np.bitwise_xor.reduce(M,axis=1)); print('column alt',M[::2].sum(0)-M[1::2].sum(0)); print('row alt',M[:,::2].sum(1)-M[:,1::2].sum(1));print('quadrants',[[M[i:i+9,j:j+5].sum() for j in [0,5]] for i in [0,9]]);print('mirror fold', (M+M[::-1,::-1])[:9].sum(0));print('mirror diff', (M[::-1,::-1]-M)[:9].sum(0));print('adjacent columns sums', M.reshape(18,5,2).sum((0,2))); print('adjacent rows sums',M.reshape(9,2,10).sum((1,2)))
# Historical full prime column, 29-row offset between pause locations; compare rows of 29 primes, which make 16 rows.
print('full prime table col4',ps[3:464:10].sum());print('pause differences',3301-1033,sp.factorint(3301-1033));print('pause prime index diff',464-174); print('sum before gap',ps[:20].sum(),'after gap',ps[200:464].sum());print('sum after vs before missing',ps[200:464].sum()-ps[20:200].sum());print('row18',ps[170:180],ps[170:180].sum());print('row47',ps[460:464],ps[460:464].sum());print('29-wide mask colcounts',((np.arange(464)>=20)&(np.arange(464)<200)).reshape(16,29).sum(0));
print('magic row sums',A.sum(1),B.sum(1),'mirror symmetric',np.array_equal(A,A[::-1,::-1]),np.array_equal(B,B[::-1,::-1])); print('magic delta rows',(B-A).sum(1),'delta total',(B-A).sum());print('wisdom size',3368,'oct',oct(3368),'mod29',3368%29,'totient',sp.totient(3368));
# systematic comparison: mirrored folds, adjacent row/column pairing, with values in original and totient form. Count matches among predetermined targets and compare windows of same size.
T={279,308,421,1031,1033,1229,1259,2262,3301,376,316,340,217}
def stats(X):
 r=X.sum(1);c=X.sum(0); out={}
 for name,x in [('rows',r),('cols',c),('row pair +',r[:9]+r[::-1][:9]),('row pair -',r[::-1][:9]-r[:9]),('col pair +',c[:5]+c[::-1][:5]),('col pair -',c[::-1][:5]-c[:5]),('row adjacent -',np.diff(r)),('col adjacent -',np.diff(c)),('row XOR',np.bitwise_xor.reduce(X,axis=1)),('col XOR',np.bitwise_xor.reduce(X,axis=0)),('row alternation',X[:,::2].sum(1)-X[:,1::2].sum(1)),('col alternation',X[::2].sum(0)-X[1::2].sum(0))]:
  for j,v in enumerate(x):
   if abs(v) in T:out[(name,j+1)]=int(v)
 return out
print('observed targets',stats(M)); allwindows=[stats(ps[k*10:k*10+180].reshape(18,10)) for k in range(29)];print('all 29 window hit counts',list(map(len,allwindows))); print('windows >= observed',sum(len(x)>=len(allwindows[2]) for x in allwindows));print('totient hits',stats(M-1));
# Direct mathematical tests of rank and congruences, not fitted to LP.
print('mod29 sums rows',M.sum(1)%29,'cols',M.sum(0)%29);print('col4 sum for 29 windows /29 if exact',[(k+1,int(ps[k*10:k*10+180].reshape(18,10)[:,3].sum()//29)) for k in range(29) if ps[k*10:k*10+180].reshape(18,10)[:,3].sum()%29==0]);
print('wisdom headings checksum',gp[seq('ᚹᛁᛋᛞᚩᛗ')].sum(),gp[seq('ᛋᚩᛗᛖᚹᛁᛋᛞᚩᛗ')].sum());print('folly checksum',gp[seq('ᚠᚩᛚᛚᚣ')].sum());
# Size-derived arithmetic for palindrome files and equality, check simple block sizes.
for x in [118818811,1183811,3368,4010732,3992970]:print('size',x,'mod29',x%29,'mod273',x%273,'mod421',x%421,'mod464',x%464,'mod1033',x%1033,'mod3301',x%3301)
