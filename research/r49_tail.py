import sys,json,ast,numpy as np,math,collections
from pathlib import Path
from numpy.lib.stride_tricks import sliding_window_view
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';known=json.loads(Path(sys.argv[1]).read_text());uns=json.loads(Path(sys.argv[2]).read_text());seq=lambda s:np.array([A.index(c) for c in s if c in A],int);raw=lambda d:seq(''.join(pg['text'] for pg in d['pages']));pr=[]
for n in range(2,10000):
 if all(n%q for q in pr if q*q<=n):pr.append(n)
pr=np.array(pr);missing=pr[20:200];tail=missing[-16:];assert (pr[19],missing[0],tail[0],tail[-1],pr[200])==(71,73,1103,1223,1229);F=[0,1,2,3,5,8,13,21,34,55,89,144,233,377,610,987];fib=pr[F];print('missing source count',len(missing),'tail',tail.tolist(),'rank range185..200');print('grid fib primes',fib.tolist());
D=[]
for v in known.values():
 d=v['data'];x=raw(d)
 for tr in d['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False;k=tr['type']
  if k=='AtbashTransformer':x=28-x
  elif k=='ShiftTransformer':x=(x+tr['shift'])%29
  elif k=='VigenereTransformer':x[m]=(x[m]-np.resize(seq(tr['key']),m.sum()))%29
  elif k=='TotientPrimeTransformer':x[m]=(x[m]-pr[:m.sum()]+1)%29
 D.append(x)
L=np.ones((29,29))
for y in D[:7]:np.add.at(L,(y[:-1],y[1:]),1)
L=np.log(L/L.sum(axis=1,keepdims=True));score=lambda y:L[y[...,:-1],y[...,1:]].mean(-1)
body=raw(uns['010_mobius']['data'])[9:];x=body[184:200];G=sliding_window_view(body,16);assert len(x)==16
print('raw16 score',score(x),'solved p56/57 scores',score(D[-2]),score(D[-1]));print('direct index equalities',[int((x==k%29).sum()) for k in [tail,tail-1,tail-fib]])
for key in [tail-1,tail-fib]:
 obs=score((x-key)%29);sc=score((G-key)%29);plant=(D[-1][:16]+key)%29;assert np.array_equal((plant-key)%29,D[-1][:16]);print('key',key.tolist(),'score',obs,'within section windows >=',int((sc>=obs).sum()),'of',len(sc),'plant',float(score((plant-key)%29)))
# Exact known p56 decode control, avoid corpus copyright text output.
y=raw(known['016_an_end']['data']);m=np.ones(len(y),bool);m[56]=False;y[m]=(y[m]-pr[:m.sum()]+1)%29;assert np.array_equal(y,D[-2]);print('p56 calibrated totient exact',len(y))
# R49 12 survivors and pre-observed alignment. This is exploratory selection.
s=Path(sys.argv[3]).read_text().splitlines();rows=np.array(ast.literal_eval(next(t for t in s if t.startswith('both gate candidates ')).split('both gate candidates ',1)[1]));a=raw(uns['007_sign_post_cross']['data'])[376:383];D=(rows-a)%29;hits=(D[:,:-1]==D[:,1:]).sum(1);print('12 candidates same-shift adj counts',hits.tolist(),'max indices',np.flatnonzero(hits==hits.max()).tolist(),'unique decoded ciphertext matches actual',bool(np.array_equal(rows[hits.argmax()],x[:7])),'max shift vector',D[hits.argmax()].tolist())
