import zipfile,json,re,numpy as np
from pathlib import Path
from scipy.stats import fisher_exact
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages']}
W={p:[np.array([a.index(c) for c in w if c in a],int) for w in re.split(r'[-.<>0-9]+',t)] for p,t in P.items() if p<56}
W={p:[w for w in ws if len(w)] for p,ws in W.items()}
rng=np.random.default_rng(4213301);B=20000
# Fixed endpoint test: same interior echo event for both endpoints. No endpoint participates.
# strata: half, parity of whole word, whether internal echo, whether endpoint is odd.
T=np.zeros((2,2,2,2,2),int); U=np.zeros((B,2,2,2,2,2),int)
# second test: predict interior echo from parity of whole vs deleting first/last, length>=8
V=np.zeros((2,3,2,2),int); R=np.zeros((B,2,3,2,2),int)
# word level 1 if any echo. reverse null for endpoint asymmetry.
S=np.zeros((B,2,3,2,2),int)
# compare same interior echo in even and odd full words; no length confounding via strata length+half
strata={}; observed=[]
def tab(w):
 b=w.sum()%2; e=int(np.any(w[1:-6]==w[6:-1])); t=np.zeros((2,2,2,2),int);v=np.zeros((3,2,2),int)
 for j,x in enumerate([w[0],w[-1]]):t[j,b,e,x%2]+=1
 for j,q in enumerate([b,(b-w[0])%2,(b-w[-1])%2]):v[j,q,e]+=1
 return t,v
for p,ws in W.items():
 for w in ws:
  if len(w)<8:continue
  h=int(p>=27); t,v=tab(w);T[h]+=t;V[h]+=v
  ar=[tab(np.roll(w,k)) for k in range(len(w))]; ix=rng.integers(len(w),size=B)
  U[:,h]+=np.array([r[0] for r in ar])[ix];R[:,h]+=np.array([r[1] for r in ar])[ix]
  vr=v[[0,2,1]]; s=rng.integers(2,size=B).astype(bool);S[:,h]+=np.where(s[:,None,None,None],vr,v)
  observed.append((p,len(w),int(w.sum()%2),int(v[0,:,1].sum())))
print('eligible words',V[:,0].sum(),'interior echo words',V[:,0,:,1].sum())
print('half x predictor(full,omit first,omit last) x parity x (no echo,echo)\n',V)
print('pooled\n',V.sum(0))
# symmetric train test likelihood; use vectorized over simulation batch
# predictor axes final 3,2,2; half axis -4

def cv(A):
 tr=A;te=np.flip(A,axis=-4);prob=(tr+0.5)/(tr.sum(-1,keepdims=True)+1);return (te*np.log(prob)).sum(axis=(-4,-2,-1))
score=cv(V);null=cv(R);rev=cv(S)
print('heldout LL full,omit first,omit last',score)
print('full-vs-omit-first gain',score[0]-score[1],'rotation p',(1+sum(null[:,0]-null[:,1]>=score[0]-score[1]))/(B+1))
print('full-vs-omit-last gain',score[0]-score[2],'rotation p',(1+sum(null[:,0]-null[:,2]>=score[0]-score[2]))/(B+1))
obs=score[1]-score[2];print('endpoint asymmetry omit-first minus omit-last',obs,'two-sided reversal p',(1+sum(abs(rev[:,1]-rev[:,2])>=abs(obs)-1e-9))/(B+1))
print('whole parity effect interior echo only, rates',V.sum(0)[0,:,1]/V.sum(0)[0].sum(1));print('fisher descriptive only',fisher_exact(V.sum(0)[0]))
# Whole parity condition fixed. Are endpoint parity distributions of echo words different? compare endpoint odd frequency echo/non-echo stratified by whole parity.
print('endpoint (first,last), whole parity, echo flag, endpoint parity counts\n',T.sum(0))
# length stratification: train exact length buckets and evaluate additive whole parity improvement, avoid fitting on same halves.
rows=np.array(observed); lengths=np.unique(rows[:,1]); print('length counts and interior echoes by parity:')
for n in lengths:
 r=rows[rows[:,1]==n];q=np.zeros((2,2),int);np.add.at(q,(r[:,2],r[:,3]),1);print(n,q.tolist())
# parity effect using rotation, test contrast in word-level echo rates
q=V.sum(0)[0];obs=q[0,1]/q[0].sum()-q[1,1]/q[1].sum();q=R.sum(1)[:,0];d=q[:,0,1]/q[:,0].sum(1)-q[:,1,1]/q[:,1].sum(1)
print('interior echo parity contrast',obs,'rotation p',(1+sum(d>=obs))/(B+1))
# Predefined endpoint diagnostic independent of original five-echo effect: can a terminal bit be predicted by preceding word parity? all words >=2; compare first by reversal, stratify length and halves.
C=np.zeros((2,2,2,2),int);Q=np.zeros((B,2,2,2,2),int)
for p,ws in W.items():
 for w in ws:
  if len(w)<2:continue
  h=int(p>=27);b=int(w.sum()%2);v=np.zeros((2,2,2),int)
  for j,x in enumerate([w[0],w[-1]]):v[j,(b-x)%2,x%2]+=1
  C[h]+=v;s=rng.integers(2,size=B).astype(bool);Q[:,h]+=np.where(s[:,None,None,None],v[::-1],v)
print('all words>=2 endpoint parity given remainder parity',C.sum(0));c=cv(C);q=cv(Q);obs=c[1]-c[0];print('heldout LL first,last',c,'difference last-first',obs,'reversal p',(1+sum(abs(q[:,1]-q[:,0])>=abs(obs)-1e-9))/(B+1))
