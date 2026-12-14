import zipfile,json,numpy as np
from pathlib import Path
from scipy.stats import fisher_exact
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:np.array([a.index(c) for c in p['text'] if c in a],int) for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
q=np.array([i for i in range(1,56) if len(P[i-1])>=11 and len(P[i])>=11]);L=np.stack([P[i-1][-11:] for i in q]);R=np.stack([P[i][:11] for i in q]);odd=q%2==1
D=(R-L)%29;hit=D==15
print('runes',sum(map(len,P.values())),'seams',len(q),'odd/even',odd.sum(),(~odd).sum())
print('hits by offset 1..11 odd',hit[odd].sum(0),'even',hit[~odd].sum(0))
print('odd hit pages',q[odd & hit.any(1)], 'even hit pages',q[~odd & hit.any(1)])
for h in [q<27,q>=27]:
 print('half odd/even',[(int(hit[h&v].sum()),int((h&v).sum()*11)) for v in [odd,~odd]])
# Randomly reassign the intact tails to starts of the same page parity, retaining positional distributions and each tail's internal order.
rng=np.random.default_rng(421);B=30000
obs=hit[odd].sum()-hit[~odd].sum()*odd.sum()/(~odd).sum();null=np.zeros(B);no=np.zeros(B);mx=np.zeros(B)
for g,sgn in [(odd,1),(~odd,-odd.sum()/(~odd).sum())]:
 l=L[g];r=R[g];n=len(l);perm=np.argsort(rng.random((B,n)),axis=1);hits=((r[None]-l[perm])%29==15).sum((1,2));null+=sgn*hits
 if sgn==1:no=hits
print('tail reassignment p odd hits',(1+sum(no>=hit[odd].sum()))/(B+1),'contrast',(1+sum(null>=obs))/(B+1),'null odd mean',no.mean(),'null contrast mean',null.mean())
# alternative tail orientations, fixed plus15. Training choose largest odd-even contrast; test held-out.
A=np.stack([np.roll(L[:,::(-1 if rev else 1)],s,axis=1) for rev in [False,True] for s in range(11)])
H=((R[None]-A)%29==15)
print('22 orientation counts odd',H[:,odd].sum((1,2)),'even',H[:,~odd].sum((1,2)))
for h in [q<27,q>=27]:
 def score(m):return H[:,m&odd].mean((1,2))-H[:,m&~odd].mean((1,2))
 best=np.argmax(score(h));print('train half',q[h][0],q[h][-1],'best (reverse,shift)',divmod(int(best),11),'test counts odd/even',H[best,~h&odd].sum(),H[best,~h&~odd].sum(),'test contrast',score(~h)[best],'fixed contrast',score(~h)[0])
# independently defined section seams (not including empty page 50)
sec=np.isin(q,[3,8,15,23,27,33,40,54]);
for g in [sec,~sec]:
 print('section boundary' if g is sec else 'within section',[(int(hit[g&v].sum()),int((g&v).sum()*11)) for v in [odd,~odd]])
# inspect if exact lag11 is more distinctive than nearby lags with matched 11-rune head window where feasible, only cross-page pairs
for k in range(6,17):
 count=[]
 for parity in [0,1]:
  vals=np.concatenate([(P[i][:k]-P[i-1][-k:])%29 for i in q if i%2==parity]);count.append((int(sum(vals==15)),len(vals)))
 print('lag',k,'even,odd',count)
# Same permutation of intact 16-rune tails across each lag; max standardized odd-even contrast across lags 6..16.
ks=np.arange(6,17);vals=np.zeros((B,len(ks)));actual=np.zeros(len(ks))
for g,sgn in [(odd,1),(~odd,-1)]:
 n=g.sum();l=np.stack([P[i-1][-16:] for i in q[g]]);r=np.stack([P[i][:16] for i in q[g]]);perm=np.argsort(rng.random((B,n)),axis=1)
 for j,k in enumerate(ks):
  vals[:,j]+=sgn*((r[None,:,:k]-l[perm,-k:])%29==15).mean((1,2));actual[j]+=sgn*((r[:,:k]-l[:,-k:])%29==15).mean()
zobs=(actual-vals.mean(0))/vals.std(0);zn=(vals-vals.mean(0))/vals.std(0)
print('lag scan z scores',np.round(zobs,2),'lag11 familywise p',(1+sum(zn.max(1)>=zobs[5]))/(B+1))
