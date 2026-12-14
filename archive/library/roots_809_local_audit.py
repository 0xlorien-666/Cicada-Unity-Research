import numpy as np, zipfile,json
from pathlib import Path
from scipy.fft import rfft,irfft
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; ds={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}; seq=lambda t: np.array([A.index(c) for c in t if c in A]); pages=[seq(p['text']) for p in ds[9]['pages']]; R=np.concatenate(pages); N=len(R); pos=np.arange(N); page=np.repeat(np.arange(8,15),list(map(len,pages))); rng=np.random.default_rng(809091); k=809; dest=(k*(pos-1)+1)%N; b=(1-k)%N; inv=pow(k,-1,N); origins=np.arange(N)*pow(1-k,-1,N)%N
def scores(x):
 y=(x[:,None,:]==np.arange(1,29)[None,:,None]).astype(np.float32); a=rfft(y[:,:,pos*inv%N],axis=-1); f=rfft(y,axis=-1); v=np.rint(irfft(a.conj()*f,n=N,axis=-1)).astype(np.int16); return v-y[:,:,origins].astype(np.int16)
S=scores(R[None])[0]; assert S[:,b].sum()==89
sp=[np.arange(1,29)%2==0,np.arange(1,29)<=14]; masks=np.array([a for m in sp for a in [m,~m]])
def split_metrics(s):
 a=np.einsum('gr,brn->bgn',masks.astype(np.int16),s); best=a.argmax(-1); test=np.take_along_axis(a[:,[1,0,3,2],:],best[:,:,None],axis=-1)[:,:,0]; ranks=(a>=a[:,:,b,None]).sum(-1); return a[:,:,b],best,test,ranks
obs,bi,te,ra=split_metrics(S[None]);print('split train fixed origin count, training winning origin, test count at winner, fixed origin rank');print(obs[0],origins[bi[0]],te[0],ra[0]);print('match by rune index:',list(enumerate(S[:,b],1)))
groups=[np.flatnonzero((page==p)&(R!=0)) for p in range(8,15)]; B=1000; alltest=[]; allfixed=[]; matrix=np.zeros((7,7),int); good=(R==R[dest])&(R!=0)&(pos!=dest); np.add.at(matrix,(page[good]-8,page[dest[good]]-8),1); print('observed directed page matrix',matrix.tolist()); combos=(page-8)*7+page[dest]-8; edge=pos!=dest
mats=[];runes=[]
for _ in range(B//10):
 x=np.tile(R,(10,1))
 for ids in groups:x[:,ids]=rng.permuted(x[:,ids],axis=1)
 s=scores(x); aa,bb,cc,dd=split_metrics(s);alltest.append(cc);allfixed.append(aa);runes.append(s[:,:,b]);eq=(x==x[:,dest])&(x!=0)&edge
 mats.extend([np.bincount(combos[q],minlength=49).reshape(7,7) for q in eq])
alltest=np.concatenate(alltest);allfixed=np.concatenate(allfixed);runes=np.concatenate(runes);mats=np.array(mats);print('selected-origin holdout null tails', (alltest>=te).sum(0), 'mean',alltest.mean(0));print('fixed origin splits null tails',(allfixed>=obs).sum(0),'means',allfixed.mean(0));print('per-rune expected',runes.mean(0).round(2).tolist());print('page matrix expected',mats.mean(0).round(2).tolist());
for p in range(8,15):
 x=R.copy();x[page==p]=0;s=scores(x[None])[0].sum(0);print('omit page',p,'count',s[b],'rank',sum(s>=s[b]),'winner',origins[s.argmax()])
print('heading candidate palindromes')
for j,d in sorted(ds.items()):
 x=seq(d['pages'][0]['text']); print(j,x[:12].tolist(),[i for i in range(1,11) if x[i-1]==x[i+1]])
print('Roots palindrome origin scores',[(i,int(S[:,(1-k)*i%N].sum())) for i in range(1,11) if R[i-1]==R[i+1]])
print('first twelve origin scores',[(i,int(S[:,(1-k)*i%N].sum())) for i in range(12)])
