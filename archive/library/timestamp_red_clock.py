from pathlib import Path
import numpy as np,re,datetime
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
L=np.ones((29,29))
for s in range(7):
 x=decode(s);np.add.at(L,(x[:-1],x[1:]),1)
L=np.log(L/L.sum(1,keepdims=True))
pages={p['number']:p['text'] for s in range(7,18) for p in D[s]['pages']}
red=lambda p:np.concatenate([seq(x) for x in re.findall(r'<([^>]*)>',pages[p])]);R=np.r_[red(53),red(54)];H=np.r_[seq(pages[54])[9:],seq(pages[55])];assert len(R)==60 and len(H)==299
T=1325734783; ds=[];n=T
while n:n,r=divmod(n,60);ds.append(r)
ds=ds[::-1];print('base60',ds,'sum',sum(ds));print('0-based selected rune indices',R[ds].tolist(),'GP',gp[R[ds]].tolist());print('1-based selected rune indices',R[np.array(ds)-1].tolist(),'GP',gp[R[np.array(ds)-1]].tolist())
# Freeze the timestamp phase. Compare with all 60 phases, using simple forward shift by rune index or prime/totient, both signs. No parameter chosen from p55.
i=np.arange(len(H));fs=np.array([np.arange(29),gp%29,(gp-1)%29]);sh=np.arange(60);keys=fs[:,R[(i[None,:]+sh[:,None])%60]];y=(H+np.array([-1,1])[:,None,None,None]*keys[None,:,:,:])%29
def score(v):return L[v[...,:-1],v[...,1:]].mean(-1)
a=score(y[...,:223]);b=score(y[...,223:]);phase=T%60; ix=np.unravel_index(a[:,:,phase].argmax(),(2,3));print('timestamp phase',phase,'selected model (sign, kind)',ix,'train',a[ix+(phase,)],'holdout',b[ix+(phase,)]);print('fixed model phase ranks train/test',int((a[ix]>a[ix+(phase,)]).sum()+1),int((b[ix]>b[ix+(phase,)]).sum()+1),'of 60');print('raw train/test',score(H[:223]),score(H[223:]));jj=a.reshape(6,60).argmax(0);held=b.reshape(6,60)[jj,sh];print('phase controls >= timestamp heldout',int(sum(held>=held[phase])),'of 60')
