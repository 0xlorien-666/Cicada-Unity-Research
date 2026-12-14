import zipfile,json,re,numpy as np
from sympy import prime
from itertools import product
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; ns=sorted(n for n in z.namelist() if n.endswith('section.json')); P={p['number']:p['text'] for n in ns[7:] for p in json.loads(z.read(n))['pages']}; seq=lambda t:np.array([A.index(c) for c in t if c in A],int); gp=np.array([int(prime(i+1)) for i in range(29)]); pages=[seq(P[i]) for i in range(58)]
red=np.concatenate([seq(m[1]) for p in range(54) for m in re.finditer(r'<([^>]*)>',P[p]) if len(seq(m[1]))]); par=pages[57]; h=np.r_[pages[54][9:],pages[55]]; book=np.concatenate(pages[:56]); assert (len(red),len(par),len(h))==(204,95,299)
# Primary model: forward Parable then red stream, first marker origin, index column selector.
# Alternatives: reverse each source independently, change order, complement/negation/prime/totient, two marker endpoint conventions. Fixed row-major layout.
models=[]; predictions=[]; cols=[]; rng=np.random.default_rng(3301); B=10000
# Null shuffles output within physical pages, preserving F positions. Inputs and grid fixed, including overlap of red inputs with source span.
for off,order,rp,rr,kind in product([848,851],[0,1],[0,1],[0,1],['index','negation','Atbash','GP','totient']):
 p=par[::-1] if rp else par; r=red[::-1] if rr else red; k=np.r_[p,r] if order==0 else np.r_[r,p]; m=book[off:off+8671].reshape(299,29)
 c={'index':k,'negation':-k,'Atbash':28-k,'GP':gp[k],'totient':gp[k]-1}[kind]%29
 models.append((off,order,rp,rr,kind)); predictions.append(m[np.arange(299),c]); cols.append(c)
pred=np.array(predictions); scores=(pred==h); tr=scores[:,:223].sum(1); te=scores[:,223:].sum(1); whole=tr+te
print('primary model',models[0], 'page54 body',tr[0],'/223 page55',te[0],'/76 total',whole[0]); print('primary Parable region',scores[0,:95].sum(),'/95 red region',scores[0,95:].sum(),'/204')
print('best whole',models[whole.argmax()],whole.max(),'train',tr[whole.argmax()],'test',te[whole.argmax()]); j=tr.argmax();print('train selected',models[j],tr[j], 'heldout',te[j]);
q=np.tile(h,(B,1));
for a,b in [(0,223),(223,299)]:
 ix=np.arange(a,b)[h[a:b]!=0];q[:,ix]=rng.permuted(q[:,ix],axis=1)
null1=[];null2=[];null3=[];null4=[];nt=[]
for i in range(0,B,200):
 v=pred[None,:,:]==q[i:i+200,None,:]; t=v[:,:,:223].sum(2);e=v[:,:,223:].sum(2); null1.extend((t+e).max(1)); null2.extend(e[np.arange(len(t)),t.argmax(1)]);null3.extend((t+e)[:,0]);null4.extend(e[:,0]);nt.extend((t+e).argmax(1))
for name,x,obs in [('family max',null1,whole.max()),('train-selected heldout',null2,te[j]),('fixed primary',null3,whole[0]),('fixed primary page55',null4,te[0])]:print(name,'observed',obs,'null mean',np.mean(x),'p',(1+sum(np.array(x)>=obs))/(B+1))
# Reverse direction: does Hollow point to red+Parable? Fixed geometry, fixed ordering, no search. Compare against shuffled target separately in the two components.
m=book[848:9519].reshape(299,29); target=np.r_[par,red]; v=m[np.arange(299),h]; ob=(v==target);print('reverse primary',ob.sum(),'Parable',ob[:95].sum(),'red',ob[95:].sum()); q2=np.tile(target,(B,1));q2[:,:95]=rng.permuted(q2[:,:95],axis=1);q2[:,95:]=rng.permuted(q2[:,95:],axis=1);nv=(v==q2).sum(1);print('reverse primary null mean',nv.mean(),'p',(1+sum(nv>=ob.sum()))/(B+1))
# A selector need not be single-valued; check whether target even occurs somewhere in each row. Upper bound on arbitrary per-row column choices.
possible=(m==h[:,None]).any(1);print('arbitrary selector coverage',possible.sum(),'/299; page54',possible[:223].sum(),'/223; page55',possible[223:].sum(),'/76'); print('missing rows zero-based',np.flatnonzero(~possible).tolist()); pn=np.concatenate([(m[None,:,:]==q[i:i+200,:,None]).any(2).sum(1) for i in range(0,B,200)]);print('coverage null mean',pn.mean(),'p upper',(1+sum(pn>=possible.sum()))/(B+1));print('conditional null: preserve target page inventories and F addresses; row selector alternatives 80; train selection first maximum; retrospective data, not independent confirmation')
# Clock hypothesis: interpret selectors as relative moves, not absolute positions. No freely fitted initial angle.
cp=[]; cn=[]
for model,c in zip(models,cols):
 off,order,rp,rr,kind=model; m=book[off:off+8671].reshape(299,29)
 for mode in ['continuous','reset at stream junction']:
  k=np.cumsum(c)%29
  if mode=='reset at stream junction':
   jn=95 if order==0 else 204;k[jn:]=(k[jn:]-k[jn-1])%29
  cp.append(m[np.arange(299),k]);cn.append((model,mode))
cp=np.array(cp); obs=(cp==h); t=obs[:,:223].sum(1); e=obs[:,223:].sum(1); j=t.argmax(); a=(t+e).argmax(); print('relative clock models',len(cp),'primary',t[0]+e[0], 'best',cn[a],t[a]+e[a], 'selected train',cn[j],t[j],'heldout',e[j]); mx=[];he=[]
for i in range(0,B,200):
 v=cp[None,:,:]==q[i:i+200,None,:]; tt=v[:,:,:223].sum(2);ee=v[:,:,223:].sum(2);mx.extend((tt+ee).max(1));he.extend(ee[np.arange(len(tt)),tt.argmax(1)])
print('relative clock family mean',np.mean(mx),'p',(1+sum(np.array(mx)>=t[a]+e[a]))/(B+1),'heldout mean',np.mean(he),'p',(1+sum(np.array(he)>=e[j]))/(B+1))
