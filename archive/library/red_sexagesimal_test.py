from pathlib import Path
import numpy as np,re
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
L=np.ones((29,29));lex=set()
for s in range(7):
 x=decode(s);np.add.at(L,(x[:-1],x[1:]),1)
 pos=0
 for w in re.split(r'[-.<>\s]+',text(s)):
  n=len(seq(w));q=x[pos:pos+n];pos+=n
  if len(q)>=3:lex.add(tuple(q))
L=np.log(L/L.sum(1,keepdims=True))
def score(x):return L[x[...,:-1],x[...,1:]].mean(-1)
pages={p['number']:p['text'] for s in range(7,18) for p in D[s]['pages']}
red=lambda p:np.concatenate([seq(x) for x in re.findall(r'<([^>]*)>',pages[p])]);R=np.r_[red(53),red(54)];H=np.r_[seq(pages[54])[9:],seq(pages[55])]; assert len(R)==60 and len(H)==299
print('red block lengths',len(red(53)),len(red(54)),'key GP sum',gp[R].sum(),'key index sum',R.sum())
print('GP residues mod60',len(set(gp%60)),'distinct; unit residues',sorted(set(int(p%60) for p in gp if np.gcd(p,60)==1)));print('red counts by position residues',np.bincount(R,minlength=29).tolist())
# Models: use ordinary 60 cycle or hypothetical interleaving of 40 and 20 marks. No fitted phase. Fixed 0 origin and reverse. Test three key representations and both signs.
i=np.arange(299);base=np.arange(60);weave=np.column_stack([np.arange(0,40,2),np.arange(1,40,2),np.arange(40,60)]).ravel(); orders=[base,base[::-1],weave,weave[::-1]];names=[(o,k,s) for o in range(4) for k in range(3) for s in [-1,1]]
idx=np.array([orders[o][i%60] for o,k,s in names]); kind=np.array([k for o,k,s in names]); signs=np.array([s for o,k,s in names]); F=np.array([np.arange(29),gp%29,(gp-1)%29]);
def candidates(r):return (H+signs[:,None]*F[kind[:,None],r[...,idx]])%29
# numpy broadcast for null in loop via batch
Y=candidates(R);tr=score(Y[:,:223]);te=score(Y[:,223:]);best=tr.argmax();print('raw train/test',score(H[:223]),score(H[223:]));print('selected',names[best],tr[best],te[best],'best heldout retrospectively',names[te.argmax()],te.max());print('fixed straight index subtraction',tr[0],te[0]);
rng=np.random.default_rng(3301);B=10000;g=0;g2=0;v=[]
for _ in range(B//100):
 r=np.concatenate([R[:51][np.argsort(rng.random((100,51)),axis=1)],R[51:][np.argsort(rng.random((100,9)),axis=1)]],axis=1);y=candidates(r);t=score(y[...,:223]);e=score(y[...,223:]);j=t.argmax(1);v.extend(e[np.arange(100),j]);g+=sum(e[np.arange(100),j]>=te[best]);g2+=sum(e.max(1)>=te.max())
print('heldout random tail', (g+1)/(B+1),'expected score',np.mean(v),'family retrospective tail',(g2+1)/(B+1)); print('models',len(names))
# check actual word boundaries on selected reconstruction, exclude heading
for p,y in [(54,Y[best,:223]),(55,Y[best,223:])]:
 t=re.sub(r'<[^>]*>','',pages[p]);sp=[];pos=0
 for w in re.split(r'[-.<>\s]+',t):
  n=len(seq(w));q=y[pos:pos+n];pos+=n
  if n>=3 and tuple(q) in lex:sp.append((pos-n+1,n,q.tolist()))
 print('dictionary hits',p,sp)

blocks=[seq(m) for p in range(56) for m in re.findall(r"<([^>]*)>",pages[p])]; v=[int(gp[b].sum()%60) for b in blocks];print("red block GP modulo60",v,"unique",len(set(v)),"unit",sum(np.gcd(v,60)==1));print("60 red register occupies all 16 unit classes?",sorted(set(int(p%60) for p in gp[R] if np.gcd(p,60)==1)))
# compare full unit coverage to random contiguous passages of same length on each source page
u=sorted(set(int(p%60) for p in gp if np.gcd(p,60)==1));p53=seq(pages[53]);p54=seq(pages[54]);q=np.c_[p53[rng.integers(0,len(p53)-50,B)[:,None]+np.arange(51)],p54[rng.integers(0,len(p54)-8,B)[:,None]+np.arange(9)]];z=gp[q]%60;cnt=sum((z==a).any(1) for a in u);print('unit coverage null mean',cnt.mean(),'full coverage fraction',np.mean(cnt==16))
