import numpy as np, json, zipfile
from pathlib import Path
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json')))); h=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]); assert len(h)==308
G=np.array(list(primerange(2,110)))%29
# data pairs of equally sized rows, or radial half frames. Open edges only, no wrap.
a=np.arange(308).reshape(14,22)[3:7,3:-3]; b=a+88
u,v=h[a],h[b]; anchors=v==14*u%29
print('interior exact forward x14',anchors.sum())
# vectorized candidate construction: preserve local row lengths, no per-row fitting.
# D is either stored directly or an ordinary first difference along its own row.
def reps(x):return [x,G[x],(G[x]-1)%29]
def evaluate(u,v,allow_cross=True):
    # accepts batch x rows x cols
    labels=[]; scores=[]
    for swap in (0,1):
      x,y=(u,v) if not swap else (v,u)
      for rev in (0,1):
       yy=y[...,::-1] if rev else y
       for ai,aa in enumerate(reps(x)):
        for di,dd in enumerate(reps(yy)):
         for diff in (0,1):
          # raw average (or raw sum), difference channel, both on shared edge indices.
          d=dd[...,1:]-dd[...,:-1] if diff else dd[...,:-1]
          for scale in (1,2):
           for sign in (1,-1):
            err=(scale*(aa[...,1:-1]-aa[...,:-2])-sign*(d[...,1:]+d[...,:-1]))%29
            scores.append((err==0).sum(-1));labels.append((swap,rev,ai,di,diff,scale,sign))
    return np.stack(scores,axis=1),labels

def test(name,u,v,train,anchor=None,B=10000,seed=412):
 rng=np.random.default_rng(seed); train=np.array(train);test=np.setdiff1d(np.arange(len(u)),train)
 s,l=evaluate(u[None],v[None]); s=s[0]; win=s[:,train].sum(1).argmax(); overall=s.sum(1).argmax(); obs=s[win,test].sum(); omax=s[overall].sum()
 print(name,'rows',u.shape,'models',len(l),'best all',l[overall],omax,'per row',s[overall].tolist(),'selected',l[win],'training',s[win,train].sum(),'heldout',obs,'per row',s[win].tolist())
 # fixed simplest compatibility row score
 print('fixed index/raw difference',s[l.index((0,0,0,0,0,2,1))].tolist(),'fixed GP/raw difference',s[l.index((0,0,1,0,0,2,1))].tolist())
 tails=np.zeros(3,int); means=np.zeros(3)
 for _ in range(B//100):
  V=np.tile(v,(100,1,1));
  for i in range(len(v)):
   mask=np.ones(v.shape[1],bool) if anchor is None else ~anchor[i]
   V[:,i,mask]=rng.permuted(V[:,i,mask],axis=1)
  ss,_=evaluate(np.broadcast_to(u,V.shape),V); k=ss[:,:,train].sum(2).argmax(1); vals=np.stack([ss.sum(2).max(1),ss[np.arange(100),k][:,test].sum(1),ss[:,win][:,test].sum(1)],axis=1); tails+=(vals>=np.array([omax,obs,obs])).sum(0);means+=vals.sum(0)
 print('null tails full search / trained heldout / fixed selected',tails.tolist(),'of',B,'means',means/B)
 return l[win]
# Training on alternating rows. Preserve all known raw multiplicative anchors in null.
test('interior',u,v,[0,2],anchors)
# Five disjoint full mirror frames; radial sequences from near center out, 24 positions per side.
c=np.array([61,111,161,211,261]); k=np.arange(1,25); L=c[:,None]-k; R=c[:,None]+k
# direct raw rune observations in mirrored halves
test('mirror raw',h[L],h[R],[0,1],seed=413)
# established chronological differential version, reps only interpreted here as residue transforms, not verified plaintext GP.
d=np.r_[0,np.diff(h)%29]
test('mirror differential',d[L],d[R],[0,1],seed=414)
# Mirror key cancellation gives D=GP(plain_right)-GP(plain_left), if the reported model is right.
# Try A from either raw side, or its differential, as a separate candidate observation of average or sum.
# Compare reconstructed endpoints against actual GP residue support; joint permutation preserves right raw/d association.
S=np.unique(G); inv2=15

def endpoint_test(hl,hr,dl,dr):
    D=(dr-dl-12)%29; out=[]; labels=[]
    for i,x in enumerate((hl,hr,dl,dr)):
     for j,a in enumerate(reps(x)):
      for s in (1,15):
       u=(s*a-inv2*D)%29;v=(s*a+inv2*D)%29
       out.append((np.isin(u,S)&np.isin(v,S)).sum(-1));labels.append((i,j,s))
    return np.stack(out,axis=1),labels
hl,hr,dl,dr=h[L],h[R],d[L],d[R]
s,lab=endpoint_test(hl[None],hr[None],dl[None],dr[None]);s=s[0]; w=s[:,:2].sum(1).argmax();o=s[:,2:].sum(1);obs=o[w];omax=s.sum(1).max();print('mirror +12 cancellation endpoint support models',len(lab),'selected',lab[w],'train',s[w,:2].sum(),'heldout',obs,'of',72,'best all',omax,'of',120)
rng=np.random.default_rng(415);tails=np.zeros(2,int);means=np.zeros(2)
for _ in range(100):
 ix=np.argsort(rng.random((100,5,24)),axis=2); hr0=np.take_along_axis(np.broadcast_to(hr,ix.shape),ix,axis=2);dr0=np.take_along_axis(np.broadcast_to(dr,ix.shape),ix,axis=2)
 ss,_=endpoint_test(np.broadcast_to(hl,ix.shape),hr0,np.broadcast_to(dl,ix.shape),dr0);ww=ss[:,:,:2].sum(2).argmax(1); vals=np.stack([ss.sum(2).max(1),ss[np.arange(100),ww,2:].sum(1)],axis=1);tails+=(vals>=np.array([omax,obs])).sum(0);means+=vals.sum(0)
print('endpoint null full/heldout',tails.tolist(),'of 10000','means',means/10000)
# Additional conditional test: fix the observed +12-cancelled differences, shuffle the candidate average channel as a whole within frames.
D=(dr-dl-12)%29; AA=np.stack([s0*a%29 for x in (hl,hr,dl,dr) for a in reps(x) for s0 in (1,15)])
rng=np.random.default_rng(416);tails=np.zeros(2,int);means=np.zeros(2)
for _ in range(100):
 ix=np.argsort(rng.random((100,5,24)),axis=-1)
 ap=np.take_along_axis(np.broadcast_to(AA,(100,*AA.shape)),ix[:,None,:,:],axis=-1)
 ss=(np.isin((ap-15*D)%29,S)&np.isin((ap+15*D)%29,S)).sum(-1)
 ww=ss[:,:,:2].sum(2).argmax(1);vals=np.stack([ss.sum(2).max(1),ss[np.arange(100),ww,2:].sum(1)],axis=1);tails+=(vals>=np.array([omax,obs])).sum(0);means+=vals.sum(0)
print('endpoint conditional D-fixed null full/heldout',tails.tolist(),'of 10000','means',means/10000)
