from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from scipy.stats import binomtest
rng=np.random.default_rng(20261209)
P={p['number']:r for i in range(7,16) for p,t,r in page_arrays(i)}
T={p['number']:t for i in range(7,16) for p,t,r in page_arrays(i)}
# same raw section convention (9 archive sections, not report's 17)
D=[np.diff(raw(i))%29 for i in range(7,16)]
for name,arr in [('unsolved',D),('solved',[np.diff(raw(i))%29 for i in solved])]:
 x=np.concatenate(arr); print(name,'adjacent equal',np.sum(x==0),'of',len(x),'uniform expectation',len(x)/29,'p',binomtest(int(np.sum(x==0)),len(x),1/29).pvalue)
# report's fixed page 32 layout
x=gp[P[32]].reshape(11,11); print('page32 count',x.size,'first row',x[0].tolist(),'first col',x[:,0].tolist(),'sums',x[0].sum(),x[:,0].sum(),'last',x[-1].sum(),x[:,-1].sum())
# GP residue distribution of independently solved texts, smoothed
freq=np.bincount(np.concatenate([gp[decode(i)]%29 for i in solved]),minlength=29).astype(float);freq[np.unique(gp%29)]+=1;freq/=freq.sum(); pr=np.array([np.dot(freq,np.roll(freq,k)) for k in range(29)]);log=np.log(29*pr)
# U15 fixed frame and shift, compare differential and ordinary ciphertext, all eligible cycles and halves
c=raw(10); print('U15 n',len(c)); dd=np.r_[0,np.diff(c)%29]; idx=np.arange(29,len(c)); idx=idx[(idx%80>=8)&(idx%80<36)]
for label,ix in [('all',idx),('cycles4-23',idx[idx//80>=4]),('early',idx[(idx//80>=4)&(idx//80<14)]),('late',idx[idx//80>=14])]:
 vals=(dd[ix]-dd[ix-28]-24)%29; direct=(c[ix]-c[ix-28]-24)%29; obs=log[vals].sum(); null=np.array([log[(dd[ix]-rng.permutation(dd[ix-28])-24)%29].sum() for _ in range(4999)])
 print('delay',label,len(ix),'diff LLR',obs,'direct LLR',log[direct].sum(),'null mean sd',null.mean(),null.std(),'p',(1+sum(null>=obs))/5000)
# Page end forbidden residues: use within-page diffs and fixed 10 final-page list
forbidden=np.setdiff1d(np.arange(29),gp%29); print('forbidden',forbidden.tolist()); finals={2,7,14,22,26,32,39,49,53,55}
for name,ds in [('ordinary',[np.diff(p)%29 for i,p in P.items() if i not in finals and len(p)>12]),('final',[np.diff(p)%29 for i,p in P.items() if i in finals and len(p)>12])]:
 for label,w in [('last1',1),('last11',11)]:
  e=np.concatenate([x[-w:] for x in ds]); body=np.concatenate([x[:-11] for x in ds]); obs=np.isin(e,forbidden).sum(); vals=np.array([sum(np.isin(x[rng.choice(len(x),w,replace=False)],forbidden).sum() for x in ds) for _ in range(1999)]); print('pageend',name,label,'forbidden',obs,len(e),'body',np.isin(body,forbidden).mean(),'null',vals.mean(),'p',(1+sum(vals<=obs))/2000)
# fixed frame mask from reported U15 to compare 256 byte table candidate streams as keys, no language model.
alpha='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'; rows=[]
for k in [49,50,51]:
 rows += [l.split() for l in T[k].splitlines() if re.fullmatch(r'(?:[0-4][0-9A-Za-z]\s+){7}[0-4][0-9A-Za-z]\s*',l)]
b=np.array([60*int(s[0])+alpha.index(s[1]) for row in rows for s in row]);print('bytes',len(b))
# hypotheses: key = byte / high / low digit mod29, orientation and phase fixed by first half, test second half; compare to permuted table.
pos=np.arange(1,len(c)); n=len(pos)//2; ii=(np.arange(256)[:,None]+pos)%256
mask=np.isin(np.arange(29),forbidden).astype(np.uint8)
def score(b):
 keys=[]
 for m in (b.reshape(32,8),b.reshape(16,16)):
  for x in (m.ravel(),m.T.ravel()):
   for y in (x,x[::-1]):
    keys.extend([y,y//60,y%60])
 keys=np.unique(np.array(keys)%29,axis=0); best=(1e9,None,None,None)
 for j,k in enumerate(keys):
  for s in [-1,1]:
   cand=mask[(dd[pos][None,:]+s*k[ii])%29];tr=cand[:,:n].sum(1);i=tr.argmin();v=int(tr[i]);
   if v<best[0]:best=(v,int(cand[i,n:].sum()),j,(s,int(i)))
 return best
obs=score(b); print('grid differential train/test forbidden',obs,'n',n,len(pos)-n,'expected',len(pos[n:])*5/29,flush=True)
# fixed 39 full-search permutations, use independent holdout
null=[score(rng.permutation(b))[1] for _ in range(39)];print('grid controls',sum(x<=obs[1] for x in null),len(null),'mean',np.mean(null),flush=True)
