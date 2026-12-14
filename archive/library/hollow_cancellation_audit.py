from pathlib import Path
import numpy as np, pandas as pd, zipfile, textblob
from collections import Counter
from scipy.stats import fisher_exact, binom
from sympy import primerange
R=Path(__file__).parent
# Use the archived complete rune transcription; punctuation verified against 015_hollow/section.json.
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0])
ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1];u,v=r[ids].reshape(2,64); hit=v==27*u%29; q=(v+2*u)%29;print('orientation: A later, B earlier; forward physical direction is multiplier 14, not 27')
print('hit source (one based earlier)',sorted((ids[64:][hit]+1).tolist()));print('residual histogram',np.bincount(q,minlength=29).tolist())
logmap=np.zeros(29,int);cycle=[pow(27,i,29) for i in range(28)];logmap[cycle]=np.arange(28);d=(logmap[v]-logmap[u])%28
print('discrete log displacement',np.bincount(d,minlength=28).tolist());print('parity table on nonmatches',np.bincount(d[~hit]%2,minlength=2).tolist());print('nonmatches log shifts mod4',np.bincount(d[~hit]%4,minlength=4).tolist())
# Full lag scan with fixed direction, not scanning multipliers or choosing a core window.
lags=range(1,245)
counts=[]
for lag in lags:
 x,y=r[:-lag],r[lag:];ok=(x==27*y%29)&(y!=0);counts.append((int(ok.sum()),lag,len(ok)))
print('full lag counts top',sorted(counts,reverse=True)[:12]);print('fixed lag 88',counts[87]);print('lag88 early address hits', (np.flatnonzero((r[:-88]==27*r[88:]%29)&(r[88:]!=0))+1).tolist())
# Test whether relation respects original word or line boundaries. Word lengths transcribed from the exact source, verify rune sequence.
raw54='''ᚪ-ᛗᛝᛞᛡᚦᛉᛁᛗ.ᛡᛞᛈᛝᚢᚹᚪᛗ-ᛏᚪ
ᛝ-ᛝᚦᛡᚹᛋᚻ-ᛁᚳ-ᚫᛈᚫᚷᚩ-ᛗᛁᚪ-ᛖᚩ-ᛏᚹ
ᚩ-ᚠᚣᚢᛏᛄ-ᚦᛄᛠᛖᚳᚾᛠ-ᚳᛠᛖ-ᚱ
ᚩᚢᛉ-ᛞᚹᚻᛒᛝᚠᚪᚳᛄᚢ-ᚩᛄᛡᛠᛁᛚᚷᚻ-ᛒᚢ
ᛄ-ᛉᚪᚳᚹᛡ-ᛗᚩᛈᚣᛞᛡᛚᛈ-ᛇᛁᚦᚱ-ᚣᚷᛗ-ᛉ
ᛟᚷᛋ-ᛗᛈᛄᛟᛞ-ᛟᛏᛡᛟ-ᛏᛝᛁ-ᛗᛝᚣᚪᚫ-ᛝ-ᚱ
ᚣᛄ-ᚾᛚᚢᛉᛒ-ᚻᛈᛄᚩᛠ-ᚷᚫᚹ-ᛉᛋᛞᚳ-ᚢᛏ-
ᛟᚻᛇᚾᛈᛏ-ᛠᚣᛒᚢᚷ-ᚷᚪᛇ-ᚾᚷᚩᛖᛚᛗᛒᚦ-ᚣ
ᛡᛟᛇᚣ-ᛗᚳᛟᚦ-ᛖᛚᚱᛇᛈᚱᛞᚣ-ᛉᛞ-ᛝᚣᛈ-
ᛋᛖᛉᚹ-ᚳᚷᚠᛞᚱᛖ-ᛞᛖᚹᚩᛇᛟ-ᚻᚩᛟ-ᛒᛋ-ᚻ
ᛠᚪᚳᛁᛗᛉᛄᛗᛖ-ᛗᛚ-ᚷᚩᛏᚦᛉᛖᛠᚱᚷᚣ'''
raw55='''ᛝ-ᚫᛗᛁᚹ-ᛋᛒ-ᛉᛗ-ᛋᛇᚷᛞᚦᚫ-ᚠᛡᚪᛒᚳᚢ-ᚹᚱ-ᛒ
ᛠᚠᛉᛁᛗᚢᚳᛈᚻᛝᛚᛇ-ᛗᛋᛞᛡᛈᚠ-ᛒᚻᛇᚳ-
ᛇᛖ-ᛠᛖᛁᚷᛉᚷᛋ-ᛖᛋᛇᚦᚦᛖᛋ-ᚦᛟ-ᚳᛠᛁᛗ
ᚳᛉ-ᛞᛄᚢ-ᛒᛖᛁ.'''
raw=raw54+'\n'+raw55;assert ''.join(c for c in raw if c in A)==p54+p55
line=[];col=[];word=[];wpos=[];last=[];wi=0;pos=0;start=0
for li,ln in enumerate(raw.splitlines()):
 ci=0
 for c in ln:
  if c in A:line.append(li);col.append(ci);word.append(wi);wpos.append(pos);ci+=1;pos+=1
  else:wi+=1;pos=0
print('physical line lengths',np.bincount(line).tolist());line,col,word,wpos=map(np.array,[line,col,word,wpos]);i,j=ids.reshape(2,64)
for name,m in [('same within-word offset',wpos[i]==wpos[j]),('same physical column',col[i]==col[j]),('exactly 4 physical lines apart',line[i]-line[j]==4),('both word starts',(wpos[i]==0)&(wpos[j]==0)),('either word start',(wpos[i]==0)|(wpos[j]==0))]:
 a=int(sum(m&hit));b=int(sum(m&~hit));c=int(sum(~m&hit));e=int(sum(~m&~hit));print(name,'hit/nonhit',a,b,c,e,'fisher',fisher_exact([[a,b],[c,e]]).pvalue)
print('actual physical line differences at hits',Counter((line[i]-line[j])[hit]));print('actual physical column differences at hits',Counter((col[i]-col[j])[hit]))
# Shared plaintext plus related additive keys: q=3P. Compare to established page 56 positive control and English rune counts.
L=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','NG','OE','D','A','AE','Y','IA','EA'];mp={s.lower():i for i,s in enumerate(L)};mp.update(k=5,q=5,v=1,z=15)
def enc(s):
 out=[];i=0
 while i<len(s):
  ch=s[i:i+2] if s[i:i+2] in mp else s[i];i+=len(ch)
  if ch in mp:out.append(mp[ch])
 return np.array(out,int)
counts=np.ones((29,29))*10;uni=np.ones(29)*10
f=next(Path(textblob.__file__).parent.rglob('en-spelling.txt'))
for l in f.read_text().splitlines():
 p=l.split()
 if len(p)==2 and p[1].isdigit():
  t=enc(p[0]);np.add.at(counts,(t[:-1],t[1:]),int(p[1]));np.add.at(uni,t,int(p[1]))
log=np.log2(counts/counts.sum(1,keepdims=True)*29);uni/=uni.sum()
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as z:df=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos'])
c=df[df.page==56].rune.to_numpy();assert len(c)==85 and c[56]==0
c=np.delete(c,56);key=(np.array(list(primerange(2,1000)))[:84]-1)%29;plain=(c-key)%29
p=q*pow(3,-1,29)%29
# score contiguous within each of four 16-cell rows, not row boundaries
score=lambda x: float(log[x[..., :-1],x[...,1:]].mean())
print('language scores rowwise',[(name,score(x.reshape(4,16))) for name,x in [('A',u),('B',v),('residual',q),('same-plaintext prediction',p),('same plaintext reversed',p[::-1]),('known plaintext first64',plain[:64])]])
print('F count implied same plaintext',int(sum(p==0)),'p56 actual',int(sum(plain==0)),'dictionary weighted F frequency',uni[0], 'illustrative binomial tail',binom.sf(12,64,uni[0]));print('frequency of all symbols in p56',np.bincount(plain,minlength=29).tolist())
# Positive synthetic example validates q/3 exactly.
rng=np.random.default_rng(551488);k=rng.integers(29,size=64);a=(plain[:64]+k)%29;bb=(plain[:64]-2*k)%29;assert np.array_equal((bb+2*a)*10%29,plain[:64]);print('same plaintext synthetic recovery',int(sum((bb+2*a)*10%29==plain[:64])))
# Null conditional on exactly 13 matches: assign match-count quotas to the individual symbols with exact weights via rejection-free dynamic programming.
# Probability weights for matching count vector via rook polynomials and inclusion-exclusion on remaining symbols.
# Simpler diagnostic: simulate from exact conditional distribution by swapping B while preserving match total.
# Use independent MCMC chains; local inference only, samples correlated.
N=512;arr=np.tile(v,(N,1));tar=27*u%29;idx=np.arange(N);draws=[];acc=0
for step in range(12000):
 a=rng.integers(64,size=N);b=rng.integers(64,size=N);x=arr[idx,a];y=arr[idx,b];old=(x==tar[a]).astype(int)+(y==tar[b]);new=(y==tar[a]).astype(int)+(x==tar[b]);ok=old==new;arr[idx[ok],a[ok]]=y[ok];arr[idx[ok],b[ok]]=x[ok];acc+=int(sum(ok))
 if step>=4000 and step%200==0:
  m=arr==tar;distinct=np.stack([np.any(m[:,u==k],axis=1) for k in range(1,29)],axis=1).sum(1);draws.extend(distinct.tolist())
assert (arr==tar).sum(1).min()==13 and (arr==tar).sum(1).max()==13
print('conditional distinct source values observed',len(set(u[hit])),'mean',np.mean(draws),'all distinct',sum(np.array(draws)==13),len(draws),'acceptance',acc/(N*12000))
# Test residual as a two-channel cancellation of related copies, with additive constant offset or generic global affine normalization.
params=np.array([(a,b) for a in range(1,29) for b in range(29)]);ys=(params[:,0,None]*q+params[:,1,None])%29;ys=ys.reshape(-1,4,16)
tr=log[ys[:,:2,:-1],ys[:,:2,1:]].mean((1,2));te=log[ys[:,2:,:-1],ys[:,2:,1:]].mean((1,2));ix=tr.argmax();print('residual affine score train winner',params[ix].tolist(),tr[ix],te[ix], 'heldout percentile',np.mean(te<=te[ix]),'best retrospective',te.max());print('raw residual train/test',score(q.reshape(4,16)[:2]),score(q.reshape(4,16)[2:]))
# Matched-pair residual retains 13 equal symbols under any bijective recoding.
print('residual most common symbol frequency',max(Counter(q).values()),'second highest',Counter(q).most_common(2))
