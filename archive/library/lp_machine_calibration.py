"""Minimal reversible rune interpreter and information-loss audit.
Not a recovered LP2 machine. Source JSON supplies known solved programs.
Usage: python lp_machine_calibration.py [path_to_cicada_tools-main.zip]
"""
from pathlib import Path
import sys,zipfile,json,re,math,collections,itertools
import numpy as np
from sympy import primerange
ZPATH=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'recovered/cicada_tools-main.zip'
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110)))
P=np.array(list(primerange(2,50000)))
with zipfile.ZipFile(ZPATH) as z:
 D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
seq=lambda t: np.array([A.index(c) for c in t if c in A],int)
text=lambda s: ''.join(p['text'] for p in D[s]['pages'])
# Each instruction is reversible, with an explicit address space and clock.
def run(x,program,inverse=False):
 y=np.array(x,int).copy()
 for op,arg in (program[::-1] if inverse else program):
  if op=='permute': y=y[np.argsort(arg) if inverse else arg]
  elif op=='reflect': y=(arg-y)%29
  elif op=='add': y=(y+(-arg if inverse else arg))%29
  elif op=='difference': y=(arg+np.cumsum(y))%29 if inverse else np.diff(np.r_[arg,y])%29
  else: raise ValueError(op)
 return y

def compile_section(s,mode='known'):
 x=seq(text(s)); n=len(x); prog=[]; traces=[]
 # red rune status and page start positions derived from original markup
 red=[];page=[]
 for j,p in enumerate(D[s]['pages']):
  isred=False
  for c in p['text']:
   if c=='<':isred=True
   elif c=='>':isred=False
   elif c in A: red.append(isred);page.append(j)
 red=np.array(red,bool);page=np.array(page,int)
 for t in D[s]['transformers']:
  k=t['type'];skip=np.zeros(n,bool);skip[t.get('interrupt_indices',[])]=True
  if k=='AtbashTransformer':prog.append(('reflect',28))
  elif k=='ShiftTransformer':prog.append(('add',t['shift']))
  elif k in ['VigenereTransformer','TotientPrimeTransformer']:
   if mode=='all_F_skip': skip=x==0
   elif mode=='count_all_F':skip[:]=False
   advance=~skip
   if mode=='red_does_not_advance':advance&=~red
   j=np.cumsum(advance)-advance
   if mode=='page_reset':
    for p in np.unique(page):j[page==p]-=j[np.flatnonzero(page==p)[0]]
   key=seq(t['key'])[j%len(seq(t['key']))] if k=='VigenereTransformer' else P[j]-1
   delta=np.where(skip,0,-key);prog.append(('add',delta));traces.append((int(advance.sum()),int(skip.sum()),int(red.sum())))
  else:raise ValueError(k)
 return prog,traces

# Cross-check with reference implementation in the archived project, not a second guess.
sys.path.insert(0,str(ZPATH)+'/cicada_tools-main')
from core import ProcessedText
import transformers
solved=list(range(7))+[16,17]
all_words=[]; encrypted_words=[]; total=0; exact=0
print('CALIBRATION: section, rune count, matches to archived decoder, exact round trip, active/skip/red counts')
for s in solved:
 raw=text(s);c=seq(raw);program,traces=compile_section(s);p=run(c,program)
 ref=ProcessedText(rune_text=raw)
 for t in D[s]['transformers']:
  getattr(transformers,t['type'])(**{k:v for k,v in t.items() if k!='type'}).transform(ref)
 refp=seq(''.join(ref.get_runes()));m=int((p==refp).sum());total+=len(c);exact+=m
 assert np.array_equal(run(p,program,True),c)
 # Round trip of original text layout (nonrune tokens retained in place).
 it=iter(run(p,program,True));assert ''.join(A[next(it)] if ch in A else ch for ch in raw)==raw
 print(s,len(c),m,True,traces)
 # word boundaries from each physical page, consistent with previous experiments
 off=0
 for page in D[s]['pages']:
  for w in re.split(r'[-.<>0-9]+',page['text']):
   n=len(seq(w))
   if n:
    all_words.append(p[off:off+n]);
    if D[s]['transformers']: encrypted_words.append((c[off:off+n],p[off:off+n]))
    off+=n
 assert off==len(c)
 if traces:
  print('  schedule mismatches:',{mode:int((run(c,compile_section(s,mode)[0])!=refp).sum()) for mode in ['page_reset','red_does_not_advance','all_F_skip','count_all_F']})
print('total calibration',exact,total)
# Known corpus / synthetic geometry: address and clock operations need not commute.
c=seq(text(16));base=compile_section(16)[0];r=np.arange(len(c))[::-1]
p1=[('permute',r)]+base;p2=base+[('permute',r)]
print('p56 reverse-before vs reverse-after clock mismatches',int((run(c,p1)!=run(c,p2)).sum()),len(c))
# Synthetic full pipeline, all addresses kept, with a running seed.
rng=np.random.default_rng(3301);x=rng.integers(29,size=308);perm=rng.permutation(308);key=rng.integers(29,size=308)
program=[('permute',perm),('difference',17),('add',key),('reflect',28)];assert np.array_equal(run(run(x,program),program,True),x)
print('synthetic address/difference/key/reflection round trip PASS 308/308')
# Information loss at the GP projection. Oracle checksums are true plaintext values,
# NOT inferred from cipher. Counts are exact enumeration via dynamic programming.
G={r:np.flatnonzero(gp%29==r).tolist() for r in range(29)}
print('collision classes',[(r,[(A[i],i,int(gp[i]),int(gp[i]//29)) for i in ids]) for r,ids in G.items() if len(ids)>1])
print('forbidden',[r for r,ids in G.items() if not ids])
print('GP+quotient injective',len({(int(g%29),int(g//29)) for g in gp})==29)
print('GP+index parity distinct',len({(int(g%29),i%2) for i,g in enumerate(gp)}))
print('GP+quotient parity distinct',len({(int(g%29),int(g//29)%2) for g in gp}))
print('GP+quotient bit high distinct',len({(int(g%29),int(g//29)//2) for g in gp}))
print('GP+either one bit at most',sum(min(len(ids),2) for ids in G.values()))

def audit(ws):
 stats=collections.defaultdict(lambda:[0,0.0]);amb=0;n=0
 for w in ws:
  n+=len(w);opts=[G[int(gp[i]%29)] for i in w];amb+=sum(len(a)>1 for a in opts)
  # state: exact full prime sum and exact index sum
  count=collections.Counter({(0,0):1})
  for ids in opts:
   c=collections.Counter()
   for (v,b),k in count.items():
    for i in ids:c[(v+int(gp[i]),b+i)]+=k
   count=c
  total=sum(count.values());g=int(gp[w].sum());b=int(w.sum())
  tests={'residue_only':total,'word_index_parity':sum(k for (v,h),k in count.items() if h%2==b%2),'exact_GP_sum':sum(k for (v,h),k in count.items() if v==g),'exact_GP_and_index_sum':count[(g,b)]}
  for k,t in tests.items():stats[k][0]+=t==1;stats[k][1]+=math.log2(t)
 print('words, runes, ambiguous rune positions',len(ws),n,amb)
 for k,(unique,bits) in stats.items():print(k,'uniquely determined words',unique,'log2 total candidate sequences',round(bits,3))
 print('oracle checksums are not supplied by the manuscript; this is a ceiling, not a decode')
print('all solved controls');audit(all_words)
print('encrypted solved controls');audit([p for c,p in encrypted_words])
print('encrypted controls ciphertext GP sum == plaintext GP sum',sum(int(gp[c].sum())==int(gp[p].sum()) for c,p in encrypted_words),len(encrypted_words))
print('encrypted controls ciphertext index parity == plaintext index parity',sum(int(c.sum()%2)==int(p.sum()%2) for c,p in encrypted_words),len(encrypted_words))
# The upper quotient bit alone distinguishes every collision except F/I.
nonF=range(1,29)
print('non-F residue + upper quotient bit distinct',len({(int(gp[i]%29),int(gp[i]//58)) for i in nonF}))
print('upper quotient bit equals index>=16',all(int(gp[i]//58)==int(i>=16) for i in range(29)))
print('quotient low bit determined by residue for non-F',all((gp[i]//29)%2==(1-gp[i]%29)%2 for i in nonF))
for s in [1,5,16]:
 x=seq(text(s));t=D[s]['transformers'][0];skip=set(t['interrupt_indices']);fs=set(np.flatnonzero(x==0).tolist());print('known interrupts section',s,'all printed F',len(fs),'designated',len(skip),'designated all F',skip<=fs)
flat=np.concatenate(all_words)
print('upper bit still ambiguous positions (F/I) in solved corpus',int(np.isin(flat,[0,10]).sum()),'of',len(flat))
