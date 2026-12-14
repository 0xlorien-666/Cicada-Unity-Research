import numpy as np
from sympy import primepi
from collections import Counter
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
# exact rune transcription of the cited public section, excluding punctuation.
pages=['''ᛋᚻᛖᚩᚷᛗᛡᚠ-ᛋᚣᛖᛝᚳ.ᚦᛄᚷᚫ-ᚠᛄᛟ-
ᚩᚾᚦ-ᚾᛖᚹᛒᚪᛋᛟᛇᛁᛝᚢ-ᚾᚫᚷᛁᚦ-ᚻᛒᚾᛡ-
ᛈᛒᚾ-ᛇᛄᚦ-ᚪᛝᚣᛉ-ᛒᛞᛈ-ᛖᛡᚠᛉᚷᚠ-
ᛋᛈᛏᚠᛈᚢᛝᚣᛝᛉᛡ-ᚣᚻ-ᛒᚢ-ᚷᚩᛈ-ᛝᚫᚦ-ᛁ
ᚫᚻᛉᚦᛈᚷ-ᚣᚠᛝᚳᛄ-ᚦᚪᛗᛁᛝᛁᛡᚣ-ᚻᛇ-ᛏᚻᚫ
ᛡ-ᛉᚣ-ᛖᚢᛝ-ᚳᚠᚾ-ᛇᚦᛄᛁᚦ-ᚦᛈ-ᚣᛝᛠ-ᚣᚾ
ᛖᚣ-ᛞᛉᛝᚹ-ᛒᚳᛉᛞᛒᚠ-ᛗᛏᚾᛖ-ᛠᛄᚾᛚᚷ
ᛒ-ᛉᚷᚦ.ᚣᛁᛞᚪ-ᛝᚷᛗᛄᚱᚩᛚᛇ-ᚣᛏᛈᛁᚦᛞᛄ-
ᛟᚻᛚ-ᛠ-ᚠᛉᚫᛈᚷᛉ-ᚠᛚᚹᛇᛏᚫ-ᚠᚷᚾ-ᛗᛇᛚᚾ-
ᛝᛗᚠᚱᛡ-ᚪᛋ-ᛠᛗᛝᛉᛉᛇᛞᛒ-ᛟᛞᛗᚩ-ᛠ
ᛇᚻ-ᛞᛝᚷ-ᛟᛝᛚᚢᚱᚾᛏ-ᚫᛋᚣᚢᚻᚱᛏ-ᚻᚳ-ᛋᛟ
ᛏᛟᛝᚢᚱ-ᛋ-ᚠᚩᛖᚹᛠᛟᛚᚠᚫ-ᛗᚱᛝ-ᛞᚪᛗᚱ-ᚹ''','''ᚪᛁᛗᛋᚾ-ᛋᛟᚱᚢᚹᛋᛚᛡ.ᛟᚪᚫᛝᛋᛞᛈᛏ-ᚳᚱᚦ
ᛡ-ᚱᛒᚩᛞᚦᚠ-ᚣᛉᛁᛏ.ᛟᛁ-ᚠᛚᚩ-ᚠᛠ-ᚱᚩᛟᛗᚻ
ᛗᚷᛈᚻ-ᚫᚻᚾᚩᚻᚣ-ᛟᛋᛚ-ᚾᚷ-ᚫᚣ-ᛟᚳᛒᛚᛄ-ᛝ
ᛚᛟ-ᚫᛄᛠᚹ-ᛠᚦᚩ-ᛒᛟᚣ-ᚳᚠᚳᛄ-ᛚᚫ.ᚾ-ᚦᛈ-
ᚢᛉ-ᛟᛉᚷ-ᛈᚠᛋᛇᚫᛟ-ᛝᛈᛇᚩᛖᚪ-ᚷᚫᛡᛝᚦᚩ
-ᛈᚪᛟᚦᚱᛝᚫ-ᚳᛋᛒᛇᚣᚻ-ᛏᛉᛖᛚᚱ.ᚷᚹᚣ-ᛄᚠ
ᛁᚾᛡᚳᚣᛠᛁᛡ-ᚩᚦ-ᛖᚳᚫᚳᛉᛡᛠ-ᚩᛚᚳ-ᚠᚱ
ᛞᛝᛖᚢ-ᛞᚳᛚᛠᛋᛉᚳᚷᛡ.ᚹᛋᚦ-ᚠᛞᛝ-ᛁᛡ
ᛗᚪᚫᚷ-ᚹᛋ-ᚾᛞ-ᚳᛈᚦᛉᛈᛠᛠ-ᚹᚢ-ᛠᚹ-ᚠᚹ
ᛄᚣ-ᛉᛞᚹᚳᚷᚳᛟ-ᛞᛉᛟ-ᚱᛡᚷ-ᚾᛈᚪᚣᛈ-ᚳ
ᚣᚻ-ᚠᛖᛄᛠᚾ-ᛟᚫ-ᚢᚪ-ᚻᚱ-ᛖᛠᚦᚠᛄᚪ-ᛚᛉ
ᛋᛏ-ᛗᚠᛚᚠᛏ-ᚷᛁᚦ-ᚢᛚᚷ-ᛉᛠᛏᛋᛚᛄᛈ-ᛚᛉᛁ''','''ᛟᛗ-ᚢ.ᚻᛏ-ᛒᛇᛚᛞᚻᛒᛗ-ᛠᚱᛒ-ᚾᚻᛒᛖᚷᛇ-
ᛞᛚᚹᛇᛡᛈᚩ-ᚻᛖᛠ-ᚹᛁᚱᛁᚻ-ᚢᚦᚻᚣ-ᚾᛉᛒᚷᛄ
ᛈᚢ-ᛝᛠᚠᚾᛁᛖᛞᛡᛝᚱ-ᛞᛒᛄᛡᛟᛗᛁ-ᚠᛏ-ᛄ
ᛞᛁᚦᚱᛚᛋ-ᛖᛇᚩᚷᛒᛏᛞ-ᚦᚪᚾᚳᚣ-ᛡᛋᚦᛞ-ᛝᚠᛚ
ᛖᚷᚻᚳ-ᛖᚩᛁᛏᚾᛉ-ᛈᛏᚠᚻᚱᛞᛖᚠᛏ-ᚫᚹᚻ-ᛒ
ᚳ-ᚠ-ᛈᚪᛚᚢᛠᚾᛚᛄ-ᛄᚳᛚᚹᛠᛞᚢᛞᛇ-ᛠᛉ
ᛞᚹᚻᛠ-ᚦᛡᚫᚳᛚᛏᚹᛖᛁᚳ-ᛈᛟᛞᚳ-ᚾᚻᚪ-ᚱᛁᚷ
ᚦᛠᛖᛏᚷ-ᚦᚻᚩᛡᚹᚫᛄᛖ-ᛝᛠᛞ-ᚩᚫ-ᚪᛚ-ᛒᛄ
ᚳᚢᛉᛏᚪᛒᛄᛈ-ᚠᛠ-ᚻᛞᚾᛡᚢᛈᛋᚢᚹ.''']
def ix(t): return np.array([A.index(c) for c in t if c in A])
x=np.concatenate([ix(t) for t in pages]); print('lengths',list(map(lambda t:len(ix(t)),pages)), 'total',len(x),'GP',P[x].sum(),'F',sum(x==0));assert len(x)==729 and P[x].sum()==36781
for name,v in [('FIND YOUR TRUTH',[0,10,9,23,26,3,1,4,16,4,1,2]),('FOLLOW YOUR TRUTH',[0,3,20,20,3,7,26,3,1,4,16,4,1,2]),('FOUR',[0,3,1,4]),('H',[8]),('UNREASONABLE THINGS',(2-ix('ᚢᛟᛡᚩᛏᛠᛟᚹᛉᛄᛈᚠᛁᛏ'))%29)]:
 v=np.array(v); print(name,len(v),v.sum(),P[v].sum(),v.tolist());
 if name.startswith('UNREASONABLE'):print('8/6',[(len(s),s.sum(),P[s].sum()) for s in [v[:8],v[8:]]])
# word boundary coordinates from original separators, preserving line and page continuations
cuts=set();n=0
for c in ''.join(pages):
 if c in A:n+=1
 elif c in '-.':cuts.add(n)
for i in [376,377,378,379,380,381,382,383,384]: print('index',i,'rune index',x[i], 'GP',P[x[i]], 'grid row col',divmod(i,27),'boundary before',i in cuts)
# Fixed displacement comparison (not a reproduction of user's unspecified rule)
rng=np.random.default_rng(3301)
for lag in [99,88,53]:
 a,b=x[:-lag],x[lag:];obs=np.array([sum(a==b),sum(b==14*a%29),sum(b==27*a%29)]);null=[]
 for j in range(5000):
  y=x.copy(); start=0
  for t in pages:
   end=start+len(ix(t)); ids=np.arange(start,end); ids=ids[y[ids]!=0];y[ids]=rng.permutation(y[ids]); start=end
  aa,bb=y[:-lag],y[lag:];null.append([sum(aa==bb),sum(bb==14*aa%29),sum(bb==27*aa%29)])
 null=np.array(null);print('lag',lag,'equal times14 times27',obs,'null means',null.mean(0),'p upper',(1+(null>=obs).sum(0))/5001)
v=x[376:383]; print('1-based 377..383',v.tolist(),'index sum',v.sum(),'GP',P[v].sum(),'prime ordinal',primepi(int(P[v].sum())), 'boundaries',376 in cuts,383 in cuts)
g=x.reshape(27,27)
for i,j in [(0,0),(0,1),(1,0),(1,1)]:
 q=g[i:i+26,j:j+26];print('26x26 crop',i,j,'GP',P[q].sum(),'index',q.sum(),'F',sum(q.ravel()==0))
# count length-7 ordered strings satisfying only the two totals
from functools import lru_cache
@lru_cache(None)
def count(n,s,t):
 if n==0:return int(s==t==0)
 if s<0 or s>28*n or t<2*n or t>109*n:return 0
 return sum(count(n-1,s-i,t-int(p)) for i,p in enumerate(P))
print('7-rune candidates with same sums alone',count(7,int(v.sum()),int(P[v].sum())))
