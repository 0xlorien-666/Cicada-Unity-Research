import re,json,sys,itertools,collections,hashlib,math
from pathlib import Path
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
GP=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]
TOK=['F','U V','TH','O','R','C K','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','ING NG','OE','D','A','AE','Y','IA IO','EA']
D={s:i for i,aliases in enumerate(TOK) for s in aliases.split()}
# parse original ID3v2.3 header and complete frame region
b=Path(sys.argv[1]).read_bytes()
if len(b)==4010732:
 assert hashlib.sha256(b).hexdigest()=='83008217439110c3b824898af73b99cb2cf0657dda88cb363c3aa34a4ec0a460'
 assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()=='7e2bd299fbc7b96283219cf15e2904641daf631f'
else: print('tag prefix input only; verify full archive separately')
assert b[:6]==b'ID3\x03\x00\x00'
size=0
for c in b[6:10]:
 assert c<128
 size=size*128+c
assert len(b)>=10+size
p=10;tag={}
while p+10<=size+10 and b[p:p+4]!=b'\x00'*4:
 fid=b[p:p+4].decode();n=int.from_bytes(b[p+4:p+8],'big');flags=b[p+8:p+10];f=b[p+10:p+10+n];p+=10+n
 assert f[0]==0 and flags==b'\x00\x00'
 tag[fid]=f[1:].decode('latin1')
print('tag bytes',size,'frames',list(tag),'artist',tag['TPE1'],'title',tag['TIT2'])
desc,lines=tag['TXXX'].split('\x00');lines=lines.split('\\n')
N=int(re.sub('[^0-9]','',desc));factors=[];n=N
for q in range(2,math.isqrt(n)+1):
 while n%q==0:factors.append(q);n//=q
 if n==1:break
if n>1:factors.append(n)
assert math.prod(factors)==N and len(factors)==3
print('product/factors',N,factors)
def tok(w):
 if not w:return [()]
 return [(i,)+s for key,i in D.items() if w.startswith(key) for s in tok(w[len(key):])]
def candidates(line):
 words=re.findall('[A-Z]+',line.upper());allw=[tok(w) for w in words]
 assert all(allw)
 return [tuple(itertools.chain.from_iterable(t)) for t in itertools.product(*allw)]
gp=lambda t:sum(GP[i] for i in t)
C=[candidates(l) for l in lines];T=candidates(tag['TIT2'])
for label,v in [(f'line{i+1}',c) for i,c in enumerate(C)]+[('title',T)]:
 cs=collections.Counter(map(gp,v));print(label,'tokenizations',len(v),'sums',sorted(cs.items()),'correct-factor matches',[(s,cs[s]) for s in factors if cs[s]])
joint=[ss for ss in itertools.product(*C) if sorted(map(gp,ss))==sorted(factors)]
tt=[t for t in T if gp(t)==761]
print('joint product candidates',len(joint),'title candidates',len(tt))
# source reference ONLY after candidate generation
src=json.loads(Path(sys.argv[2]).read_text())['017_parable'];assert src['sha']=='8d198f9407c29647ea9a789850c910037377a82c'
raw=src['data']['pages'][0]['text'];ref=tuple(A.index(c) for c in raw if c in A)
print('reference heading GP',gp(ref[:7]),'body length',len(ref[7:]))
for i,s in enumerate(joint):
 actual=tuple(itertools.chain.from_iterable(s))
 print('solution',i,'line lengths',list(map(len,s)),'line GP',list(map(gp,s)),'exact rune match',actual==ref[7:],'matched',sum(a==b for a,b in zip(actual,ref[7:])))
for t in tt: print('title length',len(t),'rune index sequence',t,'word GP',[(w,[gp(x) for x in tok(w)]) for w in re.findall('[A-Z]+',tag['TIT2'].upper())])
