import json,math,sys
from pathlib import Path
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
# unique title words as independently recovered by orthography.py
words=[('THE',72),('INSTAR',280),('EMERGENCE',409)]
pr=[i for i in range(2,5001) if all(i%d for d in range(2,math.isqrt(i)+1))]
r=pr.index(3301)+1
v=json.loads(Path(sys.argv[1]).read_text())['010_mobius'];assert v['sha']=='7f1c54d7b55f7f7043a250f86f3225d7cf571b1a'
x=[];coord=[]
for pg in v['data']['pages']:
 local=0
 for c in pg['text']:
  if c in A:local+=1;x.append(A.index(c));coord.append((pg['number'],local))
x=x[9:];coord=coord[9:];assert len(x)==1894
def binom(n,k):return math.prod(n-j for j in range(k))//math.factorial(k)
def show(name,g):
 n=r-g+1;w=x[n-1:n+6];m=[[sum(a*binom(s*i,k) for i,a in enumerate(w)) for k in [2,3]] for s in [1,-1]]
 print(name,'GP',g,'address',n,'prime',pr[n-1],'coord',coord[n-1],'indices',w,'positive/negative',m,'negative check',all(z%91==0 for z in m[1]))
for name,g in words:show(name,g)
show('unconstrained THE as T+H+E',149)
print('artist rank',r,'middle inclusive span',r-(pr.index(1103)+1)+1,'hex 409',int('409',16),'first word +1',72+1)
