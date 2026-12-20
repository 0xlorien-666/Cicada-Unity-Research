import json,sys,math,numpy as np
from pathlib import Path
from numpy.lib.stride_tricks import sliding_window_view
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';d=json.loads(Path(sys.argv[1]).read_text());seq=lambda s:np.array([A.index(c) for c in s if c in A],int)
assert d['007_sign_post_cross']['sha']=='4f4df09248f83d14687da828e802b5767146ac97' and d['010_mobius']['sha']=='7f1c54d7b55f7f7043a250f86f3225d7cf571b1a'
pages={pg['number']:seq(pg['text']) for v in d.values() for pg in v['data']['pages']};assert len(pages)==56 and sum(map(len,pages.values()))==12956
opening=np.concatenate([pages[i] for i in [0,1,2]]);mob=np.concatenate([pages[i] for i in range(15,23)])[9:];assert len(opening)==729 and len(mob)==1894
# R48 anchors global opening pos377 / mob body pos185. First 192 opening runes have no counterpart.
x=opening[192:];y=mob[:len(x)];origin=184;D=(y-x)%29;w=D[origin:origin+7];print('opening position377, Mobius185','difference',w.tolist(),'signed',(((w+14)%29)-14).tolist());
def metrics(z):
 v=z[origin:origin+7];c=np.bincount(v,minlength=29);return np.array([(z[:-1]==z[1:]).sum(),(z[:origin-1]==z[1:origin]).sum(),(z[origin+7:-1]==z[origin+8:]).sum(),(v[:-1]==v[1:]).sum(),int((c*(c-1)//2).sum()),(z[origin-7:origin]==v).sum(),(z[origin+7:origin+14]==v).sum()])
obs=metrics(D);null=np.array([metrics((mob[(np.arange(len(x))+k)%len(mob)]-x)%29) for k in range(len(mob))]);print('n overlap',len(x),'denom full,left,right,local-adj,local-collision,prev7,next7',[len(x)-1,origin-1,len(x)-origin-8,6,21,7,7]);print('metrics',obs.tolist(),'mean',null.mean(axis=0),'rotation tails',(null>=obs).mean(axis=0));print('local difference previous/current/next',D[origin-7:origin+14].reshape(3,7).tolist());print('rotation local>=3 runs and >=4 collision',((null[:,3]>=3)&(null[:,4]>=4)).sum(),'of',len(null));
# Fixed prospective transfer, original even hypotenuse leg not chosen after target inspection.
def even_leg(c):
 hits=[]
 for e in range(2,c,2):
  t=c*c-e*e;u=math.isqrt(t)
  if u*u==t:hits.append((e,u))
 assert len(hits)==1;return hits[0]
print('Pythagorean legs',[(q,even_leg(q)) for q in [1033,3301]]);P=[];coords=[]
for p in range(56):
 P.extend(pages[p]);coords.extend((p,i+1) for i in range(len(pages[p])))
P=np.array(P);W=np.arange(29)*(np.arange(29)-1)//2
def comb(n,k):return math.prod(n-i for i in range(k))//math.factorial(k)
H=np.array([[[comb(int(i)*sgn,k) for k in (2,3)] for i in range(7)] for sgn in [1,-1]])
for hyp in [1033,3301]:
 addr=185+even_leg(hyp)[0];w=P[addr-1:addr+6];print('fixed rank+leg',hyp,'addr',addr,'page local',coords[addr-1],'triangle',int(W[w].sum()),'Taylor +/-',(w@H).tolist(),'cross page',coords[addr-1][0]!=coords[addr+5][0]);
