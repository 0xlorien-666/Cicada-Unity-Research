import sys,json,numpy as np,math,collections
from pathlib import Path
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';d=json.loads(Path(sys.argv[1]).read_text());seq=lambda s:np.array([A.index(c) for c in s if c in A],int)
assert d['007_sign_post_cross']['sha']=='4f4df09248f83d14687da828e802b5767146ac97' and d['010_mobius']['sha']=='7f1c54d7b55f7f7043a250f86f3225d7cf571b1a'
x=seq(''.join(p['text'] for p in d['007_sign_post_cross']['data']['pages']));y=seq(''.join(p['text'] for p in d['010_mobius']['data']['pages']))[9:];gp=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]);t=np.arange(29)*(np.arange(29)-1)//2;V=np.stack([np.arange(29),gp,t],axis=1);W=np.array([[math.comb(i+1,2),-math.comb(i+2,3)] for i in range(7)]);a=x[376:383];b=y[184:191]
# Exact retrospective three moments
print('moment rows opening,mobius,delta',V[a].sum(0),V[b].sum(0),V[b].sum(0)-V[a].sum(0));print('target negative Taylor',b@W)
for off in [-7,7]:print('neighbor block',off,'delta',V[y[184+off:191+off]].sum(0)-V[x[376+off:383+off]].sum(0),'negative Taylor',y[184+off:191+off]@W)
T=np.array([121,457,1173]);assert (V[b].sum(0)==T).all()
# MITM exact sums (I,GP,W). Count base 2 sums and 3 sums; retain candidates with all three.
u=np.indices((29,)*3).reshape(3,-1).T;v=np.indices((29,)*4).reshape(4,-1).T;us=V[u].sum(1);vs=V[v].sum(1);ct=collections.Counter(map(tuple,us[:,:2]));count2=sum(ct.get(tuple(T[:2]-z),0) for z in vs[:,:2]);print('index and GP sums only',count2)
D=collections.defaultdict(list)
for k,z in enumerate(us):D[tuple(z)].append(k)
rows=[]
for j,z in enumerate(vs):
 for i in D.get(tuple(T-z),()):rows.append(np.r_[u[i],v[j]])
rows=np.array(rows);print('plus triangle exact',len(rows),'inventory count',len({tuple(sorted(z)) for z in rows}));assert np.any((rows==b).all(1));coeff=rows@W;gate=coeff%91==0;print('plus T2 only',gate[:,0].sum(),'T3 only',gate[:,1].sum(),'both',gate.all(1).sum());surv=rows[gate.all(1)];print('both gate candidates',[tuple(map(int,z)) for z in surv]);print('candidate coefficients and hamming to real',[(list(map(int,z@W)),int((z!=b).sum())) for z in surv]);assert np.any((surv==b).all(1))
# 100,000 same relabel across both windows; retain zeros; measure exact delta hits and target sums. Tests retrospectively selected.
rng=np.random.default_rng(1103);ct=np.zeros(5,int);n=100000
for _ in range(n):
 p=np.r_[0,rng.permutation(np.arange(1,29))];aa=V[p[a]].sum(0);bb=V[p[b]].sum(0);delta=bb-aa;ct+=[delta[1]==38,delta[2]==71,(delta[1:]==[38,71]).all(),(bb==T).all(),(delta[1:]==[38,71]).all() and (bb==T).all()]
print('retrospective label null counts GPdelta,triangleDelta,both,all target moments,both+all',ct.tolist(),'of',n)
