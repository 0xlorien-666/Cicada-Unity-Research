import zipfile,json,numpy as np,itertools
z=zipfile.ZipFile('/mnt/data/cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; t='F U TH O R C G W H N I J EO P X S T B E M L NG OE D A AE Y IA EA'.split(); pages={}; train=[]
for n in z.namelist():
 if n.endswith('section.json'):
  for p in json.loads(z.read(n))['pages']:
   x=np.array([a.index(c) for c in p['text'] if c in a],int); pages[p.get('number',-1)]=x
   if '002_some' in n or '004_the_loss' in n:train.append(x)
c=np.ones((29,29));
for x in train:np.add.at(c,(x[:-1],x[1:]),1)
l=np.log(c/c.sum(1,keepdims=True)); score=lambda x:float(l[x[:-1],x[1:]].mean())
m=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
keys={s:[t.index('TH' if k=='þ' else k) for k in s.replace(' ','').replace('TH','þ')] for s in ['MIND','YOUR MIND','REALITY','YOUR REALITY','MIND REALITY','REALITY MIND','TRUTH','YOUR TRUTH']};keys.update({'809':[809],'3301':[3301],'square':m.flatten().tolist(),'outer':m[[0]*5+[1,2,3]+[4]*5+[3,2,1],[0,1,2,3,4,4,4,4,4,3,2,1,0,0,0,0]].tolist(),'inner':[812,934,280,620,812,934,280,620]})
# Y is rune Y, alternative Y as I; C is used for K if necessary
for s in list(keys):
 if 'Y' in s:keys[s+' (Y=I)']=[10 if v==26 else v for v in keys[s]]
configs=[]
for name,k in keys.items():
 for rev,kr,phase,op in itertools.product([0,1],[0,1],range(len(k)),['add','sub','beaufort','xor']):
  kk=np.roll(k[::-1] if kr else k,phase);configs.append((name,rev,kr,phase,op,kk))
def apply(x,q):
 name,rev,kr,phase,op,k=q;x=x[::-1] if rev else x;b=np.resize(k,len(x));return {'add':lambda:(x+b)%29,'sub':lambda:(x-b)%29,'beaufort':lambda:(b-x)%29,'xor':lambda:(x^b)%29}[op]()
for p in [0,1,2,33,57]:
 x=pages[p]; ranked=sorted([(score(apply(x,q)),i) for i,q in enumerate(configs)],reverse=True); print(p,'baseline',score(x),'best',[(round(s,4),configs[i][:5]) for s,i in ranked[:3]]);s,i=ranked[0];print('output',' '.join(t[j] for j in apply(x,configs[i])[:45]));
 if p==0:
  rng=np.random.default_rng(3301); print('full search controls',sum(max(score(apply(y,q)) for q in configs)>=s for y in [rng.permutation(x) for _ in range(100)]))
print('configs',len(configs));print('keys',keys)
