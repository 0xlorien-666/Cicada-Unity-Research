"""R39. Input bundle keyed by section directory, each value {'blob': ..., 'data': parsed section.json}.
See R39 report for exact pinned source and hashes. Only aggregate statistics printed."""
import sys,json,hashlib,math
import numpy as np
EXPECTED={"000_a_warning":"8a47614e0afe135437aa36c4bfb1127f0d23f4c9ecde63c07247948c20e83fa8","001_welcome":"bfb44f76bbd9f561277bb9dffd8ad46a3272042c75d6763b7cbef6f7a1879dae","002_some_wisdom":"f7341bb871310e220c4db04337ab1202d9a40e591d5c478f87540a2186265c4c","003_a_koan":"4dd074a0108c06d1037e5cad6cb4bcf83358def3220a3821c8ef0d4522c01969","004_the_loss_of_divinity":"f997ebfcdbbe45d9ff508e0f501d2d82215ae6502276405f8656d11b43ec8cc2","005_a_koan":"71e7aeca4cc026bb8c111e9c8a16befa1d70af195b71fe548544571a990a96bf","006_an_instruction":"0c9387219f3ed2334863d551d7f8c6ed6661bb0719b402df00eaa5c60cef6a95","007_sign_post_cross":"73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73","008_spirals":"24475df7be0a4bc709001a4c2c1c15946193ab8a092082411b2d60bfc38c47dd","009_branches":"9d9aff83af1709fd19e9ce8d9987e64b562ce05f28eaae40089673e8b7771912","010_mobius":"e871f820d29a97a53e93aebcc4fa480c1b719c10eb2390ba02fb5b6303bd1667","011_mayfly":"a3271d054e1b57c578d78dae5cbb31980b08d2bf5ddf7241a3a81622ae4f9c3b","012_wing_tree":"c01bafac61ec72d3a99045d27e3ec219df9681012c1297a5a2090c73f83bbc28","013_cuneiform":"e2c92f4e2803b17b8ffcdb9ac4c0614f5c60230b37eb30089d1b278d6ed8b2da","014_spiral_branches":"fcf622f82d7a8bf3f8732349c465b03e87e2ec31d9edd06c19332f3f56c32a34","015_hollow":"2a01c34dd91f771f6f397bbe7474bf3b33174cec0258bc3eaf43b5795d068f82","016_an_end":"7a9469c823127490fbdf036a638d085689b51837f2efc6f7491d54a6e1304c3f","017_parable":"dfd2297554e399c2131b003537e1613109495af969d7c427da5bd2ae3dde5455"}


D=json.load(open(sys.argv[1],encoding='utf8'))
for k,h in EXPECTED.items():assert hashlib.sha256(json.dumps(D[k]['data'],sort_keys=True).encode()).hexdigest()==h
pages=[p for k in EXPECTED if int(k[:3])>=7 for p in D[k]['data']['pages']]
assert hashlib.sha256(json.dumps(pages,sort_keys=True).encode()).hexdigest()=='afe8aa27c5fcd366a90ea0fd437828624d6dc8459887f241aa706a4d2ebc3b1d'
ab="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
def get(obj):
    out=[]
    for p in obj['pages']:
        counts=np.zeros((2,29,29),int)
        prev=None;separator=False
        for r in p['text']:
            if r in ab:
                k=ab.index(r)
                if prev is not None:counts[int(separator),prev,k]+=1
                prev=k;separator=False
            elif r in '-.':separator=True
        out.append(counts)
    return np.array(out)
def models(T):
    marginal=(T.sum(0)+0.5)/(T.sum()+14.5)
    M=np.broadcast_to(marginal,T.shape)
    D=np.eye(29,dtype=bool)
    target=(np.trace(T)+.5)/(T.sum()+1)
    lo,hi=-24.,24.
    for i in range(100):
        t=(lo+hi)/2
        q=M*np.where(D,np.exp(t),1)
        q/=q.sum(1,keepdims=True)
        rate=np.sum(T.sum(1)*q.diagonal())/T.sum()
        if rate<target:lo=t
        else:hi=t
    den=T.sum(1,keepdims=True)+29
    return np.array([M,q,(T+29*M)/den,(T+29*q)/den]),np.exp(t)
ix=np.arange(29)
feature=[(ix[None,:]-ix[:,None])%29,(ix[None,:]+ix[:,None])%29]
def fit_features(T,D,features):
    rows=T.sum(1)
    prior=29*D*rows[:,None]/T.sum()
    augmented=T+prior
    target=[np.bincount(f.ravel(),augmented.ravel(),minlength=29) for f in features]
    r=augmented.sum(1)
    Q=D*r[:,None]
    for step in range(2000):
        old=Q.copy()
        for f,t in zip(features,target):
            obs=np.bincount(f.ravel(),Q.ravel(),minlength=29)
            Q*= (t/obs)[f]
        Q*=np.divide(r,Q.sum(1),out=np.ones(29),where=Q.sum(1)>0)[:,None]
        if np.max(np.abs(Q-old))<1e-9:break
    assert step<1999
    for f,t in zip(features,target):
        assert np.max(abs(np.bincount(f.ravel(),Q.ravel(),minlength=29)-t))<1e-5
    return np.divide(Q,r[:,None],out=D.copy(),where=r[:,None]>0)

sec={k:get(D[k]['data'])for k in EXPECTED if 7<=int(k[:3])<=15}
total=sum(a.sum((0,1))for a in sec.values())
print('full LP2 unsolved within-page pairs',total.sum(),'repeats',np.trace(total))
for k,test in sec.items():
    S=test.sum((0,1));T=total-S
    P,a=models(T);L=np.log(P)
    perpage=np.einsum('kij,pij->pk',L,test.sum(1))
    eligible=test.sum((1,2,3))>0
    sc=perpage.sum(0)/S.sum()
    D0=P[1]
    ff=[]
    for lab,fs in [('diff',[feature[0]]),('sum',[feature[1]]),('both',feature)]:
        Q=fit_features(T,D0,fs);v=(S*(np.log(Q)-np.log(D0))).sum()/S.sum()
        ff.append(round(v,7))
    print(k,'train',T.sum(),'test',S.sum(),'repeats',np.trace(S),'diag weight',round(a,6),'D-M, F-D, FD-D',np.round([sc[1]-sc[0],sc[2]-sc[1],sc[3]-sc[1]],7),'phase gains',ff,'FD-D pages',sum((perpage[:,3]>perpage[:,1])&eligible),sum(eligible))
    if k.startswith('014'):
        for i,label in enumerate(['within','across']):
            s=S # use separate separator class
            s=test[:,i].sum(0)
            gain=(s*(L[1]-L[0])).sum()/s.sum()
            print('014',label,'pairs',s.sum(),'repeats',np.trace(s),'D-M',gain)

