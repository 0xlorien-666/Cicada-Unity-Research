"""R38 cross-section transition prediction. Supply pinned section JSONs as two arguments."""
import json, hashlib, sys
import numpy as np
ab="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
def get(path,digest):
    obj=json.load(open(path,encoding='utf-8'))
    assert hashlib.sha256(json.dumps(obj,sort_keys=True).encode()).hexdigest()==digest
    out=[]
    for p in obj["pages"]:
        counts=np.zeros((2,29,29),int)
        prev=None; separator=False
        for r in p["text"]:
            if r in ab:
                k=ab.index(r)
                if prev is not None:counts[int(separator),prev,k]+=1
                prev=k;separator=False
            elif r in "-.":separator=True
        out.append(counts)
    return np.array(out)
R=get(sys.argv[1],"9d9aff83af1709fd19e9ce8d9987e64b562ce05f28eaae40089673e8b7771912")
C=get(sys.argv[2],"e2c92f4e2803b17b8ffcdb9ac4c0614f5c60230b37eb30089d1b278d6ed8b2da")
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
for name,train,test in [('Roots -> Cuneiform',R,C),('Cuneiform -> Roots',C,R)]:
    T=train.sum((0,1)); S=test.sum((0,1))
    P,a=models(T);L=np.log(P)
    perpage=np.einsum('kij,pij->pk',L,test.sum(1))
    scores=perpage.sum(0)/S.sum()
    print(name,'train pairs',T.sum(),'test pairs',S.sum(),'diags',np.trace(T),np.trace(S),'diagonal weight',round(a,4))
    print('scores M D F FD',np.round(scores,6),'full minus diagonal',np.round(scores[2:]-scores[1],6))
    print('page FD-D wins',sum(perpage[:,3]>perpage[:,1]),'of',len(test))
    for k,subset in enumerate(['within','across']):
        s=test[:,k].sum(0)
        sc=(L*s).sum((1,2))/s.sum()
        print(subset,s.sum(),'diagonals',np.trace(s),'scores',np.round(sc,6),'FD-D',round(sc[3]-sc[1],6))

# Lower-dimensional difference/sum feature models (frozen follow-up plan).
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
for name,train,test in [('Roots -> Cuneiform',R,C),('Cuneiform -> Roots',C,R)]:
    T=train.sum((0,1)); S=test.sum((0,1))
    D=models(T)[0][1]
    S0=(S*np.log(D)).sum()/S.sum()
    for label,fs in [('difference',[feature[0]]),('sum',[feature[1]]),('both',feature)]:
        Q=fit_features(T,D,fs)
        gain=np.log(Q)-np.log(D)
        page=np.einsum('ij,pij->p',gain,test.sum(1))
        print(name,label,'gain',round(page.sum()/S.sum(),6),'page wins',sum(page>0),'of',len(page))
