"""R44d fixed R44c GP ++ unknown magic sum metric on all eligible other physical LP2 pages."""
import re,json,hashlib,sys
from pathlib import Path
import numpy as np
D=json.loads(Path(sys.argv[1]).read_text())
H={'007_sign_post_cross':'73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73','008_spirals':'24475df7be0a4bc709001a4c2c1c15946193ab8a092082411b2d60bfc38c47dd','009_branches':'9d9aff83af1709fd19e9ce8d9987e64b562ce05f28eaae40089673e8b7771912','010_mobius':'e871f820d29a97a53e93aebcc4fa480c1b719c10eb2390ba02fb5b6303bd1667','011_mayfly':'a3271d054e1b57c578d78dae5cbb31980b08d2bf5ddf7241a3a81622ae4f9c3b','012_wing_tree':'c01bafac61ec72d3a99045d27e3ec219df9681012c1297a5a2090c73f83bbc28'
}
H.update({'013_cuneiform':'e2c92f4e2803b17b8ffcdb9ac4c0614f5c60230b37eb30089d1b278d6ed8b2da','014_spiral_branches':'fcf622f82d7a8bf3f8732349c465b03e87e2ec31d9edd06c19332f3f56c32a34','015_hollow':'2a01c34dd91f771f6f397bbe7474bf3b33174cec0258bc3eaf43b5795d068f82'})
for k,v in D.items():
    h=hashlib.sha256(json.dumps(v['data'],sort_keys=True).encode()).hexdigest();assert h==H[k];print('input',k,v['blob'],h)
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
P=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
I=np.eye(49,dtype=int);sym=[I[i]-I[48-i]for i in range(24)];Q=I.reshape(7,7,49);sums=list(Q.sum(1))+list(Q.sum(0))+[sum(Q[i,i]for i in range(7)),sum(Q[i,6-i]for i in range(7))]
rows=sym+[q-sums[0]for q in sums[1:]];piv={};sel=[]
for k,r in enumerate(rows):
    v=r.copy()%29
    for j,b in sorted(piv.items()):v=(v-v[j]*b)%29
    nz=np.flatnonzero(v)
    if len(nz):
        j=nz[0];piv[j]=v*pow(int(v[j]),-1,29)%29;sel.append(k)
K=np.array(rows)[sel];assert len(K)==32
def channel(x):
    a=x.reshape(-1,14,14)
    q=(a[:,:7,:7]+a[:,:7,7:][:,:,::-1]+a[:,7:,:7][:,::-1,:]+a[:,7:,7:][:,::-1,::-1])*22%29
    return q.reshape(-1,49)
def score(x):return np.sum(channel(x)@K.T%29==0,axis=1)
pages=[];X=[];obs33=None
for v in D.values():
    for p in v['data']['pages']:
        b=re.sub('<[^>]*>','',p['text']);x=np.array([P[A.index(c)]for c in b if c in A])
        if len(x)<196:continue
        if p['number']==33:
            obs33=x[:196];assert len(x)==196;continue
        pages.append((p['number'],len(x)));X.append(x[:196])
X=np.array(X);obs=score(X);assert int(score(obs33)[0])==5
q=channel(obs33)[0];rr=np.array(rows)@q%29
print('p33 fixed metric',score(obs33)[0],'selected zero constraint ids',[sel[j]for j,v in enumerate(K@q%29)if v==0],'all zeros mirror, sums',sum(rr[:24]==0),sum(rr[24:]==0))
print('p33 complete row/col/diag sum residues', (np.array(sums)@q%29).tolist())
print('heldout physical pages body length/score',[(p,n,int(s))for (p,n),s in zip(pages,obs)])
print('holdout n',len(obs),'observed mean',obs.mean(),'max',obs.max(),'scores>=5',sum(obs>=5))
rng=np.random.default_rng(4404);null=[]
for i in range(2000):
    y=X.copy()
    for r in y:
        r[:81]=rng.permutation(r[:81]);r[81:]=rng.permutation(r[81:])
    s=score(y);null.append([s.mean(),s.max(),sum(s>=5)])
null=np.array(null);print('mean upper',sum(null[:,0]>=obs.mean()),'/2000','null mean',null[:,0].mean(),'95',np.quantile(null[:,0],.95),'max>=5',sum(null[:,1]>=5),'expected pages>=5',null[:,2].mean())
