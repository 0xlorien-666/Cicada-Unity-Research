import collections,math
A='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwx'
tok=[];per={}
for p in ('p66','p67','p68'):
    t=open(p+'.txt').read().split(); per[p]=len(t); tok+=t
print('counts',per,'total',len(tok))
print('first chars',sorted(collections.Counter(x[0] for x in tok).items()))
sc=set(x[1] for x in tok); print('second chars used',len(sc),''.join(sorted(sc,key=A.index)))
print('second chars never used',''.join(c for c in A if c not in sc))
for name,al in (('base60 I/l both',A),):
    v=[al.index(x[0])*60+al.index(x[1]) for x in tok]
    print(name,'min',min(v),'max',max(v),'distinct',len(set(v)))
    c=collections.Counter(v); print('repeats',sum(1 for k in c if c[k]>1), 'most',c.most_common(5))
    H=-sum(n/len(v)*math.log2(n/len(v)) for n in c.values()); print('entropy bits',round(H,2))
    print('mean',sum(v)/len(v),'(uniform bytes 127.5)')
    print('values >255:',[x for x in tok if A.index(x[0])*60+A.index(x[1])>255])
    open('bytes.txt','w').write(' '.join(map(str,v)))
