exec(open('r67/check.py').read().split('for s in [S')[0])
par=[.22321626,1.41906456,-.57857209,-1.43486288,1.01877748,-2.73145705]
v=sample(par,Y,X,S[0]);pred=v>z+.5
for i in range(220,262,5):
 k=(Y>=i)&(Y<i+5)
 for q in [k&m,k&pred&~m]:
  xx=X[q];print(i,len(xx),(xx.min(),xx.max()) if len(xx) else '-')
print('all but tail',stats(Y<240,pred))
for i in [0,1,2,3]:
 print('copy',i,stats(~L,sample(par,Y,X,S[i])>z+.5))
print('examples',list(zip(*np.where(m&pred&~L)))[:8])
