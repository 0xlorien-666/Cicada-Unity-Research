exec(open('r73/profile.py').read().split('for y in range')[0])
raw=nd.shift(data['raw'],(0,13),order=1)
for y in [45,60,70,80,95,105,115,125,135,140,155,180,190]:
 print(y,'outline',[(i-108,j-109) for i,j in np.flatnonzero(np.diff(np.r_[0,(raw[y]>15)*1,0])).reshape(-1,2)],'density',[(i-108,int(U[y,i])) for i in find_peaks(U[y],prominence=2)[0]],'outer right',int(U[y,174:].max()))
