exec(open('r73/tree.py').read().split('u=cells')[0])
data=np.load('r73/tree.npz')
def prepare(im,s):
 z=nd.gaussian_filter(im,s);x=axis(im);print('axis',x)
 return nd.shift(z,(0,108-x),order=1)
def peaks(r,h=.14):
 return (find_peaks(r,prominence=h*r.max(),distance=13)[0]-108).tolist()
U,V,W=[prepare(data[k],g) for k,g in [('u',2),('v',6),('v30',6)]]
for y in range(25,195,5):
 print(y,*[peaks(z[y]) for z in [U,V,W]])
