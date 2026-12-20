exec(open('r57/study.py').read().split('def gaps')[0])
from scipy.signal import find_peaks
def cells(im,py,px):
 y,x=[np.rint(np.arange(217)*400/72+p).astype(int).clip(0,1200) for p in (py,px)]
 return np.array([[np.median(im[i+1:j-1,k+1:l-1]) for k,l in zip(x,x[1:])] for i,j in zip(y,y[1:])])
def recon(t):
 return nd.binary_fill_holes(nd.binary_closing(b>t,iterations=3))*255.
def axis(im):
 return np.mean([np.mean(np.where(r>r.max()/2)[0]) for r in im[155:181]])
u=cells(a,-1.29,-2.007);v=cells(recon(15),-.22,-2.55)
np.savez('r73/tree.npz',u=u,v=v,v30=cells(recon(30),-.22,-2.55),raw=cells(b,-.22,-2.55))
