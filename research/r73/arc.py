exec(open('r73/profile.py').read().split('for y in range')[0])
theta=np.arange(-105,106)
def arc(z,r,y=142):
 t=np.deg2rad(theta)
 return nd.map_coordinates(z,[y-r*np.cos(t),108+r*np.sin(t)],order=1)
def marks(z,r,p=.10,y=142):
 a=arc(z,r,y);return theta[find_peaks(a,prominence=a.max()*p,distance=9)[0]]
for r in range(40,126,5):
 print(r,*[marks(z,r).tolist() for z in (U,V,W)])
