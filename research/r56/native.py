from PIL import Image
import numpy as np
for p in [0,1,2,3,4,5,6,7,54,55]:
 a=np.array(Image.open(f'r56/p{p}.jpg').convert('L'))<100;l=a[:,:576];r=a[:,1824:]
 z=l[::-1,::-1] if p<3 else l[:,::-1]
 print(p,'native-axis IoU',round((z&r).sum()/(z|r).sum(),6))
