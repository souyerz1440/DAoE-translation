import pypdf,glob,sys,os
import numpy as np
from PIL import Image
fn=glob.glob('Design and analysis*.pdf')[0]
r=pypdf.PdfReader(fn)
os.makedirs('_out/pg',exist_ok=True)
for a in sys.argv[1:]:
    p=r.pages[int(a)-1]
    for k,im in enumerate(p.images):
        arr=np.array(im.image)
        if arr.max()<=1: arr=arr*255
        if arr.mean()<128: arr=255-arr
        Image.fromarray(arr.astype('uint8')).save(f'_out/pg/p{a}_{k}.png'); print(a,arr.mean())
