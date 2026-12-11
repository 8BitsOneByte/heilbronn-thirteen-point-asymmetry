"""Compare the 2007 public diagram's marked sites to the certified median optimizer."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import argparse,json
import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt, maximum_filter, label
def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('gif',type=Path)
    pa.add_argument('certificate',type=Path)
    args=pa.parse_args()
    im=np.asarray(Image.open(args.gif).convert('RGB'))
    black=(im==0).all(axis=2)
    dist=distance_transform_edt(black)
    components,count=label((dist==maximum_filter(dist,size=7))&(dist>2.5))
    dots=[]
    for i in range(1,count+1):
        yy,xx=np.where(components==i)
        assert len(xx)==1
        dots.append((int(xx[0]),int(yy[0])))
    assert len(dots)==13
    data=json.loads(args.certificate.read_text(encoding='utf-8'))
    r=dict(zip(data['coordinates'],map(F,data['rational_center'])))
    y=[r[f's{i}'] for i in range(6)]+[F(1)]
    d=[y[0],r['d1'],r['d2'],y[3],F(0),r['d5'],r['d6']]
    # The black base spans columns 3 through 230 at row 200. The apex is at row 3.
    assert np.where(black[200])[0][[0,-1]].tolist()==[3,230]
    assert np.where(black[:4])[0].tolist()==[3]
    points=[(F(233,2)+F(227,2)*z,3+197*h) for h,v in zip(y,d) for z in sorted({v,-v})]
    errors=[max(abs(x-X),abs(y-Y)) for (x,y),(X,Y) in zip(dots,points)]
    assert max(errors)<1
    cx,cy=(F(sum(v[j] for v in dots),len(dots)) for j in (0,1))
    center_separation=min(max(abs(cx-x),abs(cy-y)) for x,y in dots)
    assert center_separation==F(326,13)
    print(json.dumps({'source_sha256':sha256(args.gif.read_bytes()).hexdigest(),'width':im.shape[1],
                     'height':im.shape[0],'measured_xy':dots,'max_error_px_infinity':float(max(errors)),
                     'comparison':'13 of 13 markers within one pixel per coordinate of the certified rational center',
                     'mean_to_nearest_marker_px_infinity':str(center_separation),
                     'wayback_table':'https://web.archive.org/web/20071021091728/http://stetson.edu:80/~efriedma/heiltri/',
                     'wayback_figure':'https://web.archive.org/web/20100613010619id_/http://www2.stetson.edu/~efriedma/heiltri/ht13c.gif'},indent=2))
if __name__=='__main__':main()

