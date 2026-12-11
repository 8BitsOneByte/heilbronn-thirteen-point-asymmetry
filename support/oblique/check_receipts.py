"""Verify exact coverage of all tilt slabs and all seven singleton ranks."""
from argparse import ArgumentParser
from hashlib import sha256
from math import comb
from pathlib import Path
from fractions import Fraction as F
import json
home=Path(__file__).resolve().parent
def digest(path):return sha256(path.read_bytes()).hexdigest()
def cover(prefix,bins,scale,roles,tile):
    assert F(bins[0],scale)==F(3,40) and F(bins[-1],scale)==F(1,3)
    rows=[]
    for a,b in zip(bins,bins[1:]):
        strips=(b-a+tile-1)//tile if tile else 1
        expected=comb(6+roles,roles)*strips
        for f in range(7):
            name=f'{prefix}-{a}-{b}-{f}.json'
            v=json.loads((home/name).read_bytes())
            assert (v['p_lo'],v['p_hi'],v['fixed'])==(a,b,f) and v['charts']==expected
            assert v['open']==0 and v['nodes']>=v['charts'] and v['max_depth']>0
            if tile:assert v['roles']==roles and v['strips']==strips
            rows.append((name,v))
    return {'ranks_per_slab':7,'parameter_denominator':scale,'slab_boundaries':bins,
            'roles':roles,'max_strip_width':tile,'files':len(rows),'charts':sum(r['charts'] for _,r in rows),
            'nodes':sum(r['nodes'] for _,r in rows),'max_depth':max(r['max_depth'] for _,r in rows),
            'open':sum(r['open'] for _,r in rows),'file_hashes':{n:digest(home/n) for n,_ in rows}}
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--with-direct-projection',action='store_true')
    args=p.parse_args()
    a=[450,800,1200,1600,2000];b=[270,600,900,1200]
    rows={'height_three':cover('direct',a,6000,3,None),'height_six':cover('cover',a,6000,6,None),
          'projection_six':cover('tiled-6',b,3600,6,18)}
    if args.with_direct_projection:rows['projection_three']=cover('tiled-3',b,3600,3,18)
    result={'threshold':'53113/2000000','certified_tilt':'[3/40,1/3]',
            'source_hashes':{n:digest(home/n) for n in ('oblique_cover.cpp','triangle_bounds.hpp','projection_replay.cpp')},
            'covers':rows}
    print(json.dumps(result,indent=2))

