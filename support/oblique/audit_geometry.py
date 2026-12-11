"""Evaluate the comparison witness and generate rational positive controls for both covers."""
from fractions import Fraction as F
from itertools import combinations
from math import ceil,floor
from pathlib import Path
from random import Random
import argparse,json,subprocess

D=10**9
POINTS=[(83410416,0),(692485251,0),(163376238,162954734),(0,702376066),
        (257060955,742939044),(163376238,495053228),(487613837,246147201),
        (465969061,447481347),(782852486,217147513),(83410416,861411514),
        (0,383992224),(366963145,50063104),(897424238,50063104)]
def det(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])
def make(p,b,rng,arrangement='midpoints'):
    A=1+3*p*p
    def orbit(s,u):
        return ((s+p*(u+b))/A,abs(u-3*p*s+b)/A)
    def original(y,z):
        return y-p*z,3*p*y+z-b
    mid=[orbit(F(1,2),-F(1,2)),orbit(F(1,2),F(1,2)),orbit(1,0)]
    def legal(o):
        for z in {o[1],-o[1]}:
            s,u=original(o[0],z)
            if not abs(u)<=s<=1:return False
        return True
    if not all(map(legal,mid)) or any(d==0 for y,d in mid):return
    markers=[o for o in mid for _ in range(2)]
    if arrangement!='midpoints':
        ends=[b/(1+3*p),b/(4*p),(1+p-p*b)/(1+2*p-3*p*p),F(1)]
        if any(not ends[i]<mid[i][0]<ends[i+1] for i in range(3)):return
        lines=[lambda y:((1+3*p)*y-b)/(1-p),lambda y:((1-3*p)*y+b)/(1+p),lambda y:(1-y)/p]
        markers=[]
        for i,(y,_) in enumerate(mid):
            for j in (0,1):
                v=ends[i+j]
                if arrangement!='junctions' or i+j in (0,3):
                    v=y+(v-y)*F(rng.randrange(2,11),13)
                markers.append((v,lines[i](v)))
    if any(not legal(v) or v[1]<=0 for v in markers):return
    slots=list(dict.fromkeys(markers))
    for i in range(7-len(slots)):
        for _ in range(1000):
            trial=(F(rng.randrange(5,97),101), F(0) if i==0 else F(rng.randrange(3,95),103))
            if legal(trial) and all(trial[0]!=y for y,d in slots):
                slots.append(trial);break
        else:return
    slots.sort()
    mp=[slots.index(o) for o in markers]
    assert mp==sorted(mp)
    points=[original(y,z) for y,d in slots for z in {d,-d}]
    val=min(abs(det(a,b,c))/2 for a,b,c in combinations(points,3))
    if val<=0:return
    f=next(i for i,(y,d) in enumerate(slots) if d==0)
    x=[A*y-p*b for y,d in slots]
    v=[A*d for y,d in slots]
    assert all(0<=w<=2 for w in x+v)
    assert all(0<=y<=1 and 0<=d<=y for y,d in slots)
    pv=[(x[i],z) for i in range(7) for z in {v[i],-v[i]}]
    assert min(abs(det(a,b,c))/(2*A) for a,b,c in combinations(pv,3))==val
    return f,mp,val,slots,x,v

def main():
    opt=argparse.ArgumentParser()
    opt.add_argument('--program',type=Path)
    args=opt.parse_args()
    assert len(POINTS)==len(set(POINTS))==13 and all(min(a,b)>=0 and a+b<=D for a,b in POINTS)
    vals=[(abs(det(POINTS[i],POINTS[j],POINTS[k])),(i,j,k)) for i,j,k in combinations(range(13),3)]
    low,ids=min(vals)
    assert len(vals)==286 and low==26556528466255127 and F(low,D*D)>F(53113,2000000)
    assert F('0.02605825272416')*(1+3*F(3,40)**2)<F(53113,2000000)
    rng=Random(131211)
    cases=[]
    for p in [F(3,40),F(99,997),F(1,7),F(2,11),F(13,61),F(5,19),F(8,27),F(1,3)]:
        for arrangement in ('midpoints','distinct','junctions'):
            count=0
            for t in rng.sample(range(-299,1000),1299):
                b=F(t,997)
                case=make(p,b,rng,arrangement)
                if case and case[2]>F(1,10**10):
                    cases.append((p,b,case));count+=1
                    if count==4:break
            assert count==4
    def encode(vals):
        return ' '.join(f'{floor(v)} {ceil(v)}' for v in vals)
    fixture=[]
    for p,b,(f,labels,val,slots,x,v) in cases:
        A=1+3*p*p
        for mode,G,K in ((1,600000,6000),(2,360000,3600)):
            t=floor(val*G**2*(1/A if mode==1 else A))
            assert t>0
            coord=([y for y,d in slots]+[d for y,d in slots]) if mode==1 else x+v
            row=[mode,f,*labels,t]
            fixture.append(' '.join(map(str,row))+' '+encode([p*K,(b+(mode==2))*G]+[u*G for u in coord]))
    result={'denominator':D,'triangles':len(vals),'minimum_numerator':low,'indices_zero_based':ids,
            'strict_cutoff':'53113/2000000','positive_layouts':len(cases),'chart_encodings':len(fixture)}
    if args.program:
        test=subprocess.run([str(args.program.resolve())],input='\n'.join(fixture)+'\n',
                            capture_output=True,text=True,check=True)
        result['contractor_check']=test.stdout.strip()
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()

