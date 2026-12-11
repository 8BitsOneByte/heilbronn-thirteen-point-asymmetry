"""Verify the degree-32 algebraic witness without recomputing a resultant."""
from fractions import Fraction as F
from math import gcd,lcm
from pathlib import Path
import json
import sympy as sp
from mirror_polynomial import rational_chart,B,Q,T


class Number:
    """Power basis for the algebraic integer LC(P)*B, with one denominator."""
    modulus=()
    def __init__(self,c=0,d=1):
        if isinstance(c,(int,sp.Integer)):c=[int(c)]
        c=list(map(int,c));degree=len(self.modulus)
        while len(c)>degree:
            top=c.pop();offset=len(c)-degree
            if top:
                for i,v in enumerate(self.modulus):c[offset+i]-=top*v
        while c and c[-1]==0:c.pop()
        f=gcd(d,*c);self.c=tuple(v//f for v in c);self.d=d//f
    def __add__(a,b):
        if not isinstance(b,Number):b=Number(b)
        d=lcm(a.d,b.d);r=[0]*max(len(a.c),len(b.c))
        for v,k in ((a,d//a.d),(b,d//b.d)):
            for i,x in enumerate(v.c):r[i]+=x*k
        return Number(r,d)
    def __neg__(a):return Number([-v for v in a.c],a.d)
    def __sub__(a,b):return a+(-b)
    def __mul__(a,b):
        if not isinstance(b,Number):b=Number(b)
        if not a.c or not b.c:return Number(0)
        r=[0]*(len(a.c)+len(b.c)-1)
        for i,x in enumerate(a.c):
            for j,y in enumerate(b.c):r[i+j]+=x*y
        return Number(r,a.d*b.d)
    def __eq__(a,b):
        if not isinstance(b,Number):b=Number(b)
        return a.c==b.c and a.d==b.d
    __radd__=__add__
    __rmul__=__mul__


def interval_mult(a,b):
    vals=[x*y for x in a for y in b];return min(vals),max(vals)


def uni_interval(poly,variable,interval):
    out=(F(0),F(0))
    for a in sp.Poly(poly,variable).all_coeffs():
        lo,hi=interval_mult(out,interval)
        out=(lo+F(a),hi+F(a))
    return out


def evaluate_interval(expr,xb,xq):
    def polynomial(p):
        out=(F(0),F(0))
        for c in sp.Poly(p,Q).all_coeffs():
            lo,hi=interval_mult(out,xq);cl,ch=uni_interval(c,B,xb);out=lo+cl,hi+ch
        return out
    u,v=sp.fraction(expr);a,b=polynomial(v)
    assert a*b>0
    return interval_mult(polynomial(u),(1/b,1/a))


def audit():
    data=json.loads(Path('mirror-polynomial-exact.json').read_text())
    root=json.loads(Path('mirror-local-exact.json').read_text())
    P=sp.Poly(sp.sympify(data['intrinsic_B_polynomial']),B)
    Y=sp.Poly(sp.sympify(data['polynomial']),T);lo,hi=map(F,data['interval'])
    qp=sp.sympify(data['intrinsic_Q_linear_mod_B']);vp=sp.sympify(data['area_mod_B'])
    n=P.degree();a=int(P.LC())
    assert P.is_irreducible and n==32 and Y.degree()==32 and Y.is_irreducible
    assert Y.count_roots(sp.Rational(lo),sp.Rational(hi))==1
    Number.modulus=tuple(int(P.nth(i))*a**(n-1-i) for i in range(n))
    def from_b(p):
        po=sp.Poly(p,B)
        coeff=[F(po.nth(i))/a**i for i in range(po.degree()+1)] if p!=0 else []
        den=lcm(*(c.denominator for c in coeff))
        return Number([int(c*den) for c in coeff],den)
    q=from_b(qp);v=from_b(vp);b=Number([0,1],a)
    def ev(p):
        out=Number(0)
        for c in sp.Poly(p,Q).all_coeffs():out=out*q+from_b(c)
        return out
    check=Number(0)
    for c in Y.all_coeffs():check=check*v+int(c)
    assert check==0
    parts,_,_,_,_=rational_chart()
    paired=[tuple(ev(c) for c in sp.fraction(p)) for p in parts]
    assert all(d!=0 for _,d in paired)
    common=Number(1)
    for _,d in paired:common=common*d
    nums=[]
    for i,(ni,di) in enumerate(paired):
        z=ni
        for j,(_,dj) in enumerate(paired):
            if i!=j:z=z*dj
        nums.append(z)
    e,a1,u,f,w,c,v3=nums
    h=[Number(0),a1,b*common,c,e,f,common]
    d=[common,u,b*q*common,v3,Number(0),w,q*common]
    scaled=(Number(1)-b)*common*common
    for _,trip in root['active']:
        (i,j,k)=[(h[ix],sign*d[ix]) for ix,sign in trip]
        det=(j[0]-i[0])*(k[1]-i[1])-(k[0]-i[0])*(j[1]-i[1])
        assert det==scaled or det==(-scaled)
    denom=v3-common+c
    assert denom!=0 and 2*v*denom*denom==(Number(1)-b)*c*(v3-common)
    # Select the real embedding and place its actual geometry in the certified local box.
    center=list(map(F,root['rational_center']))
    guess=(center[2]-center[0])/(1-center[0])
    left,right=guess-F(1,10**34),guess+F(1,10**34)
    coeff=list(map(int,P.all_coeffs()))
    def sign(x):
        z=0;power=1
        for t in coeff:z=z*x.numerator+t*power;power*=x.denominator
        return (z>0)-(z<0)
    s=sign(left);assert s*sign(right)<0
    for _ in range(650):
        m=(left+right)/2
        if sign(m)==s:left=m
        else:right=m
    xb=(left,right);xq=uni_interval(qp,B,xb);xt=uni_interval(vp,B,xb)
    assert lo<xt[0]<=xt[1]<hi
    er,ar,ur,fr,wr,cr,vr=[evaluate_interval(p,xb,xq) for p in parts]
    hden=(vr[0]-1+cr[0],vr[1]-1+cr[1]);assert hden[0]>0
    s0=interval_mult(cr,(1/hden[1],1/hden[0]));scale=(1-s0[1],1-s0[0])
    def height(z):
        v=interval_mult(scale,z);return s0[0]+v[0],s0[1]+v[1]
    coords=[s0,height(ar),height(xb),height(cr),height(er),height(fr),
            interval_mult(s0,ur),interval_mult(s0,interval_mult(xb,xq)),
            interval_mult(s0,wr),interval_mult(s0,xq)]
    seeds=list(map(F,['.16381821','.38804328','.68186379','.79876975','.89229063','.92381738',
                      '.29077000','.22469591','.82654410','.36268359']))
    assert all(z-F(18,10**6)<l<=h<z+F(18,10**6) for z,(l,h) in zip(seeds,coords))
    return dict(degree=Y.degree(),contact_equations=len(root['active']),root_in_local_box=True,
                isolating_interval=data['interval'],area_polynomial_vanishes=True)


if __name__=='__main__':
    ans=audit();print(ans)
    Path('mirror-value-audit.json').write_text(json.dumps(ans,indent=2))
