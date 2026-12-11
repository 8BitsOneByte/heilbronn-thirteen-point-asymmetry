"""Exact local certificate near a cyclically symmetric 13-point enclosure."""
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sympy as sp
from verify import exact,integer_check


def system():
    integers=list(map(int,Path("rotation-box.txt").read_text().split()))
    den,rad,*rest=integers
    x=sp.symbols("x0:9")
    center=[sp.Rational(v,den) for v in rest]+[sp.Rational("0.02456426")]
    sub=dict(zip(x,center))
    p=[]
    for i in range(4):
        a,b=x[2*i:2*i+2]
        p.extend([(a,b),(1-a-b,a),(b,1-a-b)])
    p.append((sp.Rational(1,3),sp.Rational(1,3)))
    polys=[];triples=[]
    for i,j,k in combinations(range(13),3):
        (a,b),(u,v),(h,l)=[p[z] for z in (i,j,k)]
        ar=((u-a)*(l-b)-(v-b)*(h-a))
        sample=ar.subs(sub)
        if abs(abs(sample)-center[-1])>sp.Rational(1,1000000):continue
        signed=(sp.sign(sample)*ar-x[-1]).expand()
        if signed not in polys:polys.append(signed);triples.append((i,j,k,int(sp.sign(sample))))
    assert len(polys)==7
    polys+= [x[1],x[3]]
    return x,sp.Matrix(polys),sp.Matrix(center),sp.Rational(rad,den),triples,p


def inorm(m):
    return max(sum(abs(z) for z in m.row(i)) for i in range(m.rows))


def entry(v):return str(v)
def decimal(v,n=16):return str(sp.N(v,n))


def certify():
    x,f,c,r,triples,points=system()
    jac=f.jacobian(x)
    # Round an approximate Newton root. Its accuracy is certified below.
    approx=sp.nsolve(list(f),list(x),list(c),prec=65,tol=sp.Rational(1,10**57))
    scale=10**40
    w=sp.Matrix([sp.Rational(round(v*scale),scale) for v in approx])
    at=dict(zip(x,w))
    A=jac.subs(at)
    Y=A.inv()
    # All Jacobian entries are affine. For an infinity-radius R about w,
    # the Jacobian remainder is bounded entrywise by R*S. The objective
    # variable has no effect on the Jacobian.
    S=sp.zeros(9)
    for k in range(8):S+=jac.diff(x[k]).applyfunc(abs)
    residual=max(abs(z) for z in Y*f.subs(at))
    E=Y.applyfunc(abs)*S
    small=sp.Rational(1,10**35)
    contraction=inorm(E)*small
    assert contraction<1 and residual+contraction*small<small
    # Banach gives a unique root within small of w. Even the reflected
    # square boxes map to within twice the radius of the canonical center.
    radius=2*r+max(abs(c[i]-w[i]) for i in range(8))+small
    assert 16*radius+32*radius**2 < w[-1]-small
    last=Y[-1,:]
    # Last row of (A+H)^(-1) = last row of (I+YH)^(-1)Y.
    # A componentwise geometric-series bound retains the sign of small entries.
    M=radius*E
    assert inorm(M)<1
    err=(sp.eye(9)-M).inv()*M*Y.applyfunc(abs)
    upper=[last[j]+err[-1,j] for j in range(9)]
    assert max(upper)<0, [decimal(v) for v in upper]
    # Verify inactive triangles and outer-domain inequalities at the root.
    # A coordinate error small in a representative gives <=2*small in any image,
    # changing an area by no more than 16*small+32*small^2.
    data=[(p[0].subs(at),p[1].subs(at)) for p in points]
    rational=[(F(a),F(b)) for a,b in data]
    vals=exact(rational)
    assert vals[0][0]==integer_check(rational)
    assert set(rational)=={(1-a-b,a) for a,b in rational}
    open_gap=sp.Rational(1,10**8)
    active=0
    for i,j,k in combinations(range(13),3):
        (a,b),(u,v),(h,l)=[points[z] for z in (i,j,k)]
        de=((u-a)*(l-b)-(v-b)*(h-a))
        z=de.subs(at)
        if abs(abs(z)-w[-1])<open_gap:
            assert (sp.sign(z)*de-x[-1]).expand() in list(f[:7,:])
            active+=1
        else:assert abs(z)-w[-1]>16*small+32*small**2+small
    assert active==21
    for i in range(4):
        a,b=w[2*i:2*i+2,:]
        assert a>small and 1-a-b>2*small
        if i>=2:assert b>small
    assert w[-1]-small>sp.Rational(98257,4000000)
    value=integer_check(rational)
    Path("rotation-witness.json").write_text(json.dumps({
        "points":[[str(a),str(b)] for a,b in rational],"value":{"fraction":str(value)},
        "group":"C3","description":"Four rational orbits and the exact centroid."},indent=2))
    result={"signed_active_triples":triples,"root_center":[entry(v) for v in w],
            "root_radius":entry(small),"root_decimal":decimal(w[-1],38),
            "box_radius":entry(r),"jacobian_variation_norm_upper":decimal(inorm(M),10),
            "inverse_last_row_upper":[decimal(v,12) for v in upper],
            "newton_residual_upper":decimal(residual,10),"achieved":str(value),"active_count":active}
    Path("rotation-local.json").write_text(json.dumps(result,indent=2))
    return result


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
