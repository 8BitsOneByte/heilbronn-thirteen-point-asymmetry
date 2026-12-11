"""Exact rational existence and uniqueness certificate on the normalized mirror face."""
from itertools import combinations
from pathlib import Path
import json
import sympy as sp


def equations():
    x=sp.symbols('s0:6')+sp.symbols('d1 d2 d5 d6')
    t=sp.Symbol('t');v=(*x,t)
    h=[*x[:6],1];d=[x[0],x[6],x[7],x[3],0,x[8],x[9]]
    s0=list(map(sp.Rational,('0.16381821','0.38804328','0.68186379','0.79876975','0.89229063','0.92381738',
                             '0.29077000','0.22469591','0.82654410','0.36268359','0.02605825')))
    points=[(h[i],sg*d[i],i,sg) for i in range(7) for sg in ([0] if i==4 else [1,-1])]
    vals={}
    for a,b,c in combinations(points,3):
        q=sp.expand(((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))/2)
        if -q in vals or q in vals:continue
        sign=sp.sign(q.subs(dict(zip(v,s0))))
        vals[sign*q]=[str(q*sign),[list(z[2:]) for z in (a,b,c)]]
    sub=dict(zip(v,s0))
    active=[p for p in vals if abs(p.subs(sub)-s0[-1])<sp.Rational(1,10**7)]
    assert len(active)==len(v)
    return v,s0,active,vals


def certify():
    v,s0,active,vals=equations();x=v[:-1];t=v[-1]
    f=sp.Matrix([q-t for q in active]);j=f.jacobian(v)
    w=sp.Matrix(s0);scale=10**50
    for _ in range(4):
        at=dict(zip(v,w))
        w=(w-j.subs(at).inv()*f.subs(at)).applyfunc(lambda a:sp.Rational(round(a*scale),scale))
    at=dict(zip(v,w));inv=j.subs(at).inv()
    M=sum((j.diff(z).applyfunc(abs) for z in x),sp.zeros(len(v)))
    def norm(a):return max(sum(abs(k) for k in a.row(i)) for i in range(a.rows))
    eps=sp.Rational(1,10**42)
    assert norm(inv*f.subs(at))+norm(inv.applyfunc(abs)*M)*eps**2<eps
    assert norm(inv.applyfunc(abs)*M)*eps<1
    def variation(p,r):
        return sum(abs(p.diff(z).subs(at))*r for z in x)+sum(abs(p.diff(z,h))*r**2/2 for z in x for h in x)
    local_rad=sp.Rational(18,10**6)
    rho=local_rad+max(abs(a-b) for a,b in zip(w[:-1],s0))+eps
    delta=rho*inv.applyfunc(abs)*M
    assert norm(delta)<1
    inv_error=(sp.eye(len(v))-delta).inv()*delta*inv.applyfunc(abs)
    bound=[inv[-1,i]+inv_error[-1,i] for i in range(len(v))]
    print('max inverse-row upper:',float(max(bound)),flush=True)
    assert max(bound)<0
    for p in active:assert p.subs(at)>variation(p,rho)
    for p in vals:
        if p not in active:assert p.subs(at)-w[-1]>variation(p,eps)+eps
    assert w[-1]-eps>sp.Rational('0.02605825')
    h=[*w[:6],sp.S.One];d=[h[0],w[6],w[7],h[3],sp.S.Zero,w[8],w[9]]
    assert all(h[i]+2*eps<h[i+1] for i in range(6)) and h[0]>eps
    assert all(eps<d[i]<h[i]-2*eps for i in (1,2,5,6))
    return {'coordinates':[str(z) for z in v],'rational_center':[str(z) for z in w],
            'radius':str(eps),'area':str(w[-1].evalf(37)),'active':[vals[p] for p in active],
            'local_coordinate_radius':str(local_rad),'inverse_row_upper':[float(z) for z in bound],
            'distinct_signed_areas':len(vals)}


if __name__=='__main__':
    result=certify();print(result['area'])
    Path('mirror-local-exact.json').write_text(json.dumps(result,indent=2))
