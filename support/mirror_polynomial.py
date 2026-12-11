"""Eliminate the sharp mirror contacts after fixing the first and last heights."""
from pathlib import Path
import json
import sys
import sympy as sp

B,Q,T=sp.symbols('B Q T')


def rational_chart():
    from sympy.polys.fields import field
    _,b,q=field('B,Q',sp.QQ)
    divisors=[]
    def solve(a1,b1,c1,a2,b2,c2):
        det=a1*b2-a2*b1
        divisors.append(det)
        return (c1*b2-c2*b1)/det,(a1*c2-a2*c1)/det
    # In these coordinates the first pair is (0,+/-1), the final pair
    # is (1,+/-q), and the second interior pair is (b,+/-bq).
    m=1-b
    e=(2*b+m/q)/(1+b)
    a,u=solve(b*q-1,-b,-1,b*q,e-b,b*q*e-m)
    f,w=solve(1-u,a,m+a,b*q+u,a-b,a*(b*q+u)+(b-a)*u-m)
    c,v=solve(w,f-e,e*w-m,q,1-e,e*q+m)
    f1=2*w*(f-e)-m
    f2=(c-a)*(w-u)-(f-a)*(v-u)+m
    value=m*c*(v-1)/(2*(v-1+c)**2)
    return [p.as_expr() for p in (e,a,u,f,w,c,v)],f1.as_expr(),f2.as_expr(),value.as_expr(),[p.as_expr() for p in divisors]


def test_value(p,b,q):return float(p.subs({B:b,Q:q}).evalf(24))


def select(p,b,q):
    factors=sp.factor_list(sp.fraction(p)[0])[1]
    selected=[f for f,_ in factors if abs(test_value(f,b,q))<1e-15]
    assert len(selected)==1,[(sp.degree(f,B),sp.degree(f,Q),test_value(f,b,q)) for f,_ in factors]
    return selected[0]


if __name__=='__main__':
    data=json.loads(Path('mirror-local-exact.json').read_text())
    x=list(map(sp.Rational,data['rational_center']))
    b=(x[2]-x[0])/(1-x[0]);q=x[9]/x[0]
    parts,f1,f2,value,divisors=rational_chart()
    print('intrinsic coordinates',float(b),float(q), 'height',test_value(value,b,q),flush=True)
    assert abs(test_value(f1,b,q))<1e-20 and abs(test_value(f2,b,q))<1e-20
    F=select(f1,b,q);G=select(f2,b,q)
    print('degrees',[(sp.degree(p,B),sp.degree(p,Q)) for p in (F,G)],flush=True)
    # The subresultant of degree one recovers Q as a rational function of B
    # on a simple irreducible branch of the resultant.
    interpolate='--interpolate' in sys.argv
    if interpolate:
        from mirror_resultants import samples
        res,ll,rr=samples(F,G,B,Q)
        last=res.as_expr()
        lin=sp.Poly(ll.as_expr()+Q*rr.as_expr(),Q)
    else:
        subs=sp.subresultants(F,G,Q)
        last=subs[-1]
    assert not last.has(Q)
    print('factoring B-resultant of degree',sp.degree(last,B),flush=True)
    resultant_factors=[h for h,_ in sp.factor_list(last)[1]]
    eps=sp.Rational(1,10**35)
    cand=[sp.Poly(f,B) for f in resultant_factors if sp.Poly(f,B).count_roots(b-eps,b+eps)]
    assert len(cand)==1
    P=cand[0].monic()
    print('B degree',P.degree(),flush=True)
    def mod(a):return sp.Poly(a,B,domain=sp.QQ).rem(P)
    def div(a,d):return (a*d.invert(P)).rem(P)
    if not interpolate:
        lin=sp.Poly(subs[-2],Q)
    assert lin.degree()==1 and mod(lin.nth(1)).gcd(P).degree()==0
    qq=div(-mod(lin.nth(0)),mod(lin.nth(1)))
    print('recovered Q modulo B',flush=True)
    def lift(f):
        num,den=sp.fraction(f)
        def evalp(p):
            out=mod(0)
            for v in sp.Poly(p,Q).all_coeffs():out=(out*qq+mod(v)).rem(P)
            return out
        return div(evalp(num),evalp(den))
    assert lift(F).is_zero and lift(G).is_zero
    V=lift(value)
    print('recovered area modulo B',flush=True)
    from mirror_resultants import characteristic
    minpoly=characteristic(P,V,T).clear_denoms()[1].primitive()[1]
    factors=sp.factor_list(minpoly.as_expr())[1]
    assert len(factors)==1
    poly=sp.Poly(factors[0][0],T)
    lo=sp.Rational('0.02605825272415');hi=sp.Rational('0.02605825272416')
    assert poly.is_irreducible and poly.count_roots(lo,hi)==1
    # Exact interval evaluation identifies the branch and clears every denominator.
    def interval(poly,box,var):
        lower=upper=sp.S.Zero
        for c in sp.Poly(poly,var).all_coeffs():
            vals=[v*z for v in (lower,upper) for z in box]
            lower,upper=min(vals)+c,max(vals)+c
        return lower,upper
    def rect(poly):
        out=(sp.S.Zero,sp.S.Zero)
        for coeff in sp.Poly(poly,Q).all_coeffs():
            products=[v*z for v in out for z in (q-eps,q+eps)]
            a,c=interval(coeff,(b-eps,b+eps),B);out=(min(products)+a,max(products)+c)
        return out
    def nonzero(p):
        l,r=rect(p);return l>0 or r<0
    assert all(nonzero(sp.fraction(p)[1]) for p in [*parts,f1,f2,value])
    assert all(nonzero(p) for z,selected in [(f1,F),(f2,G)] for p,_ in sp.factor_list(sp.fraction(z)[0])[1] if p!=selected)
    assert all(nonzero(sp.fraction(p)[0]) and nonzero(sp.fraction(p)[1]) for p in divisors)
    root_err=sp.Rational(data['radius'])
    def ratio(nlo,nhi,dlo,dhi):
        assert dlo>0
        return nlo/dhi,nhi/dlo
    bl,bh=ratio(x[2]-x[0]-2*root_err,x[2]-x[0]+2*root_err,1-x[0]-root_err,1-x[0]+root_err)
    ql,qh=ratio(x[9]-root_err,x[9]+root_err,x[0]-root_err,x[0]+root_err)
    assert b-eps<bl<=bh<b+eps and q-eps<ql<=qh<q+eps and lo<x[-1]-root_err<x[-1]+root_err<hi
    report={'degree':poly.degree(),'polynomial':str(poly.as_expr()),'interval':[str(lo),str(hi)],
            'intrinsic_B_polynomial':str(P.clear_denoms()[1].primitive()[1].as_expr()),
            'intrinsic_Q_linear_mod_B':str(qq.as_expr()),'area_mod_B':str(V.as_expr()),
            'reduced_equations':[str(F),str(G)]}
    Path('mirror-polynomial-exact.json').write_text(json.dumps(report,indent=2))
    print('minimal polynomial degree',poly.degree(),str(poly.as_expr())[:240],flush=True)
