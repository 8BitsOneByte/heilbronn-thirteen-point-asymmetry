"""Eliminate the six free coordinates from the seven cyclic contact equations."""
import json
from pathlib import Path
import sympy as s
from rotation_local import system


def eliminate():
    x,f,c,_,_,_=system()
    a,b,u,v,h,k,t=(x[j] for j in (0,2,4,5,6,7,8))
    eq=[z.subs({x[1]:0,x[3]:0}) for z in f[:7,:]]
    # Solve the third and second contact equations, the first/fourth
    # linear pair, and finally the sixth equation.
    val_b=s.solve(eq[2],b)[0]
    val_k=s.cancel(s.solve(eq[1],k)[0].subs(b,val_b))
    uv=s.solve([eq[0],eq[3]],[u,v])
    sub={b:val_b,k:val_k,**uv}
    val_h=s.cancel(s.solve(eq[5],h)[0].subs(sub,simultaneous=True))
    sub[h]=val_h
    roots=json.loads(Path("rotation-local.json").read_text())
    vals=[s.Rational(z) for z in roots["root_center"]]
    eps=s.Rational(roots["root_radius"])
    # A multivariate polynomial on the isolating box is evaluated by
    # translating to the center and summing absolute nonconstant terms.
    for expr in sub.values():
        den=s.cancel(expr).as_numer_denom()[1]
        shifted=s.Poly(den.subs({a:a+vals[0],t:t+vals[-1]},simultaneous=True),a,t)
        const=shifted.coeff_monomial(1)
        remainder=sum(abs(coeff)*eps**sum(m) for m,coeff in shifted.terms() if sum(m))
        assert abs(const)>remainder
    for j in [0,1,2,3,5]:
        assert s.cancel(eq[j].subs(sub,simultaneous=True))==0
    polys=[s.cancel(eq[j].subs(sub,simultaneous=True)).as_numer_denom()[0] for j in [4,6]]
    result=s.resultant(*polys,a)
    low,high=vals[-1]-eps,vals[-1]+eps
    good=[]
    for poly,power in s.factor_list(result,t)[1]:
        p=s.Poly(poly,t)
        if p.count_roots(low,high):good.append(p)
    assert len(good)==1 and good[0].count_roots(low,high)==1
    p=good[0]
    assert p.is_irreducible
    reduction=s.Poly(p.as_expr(),t,modulus=71)
    assert reduction.degree()==9 and reduction.is_irreducible
    assert p.count_roots(0,s.Rational(1,3))==1
    out={"degree":p.degree(),"coefficients_descending":[str(k) for k in p.all_coeffs()],
         "lower":str(low),"upper":str(high),"roots_in_interval":1,"roots_between_zero_and_one_third":1,
         "irreducible_reduction_prime":71}
    Path("rotation-polynomial.json").write_text(json.dumps(out,indent=2))
    print("degree",p.degree(),"; isolation interval",float(low),"; coefficient digits",max(len(str(z)) for z in p.all_coeffs()))


if __name__=="__main__":eliminate()
