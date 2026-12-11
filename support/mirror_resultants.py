"""Exact B-resultant by bounded-degree integer evaluation and interpolation."""
from math import factorial
import sympy as sp


def samples(F,G,B,Q):
    bdeg=int(sp.degree(F,B)*sp.degree(G,Q)+sp.degree(G,B)*sp.degree(F,Q))
    p,q=[sp.Poly(h,Q) for h in (F,G)]
    def coeffs(h):
        return [sp.Poly(c,B) for c in h.all_coeffs()]
    f,g=coeffs(p),coeffs(q)
    start=17
    while any(f[0].eval(i)==0 or g[0].eval(i)==0 for i in range(start,start+bdeg+1)):
        start+=1
    ys=[[],[],[]]
    for i in range(start,start+bdeg+1):
        a,b=[sp.Poly.from_list([c.eval(i) for c in v],Q) for v in (f,g)]
        subs=a.subresultants(b)
        assert subs[-1].degree()==0 and subs[-2].degree()==1
        for row,y in zip(ys,[subs[-1].nth(0),subs[-2].nth(0),subs[-2].nth(1)]):
            row.append(int(y))
    return [interpolant(row,B,start) for row in ys]


def interpolant(ys,B,start):
    coef=[]
    while ys:
        coef.append(ys[0]);ys=[b-a for a,b in zip(ys,ys[1:])]
    # Newton interpolation via Horner form, on an integer polynomial basis.
    while coef and not coef[-1]:coef.pop()
    deg=len(coef)-1;den=factorial(deg)
    out=sp.Poly(0,B)
    for j in range(deg,-1,-1):
        out=out*sp.Poly(B-start-j,B)+sp.Poly(coef[j]*(den//factorial(j)),B)
    return out.exquo_ground(den)


def characteristic(P,V,T):
    # The trace of a polynomial in B follows from Newton sums for P.
    # A second Newton recurrence recovers the characteristic polynomial
    # from the traces of the first deg(P) powers of V.
    n=P.degree();sums=[sp.Integer(n)];p=P.all_coeffs()
    for k in range(1,n):
        sums.append(-k*p[k]-sum(p[i]*sums[k-i] for i in range(1,k)))
    trace=[sp.Integer(n)];coeff=[sp.S.One];power=sp.Poly(1,P.gens[0],domain=sp.QQ)
    for k in range(1,n+1):
        power=(power*V).rem(P)
        trace.append(sum(c*sums[j] for (j,),c in power.terms()))
        coeff.append(-sum(coeff[j]*trace[k-j] for j in range(k))/k)
    return sp.Poly.from_list(coeff,T)
