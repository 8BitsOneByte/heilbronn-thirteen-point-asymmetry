"""Standard-library verification of the sharp mirror local cube and contact rows."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json


def raw(x):
    # Twice the first two barycentric coordinates are s+d,s-d. Keep the
    # prescribed multiplicities also at degenerate interpolation nodes.
    h=(*x[:6],1);d=(h[0],x[6],x[7],h[3],0,x[8],x[9])
    p=[(h[i]+s*d[i],h[i]-s*d[i]) for i in range(7) for s in ((0,) if i==4 else (-1,1))]
    return [(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]) for a,b,c in combinations(p,3)]


def inverse(m):
    n=len(m)
    a=[[*map(F,row),*(F(i==j) for j in range(n))] for i,row in enumerate(m)]
    for j in range(n):
        k=next(i for i in range(j,n) if a[i][j])
        a[j],a[k]=a[k],a[j];div=a[j][j];a[j]=[v/div for v in a[j]]
        for i in range(n):
            if i!=j:
                f=a[i][j];a[i]=[v-f*w for v,w in zip(a[i],a[j])]
    return [r[n:] for r in a]


def mm(a,b):return [[sum(i*j for i,j in zip(row,col)) for col in zip(*b)] for row in a]
def norm(a):return max(sum(abs(k) for k in row) for row in a)


def check():
    data=json.loads(Path('mirror-local-exact.json').read_text())
    w=list(map(F,data['rational_center']));eps=F(data['radius'])
    u=w[:-1];seed=list(map(F,['.16381821','.38804328','.68186379','.79876975','.89229063','.92381738',
                              '.29077000','.22469591','.82654410','.36268359']))
    rho=max(abs(a-b) for a,b in zip(u,seed))+F(18,10**6)+eps
    # Interpolate around the rational witness. Derivatives here arise from
    # exact centered differences on the original 286 determinant formulas.
    nn=len(u);at=raw(u);at_seed=raw(seed)
    def at_offset(i,a,j=None,b=0):
        q=u.copy();q[i]+=a
        if j is not None:q[j]+=b
        return raw(q)
    pos=[at_offset(i,1) for i in range(nn)]
    neg=[at_offset(i,-1) for i in range(nn)]
    grad=[[F(p-m,8) for p,m in zip(row,col)] for row,col in zip(pos,neg)]
    Hess={}
    for i in range(nn):
        Hess[i,i]=[F(p+m-2*a,4) for p,m,a in zip(pos[i],neg[i],at)]
        for j in range(i):
            ij=at_offset(i,1,j,1)
            Hess[i,j]=Hess[j,i]=[F(b-p-m+a,4) for b,p,m,a in zip(ij,pos[i],pos[j],at)]
    unique={}
    for z,v in enumerate(at):
        sg=1 if v>0 else -1
        g=tuple(sg*grad[i][z] for i in range(nn))
        mat=tuple(tuple(sg*Hess[i,j][z] for j in range(nn)) for i in range(nn))
        unique.setdefault((sg*v/4,g,mat),z)
    active=[];remainders=[]
    for (p,g,H),z in unique.items():
        variation=lambda r:sum(map(abs,g))*r+sum(sum(map(abs,row)) for row in H)*r*r/2
        if abs(abs(at_seed[z])/4-F('.02605825'))<F(1,10**7):
            assert p>variation(rho)
            active.append((p,g,H))
        else:
            assert p-w[-1]>variation(eps)+eps
            remainders.append(p-w[-1]-variation(eps)-eps)
    assert len(active)==11
    inv=inverse([list(g)+[-1] for p,g,H in active])
    lips=[[sum(abs(h) for h in row) for row in M]+[0] for p,g,M in active]
    absinv=[list(map(abs,row)) for row in inv]
    base=mm(absinv,lips)
    residual=norm(mm(inv,[[p-w[-1]] for p,g,H in active]))
    assert residual+norm(base)*eps**2<eps and norm(base)*eps<1
    M=[[rho*v for v in row] for row in base];assert norm(M)<1
    eye_minus=[[(i==j)-a for j,a in enumerate(row)] for i,row in enumerate(M)]
    err=mm(mm(inverse(eye_minus),M),absinv)
    row=[a+b for a,b in zip(inv[-1],err[-1])]
    assert max(row)<F('-0.0215') and w[-1]-eps>F('.02605825')
    h=[*u[:6],F(1)];d=[h[0],u[6],u[7],h[3],F(0),u[8],u[9]]
    assert h[0]>eps and all(h[i]+2*eps<h[i+1] for i in range(6))
    assert all(eps<d[i]<h[i]-2*eps for i in (1,2,5,6))
    return dict(labeled_triples=len(at),distinct=len(unique),active=len(active),
                radius=str(eps),maximum_inverse_row_bound=float(max(row)),
                smallest_inactive_slack=float(min(remainders)))


if __name__=='__main__':
    result=check();print(result)
    Path('mirror-local-audit.json').write_text(json.dumps(result,indent=2))
