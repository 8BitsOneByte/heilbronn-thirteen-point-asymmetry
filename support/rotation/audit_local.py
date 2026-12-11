"""Check the local optimality certificate using only the Python standard library."""
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path


CONTACTS=[(0,1,7,-1),(0,3,9,-1),(0,5,12,1),(0,8,12,-1),
          (3,4,6,1),(3,8,10,-1),(6,9,11,-1)]
N=9
I=[[F(i==j) for j in range(N)] for i in range(N)]


def points(w):
    out=[]
    for i in range(0,8,2):
        x,y=w[i:i+2]
        out.extend([(x,y),(1-x-y,x),(y,1-x-y)])
    return out+[(F(1,3),F(1,3))]


def area(p,q,r):
    return p[0]*(q[1]-r[1])+q[0]*(r[1]-p[1])+r[0]*(p[1]-q[1])


def func(w):
    q=points(w)
    return [s*area(q[i],q[j],q[k])-w[-1] for i,j,k,s in CONTACTS]+[w[1],w[3]]


def jac(w):
    cols=[]
    for u in I:
        plus=func([x+y for x,y in zip(w,u)])
        minus=func([x-y for x,y in zip(w,u)])
        cols.append([(x-y)/2 for x,y in zip(plus,minus)])
    return list(zip(*cols))


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def inv(m):
    a=[list(row)+eye for row,eye in zip(m,I)]
    for j in range(N):
        q=next(k for k in range(j,N) if a[k][j])
        a[j],a[q]=a[q],a[j]
        piv=a[j][j];a[j]=[x/piv for x in a[j]]
        for k in range(N):
            if k==j:continue
            z=a[k][j];a[k]=[u-z*v for u,v in zip(a[k],a[j])]
    return [row[N:] for row in a]


def norm(a):return max(sum(abs(x) for x in row) for row in a)


def main():
    inp=json.loads(Path("rotation-local.json").read_text())
    w=list(map(F,inp["root_center"]))
    eps=F(inp["root_radius"])
    den,rad,*cs=map(int,Path("rotation-box.txt").read_text().split())
    radius=2*F(rad,den)+max(abs(F(k,den)-v) for k,v in zip(cs,w))+eps
    j0=jac(w);y=inv(j0)
    assert mm(y,j0)==I
    err=[[F(0)]*N for _ in range(N)]
    for u in I[:-1]:
        j1=jac([x+h for x,h in zip(w,u)])
        delta=[[b-a for a,b in zip(r,s)] for r,s in zip(j0,j1)]
        product=mm(y,delta)
        err=[[b+abs(a) for a,b in zip(r,s)] for r,s in zip(product,err)]
    delta=max(abs(v[0]) for v in mm(y,[[z] for z in func(w)]))
    assert (delta+eps*eps*norm(err)) < eps and eps*norm(err)<1
    m=[[v*radius for v in row] for row in err]
    assert norm(m)<1
    im=[[v-h for v,h in zip(eye,row)] for eye,row in zip(I,m)]
    residual=mm(mm(inv(im),m),[[abs(z) for z in row] for row in y])
    maximal=max(x+h for x,h in zip(y[-1],residual[-1]))
    assert maximal < 0
    assert w[-1]-eps>F(98257,4000000) and 16*radius+32*radius*radius<w[-1]-eps
    q=points(w); assert len(set(q))==13 and len(set(q)&{(1-a-b,a) for a,b in q})==13
    assert w[1]==w[3]==0 and all(w[i]>eps for i in (0,2,4,5,6,7))
    assert all(1-w[i]-w[i+1]>2*eps for i in (0,2,4,6))
    active=set()
    def rotate(i):return i if i==12 else 3*(i//3)+(i+1)%3
    for i,j,k,_ in CONTACTS:
        for _ in range(3):
            active.add(tuple(sorted((i,j,k))))
            i,j,k=rotate(i),rotate(j),rotate(k)
    assert len(active)==21
    gap=min(abs(area(q[i],q[j],q[k]))-w[-1] for i,j,k in combinations(range(13),3) if (i,j,k) not in active)
    assert gap>F(1,10**8) and gap>16*eps+32*eps**2+eps
    print("Standard-library exact audit passed.")
    print("Active triples:",len(active),"inactive gap >",float(gap)*.99999)
    print("Inverse last-row upper bound <",float(maximal)*.99999)


if __name__=="__main__":main()
