"""Exact coordinate change and an independent check of (G36)."""
from pathlib import Path
from functools import lru_cache
import json
import random


def bits(x):
    while x:
        z=x&-x
        yield z.bit_length()-1
        x^=z


def lucas(n):
    a,b=0,2
    for _ in range(abs(n)):a,b=b,a^(b<<1)
    return a


def alpha(h):
    """e(5) to more than the precision for all degrees <= h."""
    s=1
    e=1
    while (1<<s)<=2*(h+1):
        if pow(-3,e,8<<s)!=5:
            e+=1<<s
        s+=1
    assert pow(-3,e,4<<s)==5
    return e


def mul(x,y,mask):
    p=0
    for j in bits(x):
        p^=y<<j
    return p&mask


@lru_cache(maxsize=32)
def scales(h,sign):
    """Table in X of (L_e(X)/X)^(sign*j)."""
    mask=(2<<h)-1
    base=(lucas(alpha(h))>>1)&mask
    assert base&1
    if sign==-1:
        b=base^1
        inv=1
        while b:
            inv=mul(inv,1^b,mask)
            b=mul(b,b,mask)
        assert mul(base,inv,mask)==1
        base=inv
    L=[1]
    for _ in range(h):L.append(mul(L[-1],base,mask))
    return L


def change(f,sign=-1):
    """Convert lambda(x^i y^j) into lambda(X^i Y^j), or invert with sign=1.
    Both input and output use the FULL exponents i,j, not i/2,j/2.
    """
    atoms=[(i,j) for (i,j),a in f.items() if a&1]
    h=max((i+j for i,j in atoms),default=0)
    scale=scales(h,sign)
    out=set()
    for i,j in atoms:
        for s in bits(scale[j]&((2<<i)-1)):
            u=(i-s,j)
            if u in out:out.remove(u)
            else:out.add(u)
    return dict.fromkeys(sorted(out),1)


def test():
    import sys
    here=Path(__file__).resolve().parent
    if str(here) not in sys.path:sys.path.insert(0,str(here))
    from lift import mul,mm,A,C,X,Y,u,w,tr,inv,stride
    from sharp import mon,matrix
    rng=random.Random(273536)
    checks=0
    for j in range(9):
        ds=sum(1<<(a+stride*b) for a in range(2*j+6) for b in range(2*j+6-a))
        for _ in range(64):
            b=sum(mon(k,i-k) for i in range(j,10) for k in range(i+1) if rng.getrandbits(1))
            K=matrix(0,b,0)
            y=tr(mm(C,K,A,inv(K)))
            assert not ((y^Y^mul(Y,mul(u,mul(w,b))))&ds)
            checks+=1
    # At X=0 check the odd dihedral projections of H=(AC)^(2n).
    m=sum(1<<(j*stride) for j in range(24))
    from lift import I
    H=I
    for n in range(64):
        y=tr(mm(C,H,A,inv(H)))
        assert (y&m)==sum(1<<(j*stride) for j in bits(lucas(4*n+1)) if j<24)
        H=mm(H,A,C,A,C)
    # Check basis inversion and the diagonal through a higher order.
    loops=0
    for h in [0,1,2,5,7,8,11,12,13,22,31,32,33,60,123,128,350,517]:
        A0=alpha(h)
        assert (lucas(A0)&((2<<h)-1))==((scales(h,1)[min(1,h)]<<1)&((2<<h)-1))
        assert (lucas(A0)^(lucas(A0+(1<<(2*(h+1)).bit_length()))))&((2<<h)-1)==0
        f={}
        for _ in range(32):
            i=rng.randrange(h+1)
            j=rng.randrange(h+1-i)
            f[i,j]=1
        assert change(change(f),1)==f
        loops+=1
    return dict(perturbations=checks,max_band=21,axis=64,conversions=loops,max_degree=517)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    out=test()
    print(out)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n','utf8')
