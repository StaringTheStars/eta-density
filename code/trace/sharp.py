"""Finite tests of G14--G29."""
from collections import Counter,defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import random
from lift import X,Y,u,v,w,A,B,C,I,mm,tr,mul,stride,mask,limit


def mon(i,j):
    return 1<<(2*i+2*stride*j)


def monomials(t):
    return [mon(i,d-i) for d in range(t+1) for i in range(d+1)]


def cut(t):
    return sum(monomials(t))


def add(*xs):
    a,b,c,d=(0,0,0,0)
    for e,f,g,h in xs:
        a,b,c,d=a^e,b^f,c^g,d^h
    return (a,b,c,d)


def scale(k,M):
    return tuple(mul(k,z) for z in M)


E=add(A,B)
T=scale(X,A)
U=scale(X,E)
V=mm(A,E)
F=add(mm(A,B),mm(B,A))
uvw=mul(mul(u,v),w)
uw=mul(u,w)


def equation(alpha,b,d):
    head=mul(b,b)^mul(u,mul(alpha,alpha^b))^mul(w,mul(d,d^b))
    z=0
    while True:
        z1=head^mul(uw,mul(z,z^alpha^d))
        if z==z1:return z
        z=z1


def matrix(alpha,b,d):
    z=equation(alpha,b,d)
    r=add(scale(mul(u,alpha),I),scale(b,T),scale(d,U),scale(mul(u,z),V))
    K=add(I,mm(F,r))
    a,b,c,d=K
    assert mul(a,d)^mul(b,c)==1
    return K


def powers(base,n):
    result=[I]
    for _ in range(n):result.append(mm(base,result[-1]))
    return result


def reps(t):
    p,q,r=[powers(g,t) for g in (mm(A,A),mm(B,B),mm(A,B))]
    for a,b,c in product(range(t),repeat=3):
        yield (a,b,c),mm(p[a],q[b],r[c])


def expected(a,b,c):
    x=((a-b)//2)%2
    y=(c//2)%2
    return mon(1,1)^(mon(2,0)*x)^(mon(0,2)*y)^(uvw*x*y)


def tracecheck():
    # A Haar sample truncated to all the coefficients of u,v-degree <= 4.
    # The table below uses explicit matrices. Repetitions are kept.
    N=4
    ms=monomials(N)[1:]
    pos={m:i for i,m in enumerate(ms)}
    mz=sum(ms)
    values=[0]*(1<<len(ms))
    compressed={}
    roots=[0,1,u,u^1,v,v^1,u^v,u^v^1]
    subset=[matrix(x,y,z) for x,y,z in product(roots,repeat=3)]
    perms=list(reps(8))
    checks=0
    for args,H in perms:
        a,b,c=args
        if a&b&1 and not c&1:
            assert tr(H)&cut(3)==expected(*args)
            checks+=1
        # Prune the intermediate summands above the needed trace precision.
        for K in subset:
            raw=tr(mm(K,H))&mz
            if raw not in compressed:
                compressed[raw]=sum((1<<j) for j,m in enumerate(ms) if raw&m)
            values[compressed[raw]]+=1
    den=sum(values)
    table=Counter(values)
    # Walsh transform.
    s=1
    while s<len(values):
        for i in range(0,len(values),2*s):
            for j in range(i,i+s):
                values[j],values[j+s]=values[j]+values[j+s],values[j]-values[j+s]
        s*=2
    by_l=defaultdict(Counter)
    for j,x in enumerate(values):
        m=sum(z for i,z in enumerate(ms) if (j>>i)&1)
        if ((mul(uvw,u)&m).bit_count()|(mul(uvw,v)&m).bit_count())&1:
            size=2
        elif (uvw&m).bit_count()&1:
            size=1
        else:continue
        by_l[size][str(Fraction(den-x,8*den))]+=1
        assert 16*abs(x)<=den
    return dict(representative_grid=8,states=den,traces=len(compressed),
                checks_28=checks,counts=dict(sorted(table.items())),
                histogram={k:dict(sorted(v.items())) for k,v in by_l.items()})


def rank(rows):
    out={}
    for r in rows:
        while r:
            i=r.bit_length()-1
            if i in out:r^=out[i]
            else:
                out[i]=r
                break
    return list(out.keys())


def rankcheck():
    # G26 dual kernel without constructing W. Pair every column against
    # all test monomials in R. Rows in the annihilator vanish automatically.
    rng=random.Random(61727)
    checks=Counter()
    for t in range(1,7):
        ms=monomials(t)
        for _ in range(16):
            L=sum(m for m in ms if rng.randrange(2))
            L|=rng.choice(ms[-1-t:])
            def pair(a):
                return sum(((mul(a,z)&L).bit_count()&1)<<i for i,z in enumerate(ms))
            ell=len(rank([pair(a) for a in ms]))
            assert ell>=t+1
            s=len(ms)
            rows=[]
            for x in ms:
                rows.append(pair(x^mul(uw,mul(x,x)))^(pair(mul(uw,x))<<s)^(pair(mul(uw,x))<<(2*s)))
                rows.append(pair(mul(x,x))^(pair(mul(u,x))<<s)^(pair(mul(w,x))<<(2*s)))
            assert len(rank(rows))==2*ell-1
            checks[t,ell]+=1
    return [dict(top=t,length=ell,count=z) for (t,ell),z in sorted(checks.items())]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    data=dict(matrices=tracecheck(),ranks=rankcheck())
    print(data['matrices'])
    print(sum(row['count'] for row in data['ranks']))
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n','utf-8')
