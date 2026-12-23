"""Independent finite checks of G30--G34. No NS generating function is used.
Compute all columns by convolution in q, and only then compare with pure.json.
"""
import json
from fractions import Fraction
from math import isqrt
from pathlib import Path
from thirteenth import mon, pairs, image


def bits(x):
    while x:
        t=x&-x
        yield t.bit_length()-1
        x^=t


def code(n):
    i=j=0
    for a in bits(n>>1):
        if a%2:
            j |= 1<<(a//2)
        else:
            i |= 1<<(a//2)
    return i,j


def index(a,b):
    return 1+sum(2*4**i for i in bits(a))+sum(4*4**i for i in bits(b))


def hecke(n):
    p=[1]
    mask=(1<<(5*n+1))-1
    for _ in range(n):
        f=0
        for i in range(1,isqrt(5*n)+1,2):
            f^=p[-1]<<(i*i)
        p.append(f&mask)
    result={}
    for l in (3,5):
        table=[0]*(n+1)
        for k in range(1,n+1,2):
            u=p[k]
            a=0
            for b in range(l*k%8,k,8):
                c=(u>>(l*b))^((u>>(b//l)) if not b%l else 0)
                a|=(c&1)<<b
            while a:
                t=a&-a
                table[k]^=t
                a^=p[t.bit_length()-1]&((1<<k)-1)
        result[l]=table
    return result


def apply(table,value):
    r=0
    for k in bits(value):
        r^=table[k]
    return r


def compare(n):
    X,Y=hecke(n).values()
    codes={k:code(k) for k in range(1,n+1,2)}
    assert all(index(*ij)==k for k,ij in codes.items())
    lead=lambda f:max(((sum(codes[k]),codes[k][1]) for k in bits(f)),default=(-1,-1))
    H=max(map(sum,codes.values()))
    A=2
    while A<H+1:A*=2
    mod=A*4
    e=next(e for e in range(A) if pow(-3,e,mod)==5)
    prev,cur=0,2
    for j in range(e):
        prev,cur=cur,prev^(cur<<1)
    degrees={2*i for i in bits(prev) if 2*i<=H}
    specials=[]
    axis=[]
    excluded=[]
    axis_y=0
    for k,(i,j) in codes.items():
        f=1<<k
        h=i+j
        assert lead(X[k])[0]<h and lead(Y[k])[0]<h
        if i and not j:
            axis_y+=1
            a=i+(i&1)
            q=a&-a
            assert lead(Y[k])==((-1,-1) if a==q else (i-q-1,q-1))
        value=apply(Y,Y[k])
        for d in range(1,min(max(degrees),h)+1):
            f=apply(X,f)
            if d in degrees:value^=f
        entry=apply(X,apply(Y,value))
        if not apply(X,Y[k]):axis.append(k)
        if not entry:specials.append(k)
        elif k%8==1:
            q=(i&-i) if j==0 else 0
            assert lead(entry)[0]==h-q-4
            excluded.append(k)
    predicted={1}
    for i in range(1,n.bit_length()+1):
        predicted.update((1+2**i,(2*4**i+1)//3))
    assert sorted(x for x in predicted if x<=n)==axis
    extras=[k for k in specials if k not in axis]
    assert extras==[7,13,19,21,25,35,41,67]
    # m(0,h) is the unique solution to [q] x^a y^b f = [a=0,b=h].
    # Use the usual leading-order elimination on the full triangular system.
    def coordinates(k):
        w=1<<k
        c=0
        b=0
        while w:
            z=w
            a=0
            while z:
                if z&2:c|=1<<index(a,b)
                z=apply(X,z)
                a+=1
            b+=1
            w=apply(Y,w)
        assert c>>k==1
        return c
    dual=[0]*(n+1)
    for k in codes:dual[k]=coordinates(k)
    checked=0
    for h in range(H+1):
        q=index(0,h)
        if q>n:continue
        target=1<<q
        combo=0
        while target:
            t=target.bit_length()-1
            combo^=1<<t
            target^=dual[t]
        assert lead(combo)==(h,h)
        for i in range(h+1):
            j=h-i
            assert bool(combo&(1<<index(i,j)))==bool(not (i&1 or (i//2)&~j))
            checked+=1
    examples={k:[codes[t] for t in bits(dual[k])] for k in extras}
    return dict(limit=n,max_h=H,axis=axis,exceptions=extras,
                checked_G32=checked,checked_G33=axis_y,grade1_bound=len(excluded)),examples


def densities(examples):
    dist,size=image()
    out={}
    for k,terms in examples.items():
        values=set()
        for a in range(32):
            y=mon(0,1)
            for t in bits(a):
                y ^= mon(*[(2,1),(0,3),(4,1),(2,3),(0,5)][t])
            power=1
            mask=0
            for j in range(7):
                for i in range(7-j):
                    if sum(bool(power&mon(u-i,v)) for u,v in terms if u>=i)%2:
                        mask ^= mon(i,j)
                nxt=0
                for h,l in pairs(power):
                    for b,c in pairs(y):
                        if b+c+h+l<=6:nxt^=mon(b+h,c+l)
                power=nxt
            count=sum(w for s,w in dist[k%8].items() if (mask&s).bit_count()%2)
            values.add(Fraction(count,size))
        assert values=={Fraction(1,8)}
        out[k]=str(next(iter(values)))
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Please enable assertions")
    stats,examples=compare(2047)
    base=Path(__file__).resolve().parent
    ref=json.loads((base.parent/'trace'/'pure.json').read_text(encoding='utf8'))
    for k,terms in examples.items():
        assert sorted(terms)==sorted(map(tuple,ref['dual'][str(k)]))
    stats.update(dual=examples,densities=densities(examples))
    print(stats)
    (base/'pure_check.json').write_text(json.dumps(stats,indent=2)+'\n','utf8')
