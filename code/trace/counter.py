"""Exact finite proof in the Galois trace variables. No number-field computation.
The tuple (tau(h),tau(hA),tau(hC),tau(hAC),deg_A,deg_C)
determines the tuple for a right multiplication by A or C.
"""
from collections import defaultdict, Counter
from pathlib import Path
from math import isqrt
import json
from fractions import Fraction

from hecke import apply, powers

here=Path(__file__).resolve().parent


def dist(n):
    sm=sum(1<<(i+(n+1)*j) for i in range(n) for j in range(n-i))
    X=lambda t:(t<<1)&sm
    Y=lambda t:(t<<(n+1))&sm
    ini=(0,X(1),0,Y(1),0,0)
    stack=[ini]
    seen={ini}
    w=defaultdict(Counter)
    while stack:
        a,b,c,d,e,r=stack.pop()
        w[e,r][a]+=1
        for t in [(b,X(b)^a,d,X(d)^c,e^1,r),(c,d^X(c)^Y(a),a,b^X(a)^Y(c),e,r^1)]:
            if t not in seen:
                seen.add(t)
                stack.append(t)
    return w,len(seen)


def masks(d,exps):
    return sum(1<<(i+(d+1)*j) for i,j in exps)


def finite():
    n=7
    w,count=dist(n)
    assert count==32768
    D=w[0,0]
    assert sum(D.values())==count//4
    mon=[(i,j-i) for j in range(2,7,2) for i in range(0,j+1,2)]
    uv=masks(n,[(2,2)])
    u2=masks(n,[(4,0)])
    v2=masks(n,[(0,4)])
    shift=masks(n,[(2,4),(4,2)])
    allowed=masks(n,mon)
    assert all(x&~allowed==0 for x in D)
    unmatched=set()
    for a in range(2):
        for b in range(2):
            unmatched.add(uv^(a*u2)^(b*v2)^((a*b)*shift))
    assert len(D)==60
    for x,t in D.items():
        if x in unmatched:
            assert t==256 and D[x^shift]==0
        else:
            assert t==128 and D[x^shift]==t
    assert unmatched<=D.keys()
    hist=Counter()
    for m in range(512):
        mask=masks(n,[ij for i,ij in enumerate(mon) if m>>i&1])
        if not (mask&shift).bit_count()%2:continue
        yes=sum(y for x,y in D.items() if (x&mask).bit_count()%2)
        expected=(16-(-1)**(bool(mask&uv)^(bool(mask&u2) and bool(mask&v2))))*count//128
        assert yes==expected
        hist[str(Fraction(yes,count))]+=1
    groups={}
    for (a,b),t in sorted(w.items()):
        code=(3**a*7**b)%8
        groups[code]=dict(traces=len(t),multiplicity=dict(sorted(Counter(t.values()).items())))
    assert sorted(hist.values())==[128,128]
    return dict(states=count,distributions=groups,histogram=dict(hist),
                orbits=[dict(trace_terms=[[a,b] for a,b in mon if z&masks(n,[(a,b)])],
                             frequency=D[z]) for z in sorted(D)])


def hecke():
    tabs=powers(73)
    result={}
    for n in (49,73):
        dual=[]
        for i in range(0,1+n//2,2):
            z=1<<n
            for _ in range(i):
                z=apply(z,tabs[0])
            for j in range(0,1+n//4):
                if z>>1&1:dual.append((i,j))
                z=apply(z,tabs[1])
                if not z:break
        assert dual==({49:[(2,2),(4,2)],73:[(2,4),(4,0)]})[n]
        result[n]=dual
    return result


def sample(top=1000000):
    # Direct Fourier coefficients, no Hecke operators and no trace computation.
    isp=bytearray([1])*(top+1)
    isp[:2]=bytes(2)
    for p in range(2,isqrt(top)+1):
        if isp[p]:isp[p*p::p]=bytes((top-p*p)//p+1)
    prime=sum(isp)
    result={'up_to':top,'primes':prime}
    for n in (49,73):
        bits=1
        for w in (1<<j for j in reversed(range(n.bit_length())) if n>>j&1):
            raw=0
            for r in range(1,isqrt(top//w)+1,2):
                raw^=bits<<(w*r*r)
            bits=raw&((1<<(top+1))-1)
        packed=bits.to_bytes(1+top//8,'little')
        num=sum(1 for p in range(3,top+1,2) if isp[p] and packed[p//8]>>(p%8)&1)
        result[n]=num
    assert (prime,result[49],result[73])==(78498,10414,9120)
    return result


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    result=dict(finite=finite(),dual=hecke(),coefficients=sample())
    print(result['finite']['histogram'],result['dual'],result['coefficients'])
    (here/'counter.json').write_text(json.dumps(result,indent=2)+'\n','utf-8')
