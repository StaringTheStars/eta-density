"""Full matrix image and Hecke action from q-series, independent of trace/counter.py.
Run python -B code/audit/thirteenth.py from project root.
"""
from collections import Counter
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json

here = Path(__file__).resolve().parent


def mon(i,j):
    return 1<<(i+9*j)


def pairs(n):
    while n:
        v = n & -n
        j,i = divmod(v.bit_length()-1,9)
        assert i+j<7
        yield (i,j)
        n ^= v


def image():
    # Entries in F2[X,Y]/(X,Y)^7. Right multiplication by
    # A=[[X,1],[1,0]] and C=[[1,X+Y],[0,1]], both of determinant one.
    valid = sum(mon(i,j) for j in range(7) for i in range(7-j))
    I = (1,0,0,1)
    memory = {I:1}
    current = [I]
    result = {u:Counter() for u in (1,3,5,7)}
    while current:
        r = current.pop()
        a,b,c,d = r
        tag = memory[r]
        result[tag][a^d] += 1
        M = (((a<<1)&valid)^b, a, ((c<<1)&valid)^d, c)
        N = (a,b^(((a<<1)^(a<<9))&valid),c,d^(((c<<1)^(c<<9))&valid))
        for z,u in ((M,3),(N,7)):
            h = (u*tag)%8
            if z in memory:
                assert memory[z]==h
            else:
                current.append(z)
                memory[z] = h
    for u,hist in result.items():
        assert len(memory)==4*sum(hist.values())
        for w in hist:
            assert all((3**i*5**j)%8==u for i,j in pairs(w))
    return result,len(memory)


def fourier():
    # D=Delta and its ordinary powers modulo q^(365+1).  Derive the
    # T3,T5 actions from their Fourier formula by triangular elimination.
    n = 73
    D = [1]
    for j in range(n):
        p = 0
        for r in range(1,isqrt(5*n)+1,2):
            p ^= D[-1] << (r*r)
        D.append(p & ((1<<(5*n+1))-1))

    def step(w,p):
        f = 0
        while w:
            a = w & -w
            f ^= D[a.bit_length()-1]
            w ^= a
        u = 0
        for k in range(1,n+1):
            t = (f >> (k*p)) ^ ((f >> (k//p)) if k%p==0 else 0)
            u |= (t&1)<<k
        out = 0
        for k in range(1,n+1):
            if (u>>k)&1:
                out |= 1<<k
                u ^= D[k]
        assert not (u % (1<<(n+1)))
        return out

    data = {}
    for k in (49,73):
        state = {(0,0):1<<k}
        for l in range(7):
            for i in range(l+1):
                j = l-i
                for p in (3,5):
                    w = step(state[i,j],p)
                    ij = (i+(p==3),j+(p==5))
                    assert state.setdefault(ij,w) == w
        assert all(v==0 for (i,j),v in state.items() if i+j==7)
        data[k] = sorted(ij for ij,v in state.items() if v&2)
    return data


def analyze():
    dist,size = image()
    a = dist[1]
    masks = [mon(i,j) for i in (0,2,4,6) for j in (0,2,4,6) if 0<i+j<7]
    shift = mon(2,4)^mon(4,2)
    avg = Counter()
    for k in range(1<<len(masks)):
        dual = sum(u for i,u in enumerate(masks) if (k>>i)&1)
        if (dual&shift).bit_count()%2:
            yes = sum(n for u,n in a.items() if (u&dual).bit_count()%2)
            expected = 16-(-1)**(bool(dual&mon(2,2)) ^ bool(dual&mon(4,0) and dual&mon(0,4)))
            assert 128*yes==size*expected
            avg[str(Fraction(yes,size))] += 1
    direct = fourier()
    coords = {}
    for k,terms in direct.items():
        solutions = set()
        # In X=T3, Z=T5 coordinates Y=Z times a unit in F2[[X^2,Z^2]].
        # Degree <=6 needs only the five unknown coefficients below.
        for mask in range(32):
            t = mon(0,1)
            for i,(u,v) in enumerate([(2,1),(0,3),(4,1),(2,3),(0,5)]):
                if mask>>i&1:
                    t |= mon(u,v)
            out = 0
            for j in range(7):
                f = 1
                for _ in range(j):
                    h = 0
                    for u,v in pairs(f):
                        for p,q in pairs(t):
                            if u+v+p+q<=6:
                                h ^= mon(u+p,v+q)
                    f = h
                for i in range(7-j):
                    if sum(bool(f & mon(p-i,q)) for p,q in terms if p>=i)%2:
                        out ^= mon(i,j)
            yes = sum(n for hist in dist.values() for w,n in hist.items() if (out&w).bit_count()%2)
            assert (out&shift).bit_count()==1
            solutions.add((out,yes))
        coords[k] = [dict(support=sorted(pairs(p)),count=y,density=str(Fraction(y,size)))
                     for p,y in sorted(solutions)]
    # Check against the recorded histogram only after reconstruction.
    ref = json.loads((here.parent/'trace/counter.json').read_text(encoding='utf8'))
    scale = size//ref['finite']['states']
    assert len(a)==len(ref['finite']['orbits'])
    for u in ref['finite']['orbits']:
        key = sum(mon(*ij) for ij in u['trace_terms'])
        assert a[key]==scale*u['frequency']
    for k in (49,73):
        assert direct[k]==list(map(tuple,ref['dual'][str(k)]))
    assert avg == ref['finite']['histogram']
    return dict(image_size=size,
                hist={k:dict(Counter(r.values())) for k,r in dist.items()},
                singlets=[sorted(pairs(w)) for w in sorted(a) if w^shift not in a],
                numerator_check=avg,
                raw_dual=direct, transformed_dual=coords)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    data = analyze()
    (here/'thirteenth.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    print(data)
