"""Cross-check BZ1--BZ12, using the trace orbit and the full G26 sum.

The direct routine works in explicit matrices in X,Y. It avoids the
Kloosterman change of variables, both symplectic reductions, the simplified
coordinate updates of H, and the quotient hW.
"""
import json
from pathlib import Path
import random
from collections import Counter
from fractions import Fraction
import sys
from itertools import product

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'trace'))
from sharp import A, B, F, T, U, V, I, u, v, w, add, scale, mm, tr, mul, uvw, uw, mon, monomials
from counter import dist
from density import Calculator, density, _normal_form


def count_orbit():
    data, states = dist(7)
    frequencies = data[0, 0]
    n = sum(frequencies.values())
    fields = [(i, d-i) for d in range(1, 4) for i in range(d+1)]
    out = Counter()
    for f in range(512):
        obs = {z: (f >> j) & 1 for j, z in enumerate(fields)}
        mask = sum(1 << (2*i+16*j) for (i, j), b in obs.items() if b)
        direct = Fraction(sum(h for a, h in frequencies.items() if (a & mask).bit_count() & 1), 4*n)
        assert direct == density(obs)
        out[str(direct)] += 1
    return dict(states=states, functionals=sum(out.values()), density_distribution=dict(sorted(out.items())))


def check_transform(n=200):
    def poly(a, b):
        return _xor(a << j for j in range(b.bit_length()) if (b >> j) & 1)
    y = _normal_form(n)
    y2 = poly(y, y)
    p = y2 ^ poly(y2, y) ^ poly(y2, y2)
    assert (p ^ (p << 1)) % (1 << (n+3)) == 4
    return n+2


def _xor(xs):
    v = 0
    for z in xs:
        v ^= z
    return v


def _matrix_rep(ell, m, n):
    H = I
    for p, times in [(mm(A,A), ell), (mm(B,B), m), (mm(A,B), n)]:
        for _ in range(times):
            H = mm(H, p)
    return H


def direct(f, args):
    H = _matrix_rep(*args)
    lam = sum(mon(i,j) for (i,j), b in f.items() if b)
    d = max(i+j for (i,j), b in f.items() if b)
    assert d <= 11
    def pair(z):
        return (z & lam).bit_count() & 1
    def Lambda(z):
        return pair(mul(uvw, z))
    def dual(x):
        return sum(Lambda(mul(x, y)) << j for j, y in enumerate(Bs))
    def coeff(Z):
        return sum(pair(tr(mm(F, scale(y,Z), H))) << j for j,y in enumerate(Bs))

    Bs = list(reversed(monomials(d-3)))
    vecs, piv = [], {}
    for x in Bs:
        z = dual(x)
        while z and z & -z in piv:
            z ^= piv[z & -z]
        if z:
            piv[z & -z] = z
            vecs.append(x)
    Bs = vecs
    l = len(Bs)
    sign = 1-2*pair(tr(H))
    if not l:
        return Fraction(sign), l
    def phi(x):
        return sum(Lambda(mul(x, mul(y,y))) << j for j,y in enumerate(Bs))
    def pack(a,b):
        return a + (b << l)

    # Independent low-pivot elimination of G26, retaining all l+1 free variables.
    ca = coeff(scale(u,I))
    cd = coeff(U)
    rhs = pack(coeff(scale(u,V)), coeff(T))
    table = {}
    free = []
    for j,x in enumerate(Bs):
        a = pack(dual(x)^phi(mul(uw,x)), phi(x))
        b = pack(dual(mul(uw,x)), dual(mul(u,x)))
        c = pack(dual(mul(uw,x)), dual(mul(w,x)))
        for i,z in enumerate([a,b,c]):
            key = 1 << (l*i+j)
            while z and z & -z in table:
                R,S = table[z & -z]
                z ^= R
                key ^= S
            if z:
                table[z & -z] = z,key
            else:
                free.append(key)
    particular = 0
    while rhs and rhs & -rhs in table:
        R,S = table[rhs & -rhs]
        rhs ^= R
        particular ^= S
    if rhs:
        return Fraction(0),l
    assert len(free) == l+1

    def expand(r):
        return _xor(x for i,x in enumerate(Bs) if (r>>i)&1)
    y = particular
    result = 0
    inverses = {}
    for j in range(1 << len(free)):
        if j:
            y ^= free[(j & -j).bit_length()-1]
        t = expand(y)
        assert t&1
        if t not in inverses:
            k = t ^ 1
            s = 1
            while k:
                s ^= k
                k = mul(k,t^1)
            inverses[t] = s
        a = mul(inverses[t],expand(y>>l))
        r = mul(inverses[t],expand(y>>(2*l)))
        b = Lambda(mul(t, mul(u,mul(a,a)) ^ mul(w,mul(r,r))))
        b ^= pair(tr(mm(F, add(scale(mul(u,a),I),scale(r,U)),H)))
        result += 1-2*b
    return sign*Fraction(result,1 << (2*l)), l


def level4():
    # A direct finite check independent of the G26 formula.
    # Top Lambda degree 1 means every coordinate is in <1,u,v>.
    from sharp import matrix
    roots = [0,1,u,u^1,v,v^1,u^v,u^v^1]
    group = [matrix(*x) for x in product(roots, repeat=3)]
    rng = random.Random(170010)
    Hs = [tuple(rng.randrange(16) for _ in range(3)) for _ in range(8)]
    Hs += [(0,0,0),(0,0,2),(2,4,0),(6,6,6),(1,1,0),(1,3,2)]
    samples = [{(i,n-i):rng.randrange(2) for n in range(5) for i in range(n+1)} for _ in range(12)]
    samples.extend([{(1,3):1},{(2,2):1},{(2,1):1},{(4,0):1}])
    count = 0
    for g in Hs:
        H = _matrix_rep(*g)
        traces = [tr(mm(h,H)) for h in group]
        for f in samples:
            m = sum(mon(i,j) for (i,j), b in f.items() if b)
            val = Fraction(sum(1-2*((z&m).bit_count()&1) for z in traces),len(group))
            assert Calculator(f).conditional(*g)==val
            count += 1
    return dict(comparisons=count,matrices_per_case=len(group))


def examples():
    return [dict(degree=sum(k), term=list(k), length=C.l, rank_h=C.rh, r=C.r,
                 delta=C.delta, density=str(C.density()))
            for k in [(2,1),(3,1),(2,2),(4,3),(4,4),(3,7),(5,5),(6,5),(4,8)]
            for C in [Calculator({k:1})]]


def verify():
    rng = random.Random(29017)
    results = []
    for d in range(3,11):
        k=0
        for j in range(100):
            f = {(i,h-i):rng.randrange(2) for h in range(d+1) for i in range(h+1)}
            f.update({(1,d-1):1,(2,d-2):0})
            C = Calculator(f)
            if C.l > 12:
                continue
            args = tuple(2*rng.randrange(8) for _ in range(3)) if k else (0,0,0)
            if C.l==1:
                args = (args[0]+1,args[1]+1,args[2])
            val,l = direct(f,args)
            assert l==C.l
            assert C.conditional(*args)==val,(f,args,val,C.conditional(*args))
            results.append(dict(top=d,length=C.l,h_rank=C.rh,r=C.r,delta=C.delta,
                                coset=list(args),mean=str(val)))
            k+=1
            if k>=4:break
    for i,j in [(1,10),(2,7),(2,8),(3,6),(3,5),(5,3),(4,4),(6,2),(2,5),(2,4),(3,3)]:
        f={(i,j):1}
        C=Calculator(f)
        args=(0,0,0)
        val,l=direct(f,args)
        assert l==C.l and C.conditional(*args)==val
        results.append(dict(top=i+j,term=[i,j],length=C.l,h_rank=C.rh,r=C.r,
                            delta=C.delta,coset=list(args),mean=str(val)))
    return results


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O.')
    data=dict(orbit=count_orbit(),normal_form_through=check_transform(),
              direct_level4=level4(),examples=examples(),direct_G26=verify())
    print(data['orbit'])
    print(data['direct_level4'],len(data['direct_G26']))
    print(data['examples'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
