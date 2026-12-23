"""Verify the fast three-axis reduction against the complete grid."""
from pathlib import Path
from fractions import Fraction
from itertools import product
import random
import json
from collections import Counter
from density import Calculator


def direct_axis(c, axes):
    (_, p, x), (_, q, y), (_, r, z) = axes
    data = [p,q,r]
    weights = [x,y,z]
    high = c.grid*2
    checked = live = 0
    for i,j,k in product(range(2), repeat=3):
        a = [2*p*i,2*q*j,2*r*k]
        def score(n,d,s):
            return c.conditional((s-n+d)//2, (s-n-d)//2, n)
        t = score(*a)
        live += int(t!=0)
        for g, offset in enumerate([i,j,k]):
            period = 4*data[g]
            assert high%period==0
            w = 0
            for l in range(0,high,period):
                a[g] += l
                w += score(*a)
                a[g] -= l
                checked += 1
            assert w*period/high == t*weights[g][offset]
    return checked,live


def check():
    rng = random.Random(71231)
    totals = Counter()
    delta = Counter()
    for d in range(0,12):
        for _ in range(20 if d<=7 else 4):
            f={(i,h-i):rng.randrange(2) for h in range(d+1) for i in range(h+1)}
            c=Calculator(f)
            assert c.density() == c.grid_density(),f
            totals['whole_grid']+=1
            if c.l:
                delta[c.delta]+=1
    # Make the d=0, Lambda=0, l=1, unbalanced quotient, and long
    # special tail cases explicit.
    special = []
    for d in range(2,12):
        f = {(i,d-i):1 for i in range(1,d)}
        f[(0,d)]=rng.randrange(2)
        f[(d,0)]=rng.randrange(2)
        special.extend([f,{**f,(1,2):1},{**f,(2,2):1}])
    for f in special:
        c=Calculator(f)
        assert c.density()==c.grid_density(),f
        totals['special_or_tail']+=1
    # Test each of the three axis shifts within the full representative
    # period, with all 8 low-index centres.
    for i,j in [(1,5),(3,3),(2,2),(2,3),(3,5),(4,3),(3,7),(4,8),(6,5),(7,7),(11,1)]:
        for d in [0,19]:
            f = {(i,j):1}
            if d:
                for n in range(i+j+1,d+1):
                    if rng.randrange(2):f.update({(k,n-k):1 for k in range(1,n)})
                    f[(0,n)] = rng.randrange(2)
                    f[(n,0)] = rng.randrange(2)
            c=Calculator(f)
            data=c.axis_data()
            num,live=direct_axis(c,data)
            totals['axis_shifts']+=num
            totals['axis_nonzero_centres']+=live
            p,q,r=[a[1] for a in data]
            if c.l>=2:
                assert abs(c.density()-Fraction(1,8)) <= Fraction(1, (p*q*r) << (c.l+4+c.r))
            if not d:
                assert c.density()==c.grid_density()
                totals['whole_grid']+=1
    return dict(comparisons=dict(totals),defects=dict(sorted(delta.items())))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O.')
    out=check()
    print(out)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n','utf8')
