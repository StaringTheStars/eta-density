"""Exact finite eta-power computations in the two Hecke coordinate systems."""
from fractions import Fraction
from itertools import product
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "trace"))
from counter import dist

N = 7
TERMS = [(i, j) for i in range(N) for j in range(N - i)]
OPS = (1, 3, 5, 7)


def mon(i, j):
    return 1 << (i + 8 * j)


def poly(terms):
    return sum(mon(i, j) for i, j in terms)


def unpack(f):
    return [(i, j) for i, j in TERMS if f & mon(i, j)]


def multiply(f, g):
    answer = 0
    for i, j in unpack(f):
        for a, b in unpack(g):
            if i + j + a + b < N:
                answer ^= mon(i + a, j + b)
    return answer


def basis(y):
    # X=x and Y=y + higher terms. x,y denote T_3,T_5.
    powers = [1]
    for _ in range(N - 1):
        powers.append(multiply(powers[-1], y))
    return {(i, j): multiply(powers[j], mon(i, 0)) for i, j in TERMS}


def substitute(v, tab):
    answer = 0
    for ij in unpack(v):
        answer ^= tab[ij]
    return answer


def candidate_images():
    # e(5) = 11 mod 16. L_11 = Z + Z^3 + Z^5 through degree 6.
    assert pow(-3, 11, 64) == 5
    prev, val = 0, mon(1, 0)
    for _ in range(11):
        prev, val = val, multiply(val, mon(1, 0)) ^ prev
    assert prev == poly([(1, 0), (3, 0), (5, 0)])
    cyc = basis(prev)
    higher = [(2, 1), (0, 3), (4, 1), (2, 3), (0, 5)]
    for flags in product(range(2), repeat=5):
        y = mon(0, 1) ^ poly(t for t, k in zip(higher, flags) if k)
        if substitute(y, cyc) == mon(1, 0):
            yield y


def laws():
    raw, total = dist(N)
    candidates = list(candidate_images())
    assert len(candidates) == 8
    ref = None
    for y in candidates:
        tab = basis(y)
        law = {3**a * 7**b % 8: {substitute(z, tab): k for z, k in rows.items()}
               for (a, b), rows in raw.items()}
        assert all(sum(group.values()) * 4 == total for group in law.values())
        if ref is not None:
            assert ref == law
        ref = law
    return ref, total, [unpack(y) for y in candidates]


def ns_code(d):
    a = b = 0
    for k in range(d.bit_length() // 2 + 1):
        a |= ((d >> (2 * k + 1)) & 1) << k
        b |= ((d >> (2 * k + 2)) & 1) << k
    return a, b


def dual(d, ell):
    height = sum(ns_code(d)) - {1: 0, 3: 1, 5: 1, 7: 2}[ell]
    if height < 0:
        return 0
    assert height < N
    limit = ell * 5**height
    f = 1
    for j in range(d.bit_length() - 1, -1, -1):
        w = 1 << j
        if d & w:
            dest = 0
            for k in range(1, isqrt(limit // w) + 1, 2):
                dest ^= f << (w * k * k)
            f = dest & ((1 << (limit + 1)) - 1)
    value = 0
    for i, j in TERMS:
        if i + j > height:
            continue
        s = {1}
        for p in [3] * i + [5] * j + ([ell] if ell != 1 else []):
            s = {a * p for a in s} ^ {a // p for a in s if a % p == 0}
        if sum((f >> a) & 1 for a in s) % 2:
            value |= mon(i, j)
    return value


def check():
    law, total, candidates = laws()
    rows = []
    for r in (1, 7, 13, 19, 21, 25, 35, 41, 67, 49, 73):
        values = [dual(r, ell) for ell in OPS]
        densities = [Fraction(sum(t for z, t in law[r * ell % 8].items()
                                  if (z & f).bit_count() % 2), total)
                     for ell, f in zip(OPS, values)]
        sums = [sum(densities[:s]) for s in (4, 2, 1, 1)]
        rows.append(dict(r=r, code=ns_code(r), duals=list(map(unpack, values)),
                         delta=list(map(str, densities)), eta=list(map(str, sums))))
    assert [row["eta"][0] for row in rows] == ["0", "5/8", "5/8", "5/8", "5/8",
                                               "1/2", "5/8", "1/2", "7/16", "65/128", "63/128"]
    assert [row["eta"][1] for row in rows] == ["0", "3/8"] + ["1/4"] * 7 + ["33/128", "31/128"]
    return dict(states=total, possible_Y=candidates, equal_laws=len(candidates),
                operators=OPS, eta_multipliers=[3, 6, 12, 24], rows=rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Requires assertions")
    result = check()
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    for row in result["rows"]:
        print(row["r"], row["delta"], row["eta"])
