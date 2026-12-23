"""Finite identities for the top two Nicolas--Serre degrees.
The four SG4 recurrences check the SG3 formulas for all binary inputs.
The finite matrix comparison below is a separate numerical test.
"""
import json
import sys
from collections import deque
from functools import lru_cache
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "trace"))
from hecke import interleave, matrices, take

BITS = tuple(product((0, 1), repeat=2))
A = ('0011', '0111', '0011', '1000', '0011', '0101', '1000', '0001')


def mask(u, j, e):
    return int(not (u & (j ^ -e)))


def p(i, j):
    return mask(i >> 1, j, i & 1)


def r(i, j):
    return int(A[i % 8][j % 4]) * mask(i >> 3, j >> 2, i & 1)


@lru_cache(None)
def step(g, u, v):
    """Read one digit pair of (i,j), little endian. None is absorbing failure."""
    layer, pos, a, b = g
    if pos == 0:
        return layer, 1, u, v
    if layer and pos == 1:
        return layer, 2, a+2*u, b+2*v
    if layer and pos == 2:
        if A[a+4*u][b] == '0':
            return None
        return layer, 3, a % 2, v
    # Each further input i bit set to 1 requires the preceding j bit to equal i_0.
    if u and b != a:
        return None
    return layer, 3, a, v


class Identity:
    def __init__(self, prime, layer):
        self.prime = prime
        self.layer = layer
        self.states, self.index, self.accept = [], {}, 0
        # xi(i,j), xi(a,b) are both odd.
        start = take(((1, prime),), prime, 1, 1)
        init = self.add((None, 0, (layer, 0, 0, 0)))
        for h in range(layer+1):
            init ^= self.add((start, 1+2*h, (layer-h, 0, 0, 0)))
        self.init = init

    def add(self, state):
        if state not in self.index:
            i = len(self.states)
            self.index[state] = i
            self.states.append(state)
            z, c, g = state
            if g[1] == 3 and c == 0 and (z is None or (0, 0) in z):
                self.accept |= 1 << i
        return 1 << self.index[state]

    @lru_cache(None)
    def advance(self, index, a, b):
        """One matrix row. Read bits a,b of i,j and sum over u,v."""
        z, c, g = self.states[index]
        if z is None:
            t = step(g, a, b)
            return self.add((None, c, t)) if t else 0
        res = 0
        for u, v in BITS:
            d = c+a+b-u-v
            if d % 2:
                continue
            t = step(g, u, v)
            if t:
                q = take(take(z, self.prime, a, u), self.prime, b, v)
                if q:
                    res ^= self.add((q, d//2, t))
        return res

    def mul(self, row, a, b):
        v = 0
        while row:
            bit = row & -row
            v ^= self.advance(bit.bit_length()-1, a, b)
            row ^= bit
        return v

    def final(self, row):
        # Three zero pairs allow all summed indices and finish the low-digit table.
        for _ in range(3):
            row = self.mul(row, 0, 0)
        return (row & self.accept).bit_count() % 2

    def verify(self):
        basis = {}
        stack = deque([self.init])
        tested = 0
        while stack:
            row = stack.popleft()
            tested += 1
            assert self.final(row) == 0
            v = row
            while v:
                pivot = v.bit_length()-1
                if pivot not in basis:
                    break
                v ^= basis[pivot]
            if not v:
                continue
            basis[pivot] = v
            for a, b in BITS:
                stack.append(self.mul(row, a, b))
        return dict(prime=self.prime, layer=self.layer, rank=len(basis),
                    states=len(self.states), rows=tested)


def samples():
    """Compare with the inverse matrix of the Hecke dual basis for i+j < 30."""
    xi = interleave
    rows = matrices(4095)[1]
    count = 0
    for h in range(30):
        for i in range(h+1):
            j = h-i
            for d, func in enumerate((p, r)):
                value = sum((rows[xi(i, j)] >> xi(k, h+2*d-k)) & 1
                            for k in range(h+2*d+1)) % 2
                assert value == func(i, j)
                count += 1
    return count


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions to run this proof.')
    recs = [Identity(prime, d).verify() for prime in (3, 5) for d in (0, 1)]
    data = dict(identities=recs, matrix_samples=samples())
    print(data)
    Path(__file__).with_suffix('.json').write_text(json.dumps(data, indent=2)+'\n', encoding='utf-8')
