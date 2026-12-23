"""Level-one Hecke operators, Nicolas--Serre indices and Cartier sections.

Bit k encodes the coefficient of Delta^k over F_2. The functions in this
module use only integer arithmetic. A matrix is a list of packed columns.
"""
from functools import lru_cache


def bits(n):
    """Yield the set-bit positions of n in increasing order."""
    while n:
        b = n & -n
        yield b.bit_length() - 1
        n ^= b


def powers(limit):
    """Return columns of T_3 and T_5 on powers of Delta through limit."""
    P = [0, 0, 0, 2]
    Q = [0] * 5 + [2]
    for i in range(4, limit + 1):
        P.append((P[i - 3] << 1) ^ (P[i - 4] << 4))
    for i in range(6, limit + 1):
        Q.append((Q[i - 2] << 2) ^ (Q[i - 4] << 4)
                 ^ (Q[i - 5] << 1) ^ (Q[i - 6] << 6))
    return P, Q


def apply(poly, matrix):
    ans = 0
    while poly:
        i = poly.bit_length() - 1
        ans ^= matrix[i]
        poly ^= 1 << i
    return ans


def interleave(i, j):
    """Odd exponent with Nicolas--Serre code (i,j)."""
    return (1 + 2 * sum(1 << (2 * r) for r in bits(i))
            + 4 * sum(1 << (2 * r) for r in bits(j)))


def split(k):
    """Read alternating bits of k after the units bit."""
    x = y = 0
    for s in bits(k >> 1):
        if s % 2:
            y |= 1 << (s // 2)
        else:
            x |= 1 << (s // 2)
    return x, y


def inverse_table(bound, rows):
    inv = [0] * (bound + 1)
    for k in range(bound, 0, -2):
        cur = rows[k] ^ (1 << k)
        inv[k] = 1 << k
        for a in bits(cur):
            inv[k] ^= inv[a]
    return inv


def matrices(N):
    """Return dual rows, inverse rows and the T_3,T_5 columns for odd N.

    With (i,j) = split(k), bit l of row k is [q] T_3^i T_5^j Delta^l.
    """
    if N < 1 or N % 2 == 0:
        raise ValueError("the bound must be positive and odd")
    P, S = powers(N)
    rows = [0] * (N + 1)

    def trans(A):
        m = [0] * (N + 1)
        for k in range(1, N + 1, 2):
            for z in bits(A[k]):
                m[z] |= 1 << k
        return m

    X, Y = trans(P), trans(S)
    rows[1] = 2
    for k in range(3, N + 1, 2):
        i, j = split(k)
        a, mat = (interleave(i - 1, j), X) if i else (interleave(i, j - 1), Y)
        rows[k] = apply(rows[a], mat)
        assert rows[k] & -rows[k] == 1 << k
    return rows, inverse_table(N, rows), P, S


DEN = {
    3: ((0, 0), (1, 3), (4, 4)),
    5: ((0, 0), (1, 5), (2, 2), (4, 4), (6, 6)),
}


@lru_cache(None)
def take(z, prime, b, c):
    """Numerator of Cartier_(b,c)(z/DEN[prime]) with the same denominator."""
    out = set()
    for i, j in z:
        for u, v in DEN[prime]:
            a, w = i + u, j + v
            if a % 2 == b and w % 2 == c:
                key = a // 2, w // 2
                if key in out:
                    out.remove(key)
                else:
                    out.add(key)
    return tuple(sorted(out))
