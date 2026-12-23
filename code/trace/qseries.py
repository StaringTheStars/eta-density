"""Convert between q and Delta = sum_{j positive odd} q^(j^2) over F_2.

The coefficient of degree k is bit k. Storage grows with the requested
degree. All bounds below include the coefficient of degree n.
"""
from math import isqrt


def cut(f, n):
    return f & ((1 << (n + 1)) - 1) if n >= 0 else 0


def split(f):
    """Separate terms of even and odd degree and halve the exponents."""
    s = bin(f)[2:][::-1]
    return int(s[::2][::-1], 2), int((s[1::2] or "0")[::-1], 2)


def join(a, b):
    sa, sb = bin(a)[2:], bin(b)[2:]
    length = max(len(sa), len(sb))
    s = bytearray(2 * length)
    s[::2] = sb.zfill(length).encode()
    s[1::2] = sa.zfill(length).encode()
    return int(s, 2)


def theta(f, n, u=1):
    """Multiply f by (Delta/q)^(u/2), u a power of two, modulo q^(n+1)."""
    if not f or n <= 0:
        return cut(f, n)
    v = (f & -f).bit_length() - 1
    z = cut(f, n)
    if n < v:
        return 0
    for j in range(2, isqrt(2 * (n - v) // u + 1), 2):
        z ^= cut(f << (u * ((j + 1)**2 - 1) // 2), n)
    return z


def divtheta(f, n):
    u = 1
    while 4 * u <= n and f:
        f = theta(f, n, u)
        u *= 2
    return f


def convert(f, n, forward=False):
    """Convert q to Delta coordinates, or Delta to q if forward=True."""
    f = cut(f, n)
    if not f or n < 9:
        return f
    a, b = split(f)
    a = convert(a, n // 2, forward)
    m = (n - 1) // 2
    if forward:
        b = theta(convert(b, m, True), m)
    else:
        b = convert(divtheta(b, m), m)
    return join(a, b)
