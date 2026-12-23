"""Exact prime density for one mod-8 component of a mod-2 Hecke functional.

The input f is a dict giving lambda_f(u^i v^j) over F2. Coordinates are
u = X^2, v = Y^2. The result is a Fraction, measured
among all primes. Uses the standard library only.
"""
from fractions import Fraction


def _bits(x):
    while x:
        bit = x & -x
        yield bit.bit_length() - 1
        x ^= bit


def _dot(a, b):
    return (a & b).bit_count() & 1


class _Linear:
    """Binary column elimination, carrying an arbitrary binary label."""
    def __init__(self):
        self.base = {}

    def add(self, x, label=0, save=True):
        while x:
            i = x.bit_length() - 1
            p = self.base.get(i)
            if p is None:
                if save:
                    self.base[i] = (x, label)
                return x, label
            x ^= p[0]
            label ^= p[1]
        return x, label

    def __len__(self):
        return len(self.base)


def _normal_form(n):
    """Formal reversion s^2/(1+s)=y^2+y^3+y^4 with y=s+O(s^3)."""
    y = 2
    powers = 4
    # powers is y^2 as a bitset in one variable.
    for j in range(5, n+3):
        bit = ((powers >> j) & 1) ^ ((powers >> (j//2)) & (1-(j & 1)))
        bit ^= sum((powers >> (j-i)) & 1 for i in _bits(y)) & 1
        if bit == 0:
            y |= 1 << (j-2)
            powers |= 1 << (2*j-4)
    return y


class Calculator:
    def __init__(self, f):
        self.f = {(i, j) for (i, j), val in f.items() if val % 2}
        if any(not isinstance(t, int) or t < 0 for key in self.f for t in key):
            raise ValueError('indices must be nonnegative integers')
        self.degree = d = max((i+j for i, j in self.f), default=0)
        self.grid = 1 << (d.bit_length()+1)
        # u^i v^j is bit i+s*j. Spacing prevents carries between rows.
        self.s = s = 3*d+3  # including a*x^2 in _phidual
        self.mask = mask = sum(((1 << (d+1-j))-1) << (s*j) for j in range(d+1))
        self.size = mask.bit_length()
        self.lam = lam = sum(1 << (i+s*j) for i, j in self.f)
        self.La = ((lam >> (s+2)) ^ (lam >> (2*s+1))) & mask
        self.h = ((1 << (s+2)) ^ (1 << (2*s+1))) & mask
        self.l = self.delta = self.r = self.rh = 0
        self.power = 0
        if self.La:
            self._prepare()

    def _mul(self, a, b):
        if not a or not b:
            return 0
        if a.bit_count() > b.bit_count():
            a, b = b, a
        r = 0
        for i in _bits(a):
            r ^= b << i
        return r & self.mask

    def _sq(self, a):
        r = 0
        for i in _bits(a):
            r |= 1 << (i+i)
        return r & self.mask

    def _v(self, a):
        return (a << self.s) & self.mask

    def _u(self, a):
        return (a << 1) & self.mask

    def _w(self, a):
        return ((a << 1) ^ (a << self.s)) & self.mask

    def _uw(self, a):
        return self._u(self._w(a))

    def _h(self, a):
        return ((a << (self.s+2)) ^ (a << (2*self.s+1))) & self.mask

    def _inv(self, t):
        assert t & 1
        y = 1
        b = t ^ 1
        while b:
            y ^= self._mul(y, b)
            b = self._sq(b)
        return y

    def _substitute(self, s):
        y = 0
        for i in reversed(range(1, self.trans.bit_length())):
            y = self._mul(y ^ ((self.trans >> i) & 1), s)
        return y

    def _dual(self, a):
        y = 0
        for i in _bits(a):
            y ^= self.La >> i
        return y & self.basemask

    def _phidual(self, a):
        y = 0
        for i in _bits(a):
            y ^= self.pshift.get(i, 0)
        return y

    def _prepare(self):
        # Work with representatives that are actual polynomials. Dual
        # vectors are Lambda(a*x) evaluated against a monomial basis of W.
        basis = []
        lin = _Linear()
        for i in _bits(self.mask):
            if lin.add((self.La >> i) & self.mask)[0]:
                basis.append(1 << i)
        self.l = l = len(basis)
        self.basis = basis
        self.basemask = sum(basis)
        # Table of Lambda(u^i v^j * x^2).
        self.pshift = {}
        for j in _bits(self.basemask):
            row = (self.La >> (2*j)) & self.mask
            for i in _bits(row):
                self.pshift[i] = self.pshift.get(i, 0) | (1 << j)

        # Lifted basis of hW. The sum over a class is a quadratic Gauss sum.
        modh = _Linear()
        xb = [x for x in basis if modh.add(self._dual(self._h(x)))[0]]
        self.rh = len(xb)
        self._gauss_basis(xb)
        self.trans = _normal_form(self.degree)

        # Stack the equations for the two off-diagonal blocks.
        C = self._dual
        P = self._phidual
        s = self.size
        pack = lambda c,b: c | (b << s)
        G = _Linear()
        for x in basis:
            G.add(pack(C(self._uw(x)), C(self._u(x))), x)
            G.add(pack(C(self._uw(x)), C(self._w(x))), x << s)
        rank_M = len(G)
        self.delta = rank_M - self.rh - l + 1
        assert 0 <= self.delta <= 2
        self.power = rank_M - self.rh + self.r
        for x in basis:
            G.add(pack(C(self._u(x)), C(self._w(x))) << (2*s))
            G.add(pack(C(self._uw(x)), C(self._uw(x))) << (2*s))
        assert len(G) == 2*rank_M

        shifts = [0]
        for x in basis:
            a = pack(C(x) ^ P(self._uw(x)), P(x))
            b = pack(P(self._u(x)), P(self._w(x)))
            rem, label = G.add(a | (b << (2*s)), x << (2*s))
            if rem == 0:
                dt = label >> (2*s)
                if modh.add(C(dt))[0]:
                    shifts += [p ^ label for p in shifts]
        assert len(shifts) <= (1 << self.delta)
        self.shifts = shifts
        self.elim = G

    def _gauss_basis(self, xb):
        # Pairs are lifted basis vectors and their polar functionals.
        def vector(x):
            z = self._h(self._h(x))
            return (x, self._dual(self._mul(z, x)) ^ self._phidual(z))

        def q0(x):
            y = self._h(self._sq(x))
            return _dot(self.La, y ^ self._h(self._sq(y)) ^ self._h(self._mul(y, x)))

        V = [vector(x) for x in xb]
        self.pairs, self.radical = [], []
        while V:
            a, A = V.pop()
            match = next((j for j, (b, _) in enumerate(V) if _dot(A, b)), None)
            if match is None:
                self.radical.append((a, q0(a)))
                continue
            b, B = V.pop(match)
            assert _dot(B, a)
            self.pairs.append((a, q0(a), b, q0(b)))
            for j, (x, X) in enumerate(V):
                ba, bb = _dot(B, x), _dot(A, x)
                V[j] = x ^ (a*ba) ^ (b*bb), X ^ (A*ba) ^ (B*bb)
        self.r = len(self.pairs)

    def _gauss_sign(self, t):
        # Return 0 or the sign of the quadratic sum, omitting 2^(rh-r).
        y = self._substitute(t ^ 1)
        lin = self._dual(self._sq(y)) ^ self._phidual(self._h(y))
        if any(_dot(lin, z) != b for z, b in self.radical):
            return 0
        parity = 0
        for a, i, b, j in self.pairs:
            parity ^= (_dot(lin, a)^i) & (_dot(lin, b)^j)
        return 1 - 2*parity

    def _score(self, H):
        """Conditional sign mean times 2**power at given representative H."""
        p, q, L, S = H
        trh = self._u(q) ^ self._w(S)
        constant = 1 - 2*_dot(self.lam, trh)
        if not self.l:
            return constant
        if (q | S) & 1 or (L & 1) != int(self.l == 1):
            return 0
        c = p ^ self._w(S)
        s = self.size
        C = self._dual
        rhs = C(c) | (C(L ^ S) << s) | (C(S) << (2*s)) | (C(q) << (3*s))
        rem, base = self.elim.add(rhs, save=False)
        if rem:
            return 0
        result = 0
        for shift in self.shifts:
            mask = self.mask
            label = base ^ shift
            m, n, t = label & mask, (label >> s) & mask, label >> (2*s)
            assert t & 1
            sign = self._gauss_sign(t)
            if sign:
                z = self._mul(S, m) ^ self._mul(q, n) ^ self._u(self._sq(m)) ^ self._w(self._sq(n))
                result += sign * (1 - 2*_dot(self.La, self._mul(z, self._inv(t))))
        return result * constant

    def _a(self, H):
        # Multiply on right by A^2, B^2, AB using (G7).
        p, q, L, S = H
        x = self._u(q)
        return (p ^ x ^ self._uw(L), q ^ p ^ x ^ self._w(S),
                L ^ self._u(L) ^ S, S ^ self._u(L))

    def _b(self, H):
        p, q, L, S = H
        x = self._u(q)
        return (p ^ x, q ^ p ^ x, L ^ self._u(L) ^ S ^ p, S ^ self._u(L ^ q))

    def _ab(self, H):
        p, q, L, S = H
        x = p ^ self._u(q) ^ self._w(S)
        return (x, q ^ x ^ self._w(L), L ^ self._v(L) ^ S ^ q, S ^ self._u(L) ^ x)

    def conditional(self, ell, m, n):
        """Mean of (-1)^lambda(trace) in a single (G15) coset."""
        H = 1, 0, 0, 0
        for op, k in [(self._a, ell), (self._b, m), (self._ab, n)]:
            for _ in range(k % self.grid):
                H = op(H)
        return Fraction(self._score(H), 1 << self.power)

    def grid_density(self):
        """Exact prime density, with denominator counting all primes."""
        total = 0
        A = 1, 0, 0, 0
        step = 2 if self.l else 1
        moves = self.grid // step
        if self.l == 1:
            A = self._a(A)
        for _ in range(moves):
            B = self._b(A) if self.l == 1 else A
            for _ in range(moves):
                H = B
                for _ in range(moves):
                    total += self._score(H)
                    for _ in range(step):
                        H = self._ab(H)
                for _ in range(step):
                    B = self._b(B)
            for _ in range(step):
                A = self._a(A)
        return (1 - Fraction(total, (self.grid**3) << self.power))/8


    def _axis(self, a, b, c, stride):
        """Return the two possible low residues and each conditional tail mean.

        Axis equation a=0, scalar coordinate b, third linear form c.
        stride is the bit position of b.
        """
        lin = _Linear()
        for x in self.basis:
            lin.add(self._dual(a(x)), x)
        length = self.l - len(lin)
        p = 1 << (length.bit_length()-1)
        br = 1 << (length*stride)
        rem, lift = lin.add(self._dual(br), save=False)
        assert not rem
        z = br ^ a(lift)
        assert not self._dual(z)
        # Functional on L_j + L_i. z can have total order less than length.
        top = self.degree+length
        phi = 0
        term = c(b(z))
        for k in range(length+2, top+1):
            phi |= _dot(self.lam, term) << k
            term = b(term)
        period = 2 << top.bit_length()
        modulus = 4*p
        assert period % modulus == 0
        v0, v1 = 0, 2
        raw = [0, 0]
        at = [0, 0]
        for j in range(period):
            if j % (2*p) == 0:
                i = (j // (2*p)) % 2
                val = 1-2*_dot(v0, phi)
                raw[i] += val
                if j < modulus:
                    at[i] = val
            v0, v1 = v1, v0 ^ (v1 << 1)
        means = [Fraction(raw[i]*at[i]*modulus, period) for i in range(2)]
        return length, p, means

    def _special(self):
        # For each total degree >=2 all interior functional values agree.
        # The three axis indices n,d,s have a single parity relation.
        d = self.degree
        gamma = sum(1 << j for j in range(2,d+1) if (1,j-1) in self.f)
        ax = [gamma ^ sum(1 << j for j in range(1,d+1) if (0,j) in self.f),
              gamma ^ sum(1 << j for j in range(1,d+1) if (j,0) in self.f),
              gamma]
        val = [[0,0] for _ in ax]
        b0, b1 = 0, 2
        for j in range(self.grid):
            for row, mask in zip(val, ax):
                row[j & 1] += 1-2*_dot(b0,mask)
            b0, b1 = b1, b0 ^ (b1 << 1)
        total = sum(val[0][x]*val[1][y]*val[2][x^y] for x in range(2) for y in range(2))
        return (1-Fraction(2*total,self.grid**3))/8

    def axis_data(self):
        """Axis lengths, leading powers of two, and high-tail weights (n,d,s)."""
        if not self.l:
            return []
        return [self._axis(self._u,self._v,self._w,self.s),
                self._axis(self._v,self._u,self._w,1),
                self._axis(self._w,self._u,self._v,1)]

    def density(self):
        """Exact prime density via eight representatives and three tail sums."""
        if not self.l:
            return self._special()
        (_,p,x),(_,q,y),(_,r,z) = self.axis_data()
        total = Fraction(0)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                for k, c in enumerate(z):
                    weight = a*b*c
                    if weight:
                        ell = k*r - i*p + j*q
                        m = k*r - i*p - j*q
                        n = 2*i*p
                        total += weight*self.conditional(ell,m,n)
        return (1-total/(32*p*q*r))/8


def density(f):
    return Calculator(f).density()
