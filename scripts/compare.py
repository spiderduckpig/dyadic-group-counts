"""Finite certificate for the comparison with the next power of 2.

Run from the project root: uv run --locked scripts/compare.py
Mathematical decisions use only integer and rational arithmetic.
"""
from __future__ import annotations

import csv
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, isqrt, log2, prod
from pathlib import Path

from hashlib import sha256

ROOT = Path(__file__).resolve().parents[1]
COUNTS_HASH = "f5feb7f60315f3bcf82f60ae13c18a852d2146f5d8a7479a84f95944585f87d2"


def order_table():
    body = (ROOT / "data" / "order_counts.csv").read_text(encoding="ascii")
    if sha256(body.encode("ascii")).hexdigest() != COUNTS_HASH:
        raise ValueError("Unexpected order table")
    entries = {int(row["order"]): int(row["count"]) for row in csv.DictReader(body.splitlines())}
    assert set(entries) == set(range(1, 1025))
    return entries


G = order_table()
assert G[1024] == 49_487_367_289

# (|S|, |Out S|) for the nonabelian simple groups through 2^18.
# GAP CTblLib 1.3.8, including the two groups of order 20160.
SIMPLE = (
    (60, 2), (168, 2), (360, 4), (504, 3), (660, 2), (1092, 2),
    (2448, 2), (2520, 2), (3420, 2), (4080, 4), (5616, 2), (6048, 2),
    (6072, 2), (7800, 4), (7920, 1), (9828, 6), (12180, 2), (14880, 2),
    (20160, 2), (20160, 12), (25308, 2), (25920, 2), (29120, 3),
    (32736, 5), (34440, 2), (39732, 2), (51888, 2), (58800, 4),
    (62400, 4), (74412, 2), (95040, 2), (102660, 2), (113460, 2),
    (126000, 6), (150348, 2), (175560, 1), (178920, 2), (181440, 2),
    (194472, 2), (246480, 2), (262080, 6),
)
POWERS = tuple(sorted((w**t, o**t * factorial(t))
                      for w, o in SIMPLE for t in range(1, 4)
                      if w**t <= 1 << 18))


def ceil(x):
    return -(-x // 1)


def B(d):
    return d*(d+1)//2


def R(e, d):
    return B(d) + (d-1)*(e-d)


def L(e, d):
    return d*e*(e-d)//2 - comb(e-d, 2)


def P(m):
    return F(2, 27)*m**3 - F(1, 5)*m*m


def Q(m):
    return F(2, 27)*m**3 - F(4, 9)*m*m


@cache
def binary(b):
    return G[1 << b] if b <= 10 else 1 << ceil(P(b))


@cache
def gl(d):
    return prod((1 << d) - (1 << i) for i in range(d))


@cache
def gaussian(n, k):
    if not 0 <= k <= n:
        return 0
    if k == 0 or k == n:
        return 1
    return gaussian(n-1, k-1) + (gaussian(n-1, k) << k)


def v2(n):
    return (n & -n).bit_length()-1


@cache
def factors(n):
    out = []
    if n % 2 == 0:
        out.append((2, v2(n)))
        n >>= v2(n)
    for p in range(3, isqrt(n)+1, 2):
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out.append((p, e))
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def lower(m):
    """Count spanning quadratic maps with no nonzero central involution direction."""
    def spanning(D, w):
        if D < w:
            return 0
        return prod((1 << D) - (1 << i) for i in range(w))

    value = 0
    for d in range(1, m):
        w = m-d
        good = spanning(B(d), w) - ((1 << d)-1)*spanning(B(d-1), w)
        value += ceil(F(max(good, 0), gl(d)*gl(w)))
    return value


@cache
def triangle(b, r):
    if r == 0:
        return 1
    if b < 2*r:
        return 0
    return ((triangle(b-1, r) << r) +
            ((1 << (b-r)) - (1 << (r-1)))*triangle(b-1, r-1))


@cache
def roots(b, h):
    if h == b:
        return 1
    return max(gaussian(h+l, h)*(roots(b-h, l) << (h*l))
               for l in range(1, min(h, b-h)+1))


@cache
def psi(b):
    if b == 0:
        return 1
    tri = sum(triangle(b, r) for r in range(b//2+1))
    all_roots = sum(roots(b, h) for h in range(1, b+1))
    return max(tri, 1+isqrt(all_roots-1))


@cache
def odd_cost(d, k):
    out = 1
    for p, e in factors(k):
        n = gl(d)
        while n % p == 0:
            n //= p
            out *= p**e
    return out


@cache
def refined(b, j, k):
    total = odd_cost(b, k) << (b*B(j))
    for t in range(b-1):
        per = max(odd_cost(d, k) << ((b-d+t)*B(j)) for d in range(t+1, b))
        total += binary(b-t)*per
    return total*psi(b)**j


@cache
def gl2part(p, h):
    return sum(v2(p**i-1) for i in range(1, h+1))


@cache
def max_two(k):
    """Bound the possible 2-exponent at odd part k for the small-order calculation."""
    c = 0
    for p, e in factors(k):
        for h in range(1, e+1):
            c = max(c, gl2part(p, h)+max_two(k//p**h))
    for w, o in POWERS:
        l = w >> v2(w)
        if k % l == 0:
            c = max(c, v2(w*o)+max_two(k//l))
    return c


@cache
def total(n):
    """Unrestricted bound on g(n)."""
    if n <= 1024:
        return G[n]
    f = factors(n)
    if len(f) == 1:
        p, e = f[0]
        return sum(prod((p**R(i, d)-1)//(p-1) for i in range(d, e))
                   for d in range(1, e+1))
    return kernels(n, False)


def kernels(n, corefree):
    value = 0
    j = v2(n)
    for p, e in factors(n):
        if corefree and p == 2:
            continue
        for h in range(1, e+1):
            q = n//p**h
            if corefree:
                v = gl2part(p, h)
                if j > v+max_two(q >> j):
                    continue
                if q == 1 << j:
                    value += 1 if h == 1 else gaussian(v, j)
                    continue
            actions = (q//(p**(e-h)))//h
            if h == 1:
                actions = prod(r**f for r, f in factors(q) if (p-1) % r == 0)
            value += total(q)*actions*(1+(p**(h*B(e-h))-1)//(p-1))
    if n % 4 == 0:
        for w, o in POWERS:
            if n % w:
                continue
            q = n//w
            if corefree:
                i, v = v2(q), v2(o)
                if i > v+max_two(q >> i):
                    continue
                if q == 1 << i:
                    value += gaussian(v, i)
                    continue
            value += total(q)*o**sum(e for p, e in factors(q))
    return value


@cache
def small(j, k):
    assert k & 1 and k > 1 and (k << j <= 1 << 18 or k < 256)
    if j == 0:
        return total(k)
    if j > max_two(k):
        return 0
    n = k << j
    return min(total(n), kernels(n, True))


@cache
def small_sum(j, z):
    return sum(small(j, k) for k in range(3, 1 << z, 2))


@cache
def odd_rate(z):
    return max([F(0)] + [F(L(e, d), e)-F(19*e, 24)
                for e in range(1, z+1) if 3**e <= (1 << z)
                for d in range(1, e+1)])


def bulk(b, j, z):
    """Bound for quotients, weighted by the cohomology cost of lifting."""
    s = j+z
    if s <= 18 or z <= 8:
        return small_sum(j, z) << (b*B(j))
    if s <= 42:
        even = max(L(j, d)+b*R(j, d) for d in range(min(1, j), j+1))
        exponent = 3*s + F(s*s-j*j, 2) + even + z*odd_rate(z)
    else:
        exponent = (3*s + F(s*s, 2)*max(1, F(s, 60)) +
                    F(j**3, 8) + F(18*z**3, 361) + b*B(j))
    return 1 << ceil(exponent)


def contributions(m):
    for s in range(2, m+1):
        b = m-s
        for j in range(1+min(s-2, (2*s-1)//3)):
            z = s-j
            if s <= 8:
                for k in range(3, 1 << z, 2):
                    h = small(j, k)
                    if h:
                        yield h*refined(b, j, k), (s, b, j, k)
            else:
                n = bulk(b, j, z)
                if n:
                    yield ((n*binary(b)*psi(b)**j) << ((3*b*z+3)//4)), (s, b, j, 0)


def finite():
    for m in range(1, 11):
        g = G[1 << m]
        a = [G[n] for n in range(1, 1 << m)]
        assert (max(a) < g if m > 1 else max(a) == g)
        assert (sum(a) < g if m >= 7 else sum(a) == g if m == 1 else sum(a) > g)
        print(f"m = {m:2d}: max {max(a):10d}, sum {sum(a):12d}, endpoint {g:14d}")
    print(" m    log2 upper   log2 lower     slack    largest term (s,b,j,k), k=0 for a batch")
    margins = []
    with (ROOT / "data" / "comparison.csv").open("w", newline="") as out:
        rows = csv.writer(out, lineterminator="\n")
        rows.writerow(["m", "log2_upper", "log2_lower", "gap_bits", "s", "b", "j", "k",
                       "exact_upper_through_20", "exact_lower_through_20"])
        for m in range(11, 110):
            # Use an integer decision. The logarithms are for display only.
            u = sum(binary(i) for i in range(m-1))
            largest = (0, ())
            for size, label in contributions(m):
                u += size
                largest = max(largest, (size, label))
            lo = lower(m)
            assert u < lo, m
            gap = log2(lo)-log2(u)
            margins.append((gap, m))
            if m <= 22 or m % 10 == 0 or m == 109:
                print(f"{m:3d}  {log2(u):12.4f} {log2(lo):12.4f} {gap:9.4f}   {largest[1]}")
            rows.writerow([m, f"{log2(u):.9f}", f"{log2(lo):.9f}", f"{gap:.9f}", *largest[1],
                           u if m <= 20 else "", lo if m <= 20 else ""])
    print("Smallest gaps (bits, m)", sorted(margins)[:3])


def tail():
    # Useful auxiliary inequalities. The infinite comparisons are in the text.
    for b in range(11):
        upper = P(b)+3
        assert binary(b)**upper.denominator <= 1 << upper.numerator
    assert 3**12 > 2**19
    assert len(SIMPLE) == 41 and 60**4 > 2**18
    for size, outer in SIMPLE:
        assert (1 << (2*v2(size))) < size
        for t in range(1, 8):
            if size**t <= 1 << 42:
                assert (outer**t * factorial(t))**2 <= size**t
    assert 60**8 > 2**42
    assert 42**2 < 2048
    # Numerical constants in the tail estimate for m >= 110.
    c = F(2, 27)-F(18, 361)
    assert c > F(3, 125) and c > F(1, 120)
    assert F(17, 18)**2 < 4*F(3, 125)*10
    assert F(7, 300)*96**2 - F(35, 18)*96 > 28
    assert F(2, 45)*50**2 - F(35, 18)*50 > F(138, 10)
    assert F(1, 18)-F(11, 45*60) > F(1, 20)
    assert F(77, 36)+F(1, 240) < F(13, 6)
    assert (c-F(1, 120))*60**2-F(4, 9)*60-F(13, 4)-F(3, 60) > 27
    assert F(845, 36) < 27
    assert F(1, 8)*F(2, 3)**3 + F(18, 361)*F(1, 3)**3 < F(18, 361)
    print("Tail constants verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions when running the proof.")
    tail()
    finite()
    print("PASS")
