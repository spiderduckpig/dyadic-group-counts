"""Independent comparison by a forward sieve over kernel orders."""
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import ceil, isqrt, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIMIT = 2**18


def read_counts():
    data = (ROOT / "data" / "order_counts.csv").read_text(encoding="ascii")
    assert sha256(data.encode("ascii")).hexdigest() == "f5feb7f60315f3bcf82f60ae13c18a852d2146f5d8a7479a84f95944585f87d2"
    rows = data.splitlines()
    assert rows[0] == "order,count,calculation" and len(rows) == 1025
    table = {}
    for i, line in enumerate(rows[1:], 1):
        n, v, _ = line.split(",")
        assert int(n) == i and int(v) > 0
        table[i] = int(v)
    return table


def tri(d):
    return d*(d+1)//2


def rank_relations(e, d):
    return d+(d-1)*(2*e-d)//2


@cache
def rank_budget(e, d):
    return sum(rank_relations(i, d) for i in range(d, e))


@cache
def prime_power(p, e):
    return sum(
        prod((p**rank_relations(i, d)-1)//(p-1) for i in range(d, e))
        for d in range(1, e+1)
    )


@cache
def gaussian(n, h):
    if not 0 <= h <= n:
        return 0
    q, r = divmod(
        prod(2**n-2**i for i in range(h)),
        prod(2**h-2**i for i in range(h))
    )
    assert not r
    return q


def twos(n):
    return (n ^ (n-1)).bit_length()-1


def sieve():
    # Each prime contributes a copy to every multiple of each power.
    fac = [[] for _ in range(LIMIT)]
    for p in range(2, LIMIT):
        if not fac[p]:
            u = p
            while u < LIMIT:
                for i in range(u, LIMIT, u):
                    fac[i].append(p)
                u *= p
    return fac


def exponent_sieve(steps):
    # For each odd part w retain the largest two-exponent contribution.
    costs = {}
    for n, p, h, v, outer in steps:
        if p != 2:
            w = n >> twos(n)
            costs[w] = max(costs.get(w, 0), v+twos(n))
    entries = sorted(costs.items())
    M = [0] * LIMIT
    for k in range(1, LIMIT, 2):
        for w, cost in entries:
            if k*w >= LIMIT:
                break
            M[k*w] = max(M[k*w], M[k]+cost)
    # The z <= 8 branch therefore never needs an order outside the sieve.
    assert all((k << M[k]) < LIMIT for k in range(3, 256, 2))
    return M


def forward_counts(table, fac, steps, M):
    # The quotient q is finalized before adding its costs to q times each
    # kernel, which is always larger. Unrestricted and trivial-core counts
    # are accumulated independently, then compared.
    total, free = [0] * LIMIT, [0] * LIMIT
    for q in range(1, LIMIT):
        i = twos(q)
        odd = q >> i
        if q in table:
            total[q] = table[q]
        elif fac[q][0] == fac[q][-1]:
            p, e = fac[q][0], len(fac[q])
            total[q] = prime_power(p, e)
        assert total[q] > 0
        if not i:
            free[q] = total[q]
        elif i > M[odd]:
            free[q] = 0
        else:
            free[q] = min(free[q], total[q])
        if q >= LIMIT//2:
            continue
        for n, p, h, v, outer in steps:
            size = q*n
            if size >= LIMIT:
                break
            if p:
                e = fac[q].count(p)
                if h == 1:
                    actions = prod(r for r in fac[q] if (p-1) % r == 0)
                else:
                    actions = q//(p**e*h)
                classes = 1 + (n**tri(e)-1)//(p-1)
                term = total[q]*actions*classes
            else:
                term = total[q]*outer**len(fac[q])
            if size not in table:
                total[size] += term
            if p == 2 or i > v+M[odd]:
                continue
            if odd > 1:
                free[size] += term
            elif p == 0:
                free[size] += gaussian(v, i)
            elif h > 1:
                free[size] += gaussian(v, i)
            else:
                free[size] += 1
    return total, free


def binary(b, table):
    if b <= 10:
        return table[1 << b]
    return 1 << ((10*b**3-27*b*b+134)//135)


@cache
def linear(d):
    return (1 << (d*(d-1)//2)) * prod((1 << i)-1 for i in range(1,d+1))


def lower_bound(m):
    # Gaussian products count full rank maps up to the target basis change.
    count = 0
    for w in range(1, m):
        d = m-w
        arrays = gaussian(tri(d), w)
        arrays -= (2**d-1) * gaussian(tri(d-1), w)
        if arrays > 0:
            count += (arrays+linear(d)-1)//linear(d)
    return count


@cache
def odd_cost(d, factors):
    value = 1
    for p in factors:
        n = linear(d)
        while not n % p:
            n //= p
            value *= p
    return value


def root_bounds(high):
    # Forward counts by ranks, then the full root recursion by nullities.
    good = [1]
    counts = [1]
    roots = [None]
    for n in range(1, high+1):
        more = [0]*(1+n//2)
        for r, old in enumerate(counts):
            more[r] += old << r
            if 2*r < n-1:
                more[r+1] += old*((1 << (n-1-r))-(1 << r))
        counts = more
        row = [0]*(n+1)
        row[n] = 1
        for h in range(1, n):
            row[h] = max(
                (roots[n-h][u]*gaussian(h+u, u)) << (h*u)
                for u in range(1, min(h,n-h)+1)
            )
        roots.append(row)
        good.append(max(sum(counts), 1+isqrt(sum(row)-1)))
        assert good[-1]**4 <= 1 << (n*n+4*n)
    return good


def profile(table, fac, free, M, high):
    P = [binary(b, table) for b in range(high+1)]
    psi = root_bounds(high)

    @cache
    def small_sum(j, z):
        total = 0
        for k in range(3, 1 << z, 2):
            if j <= M[k]:
                total += free[k << j]
        return total

    @cache
    def refined(b, j, k):
        # Only the elementary abelian group has d=b or t=d.
        factors = tuple(fac[k])
        D = [odd_cost(d, factors) for d in range(b+1)]
        out = D[b] << (b*tri(j))
        best = 0
        for d in range(b-1, 0, -1):
            best = max(best, D[d] << ((b-d)*tri(j)))
            t = d-1
            out += P[b-t]*(best << (t*tri(j)))
        return out

    @cache
    def odd_rate(z):
        return max([Fraction(0)] + [
            Fraction(rank_budget(e,d), e)-Fraction(19*e,24)
            for e in range(1,z+1) if 3**e < 2**z
            for d in range(1,e+1)
        ])

    def bulk(b, j, z):
        s = j+z
        if s <= 18 or z <= 8:
            return small_sum(j,z) << (b*tri(j))
        if s <= 42:
            joint = max(rank_budget(j,d)+b*rank_relations(j,d)
                        for d in range(int(j>0), j+1))
            bits = 3*s + Fraction(s*s-j*j,2) + joint + odd_rate(z)*z
        else:
            bits = (3*s + Fraction(s*s*max(60,s),120)
                    + Fraction(j**3,8)+Fraction(18*z**3,361)+b*tri(j))
        return 1 << ceil(bits)

    def terms(m):
        for b in range(m-1):
            s = m-b
            for z in range(2,s+1):
                j = s-z
                if j >= 2*z:
                    continue
                root_cost = psi[b]**j
                if s <= 8:
                    for k in range(3, 1 << z, 2):
                        if j <= M[k] and (q := free[k<<j]):
                            yield (s,b,j,k), q*root_cost*refined(b,j,k)
                else:
                    cost = bulk(b,j,z)*P[b]*root_cost
                    yield (s,b,j,0), cost << ((3*b*z+3)//4)

    return P, psi, terms
