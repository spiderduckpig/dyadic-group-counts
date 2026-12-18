"""Independent audit of the primary binary estimate.

Run from the project root with uv run --locked checks/binary_primary.py.
The primary verifier must already have written data/binary_{states,moments}.csv.
This script imports no project code and makes all decisions with integers.
The alternate formulas are explained in the repository README.
"""

from collections import Counter
from csv import DictReader
from functools import cache
from math import comb, prod
from pathlib import Path


BASE = Path(__file__).resolve().parents[1] / "data"
# Counts by rank, not cumulative catalogue identifiers, from GRPS1024.
RANKS = (0, 1, 9121, 780707, 8055007, 745221348, 48006401770, 726896356, 2965)


def read_rows(name, start, stop):
    with (BASE / name).open(newline="") as stream:
        rows = list(DictReader(stream))
    assert [int(row["b"]) for row in rows] == list(range(start, stop))
    return rows


def orbit_majorants():
    """Compute U from the logarithmic derivative of its Euler product."""
    chi = [0]
    terms = [1]
    for n in range(1, 500):
        chi.append(sum(
            2 * d * 2**(n//d) * (1 + (n % (2*d) == 0))
            for d in range(1, n+1) if n % d == 0
        ))
        val, rem = divmod(sum(chi[i]*terms[n-i] for i in range(1, n+1)), n)
        assert rem == 0
        terms.append(val)
    return terms


@cache
def gaussian(d, h):
    num = prod(2**d-2**x for x in range(h))
    den = prod(2**h-2**x for x in range(h))
    val, rem = divmod(num, den)
    assert rem == 0
    return val


def small(terms):
    results = {b: {} for b in range(11, 54)}
    for d in range(1, 54):
        D = d*(d+1)//2
        if d >= 11:
            results[d][d] = 1
        if 10 <= d < 53:
            results[d+1][d] = 2**D
        depth = max(2, 10-d)
        cap = sum(min(i, d) for i in range(depth))
        states = {cap: RANKS[d] if d < 9 else 2*terms[d]}
        for b in range(d+depth, 54):
            if b >= 11:
                results[b][d] = sum(states.values())
            if b >= 53:
                break
            i = b-d
            cap += min(i, d)
            children = Counter()
            for E, count in states.items():
                if not count:
                    continue
                assert count > 0
                tail = 2**(D+E)-1
                children[E] += count*tail
                budgets = []
                # Move the entire upper tail right by one at each threshold.
                for a in range(1, min(d, cap-E)+1):
                    nullity = a*D-comb(d+2, 3)+comb(d-a+2, 3)
                    dim = min(D, (d*i-E+nullity)//a)
                    budgets.append(gaussian(d, a) * 2**(dim+E))
                    tail = min(tail, min(
                        n//gaussian(a, h) for h, n in enumerate(budgets, 1)
                    )-1)
                    assert tail >= 0
                    children[E+a-1] -= count*tail
                    children[E+a] += count*tail
            assert all(n >= 0 for n in children.values())
            states = children
    rows = read_rows("binary_states.csv", 11, 54)
    for row in rows:
        b = int(row["b"])
        assert set(results[b]) == set(range(1, b+1))
        v = sum(results[b].values())
        assert int(row["upper_bound"]) == v
        assert int(row["rank_with_largest_bound"]) == max(results[b], key=results[b].get)
        assert v**135 < 2**(b*b*(10*b-27))
    print("Small range exact totals and maximizing ranks matched", len(rows), flush=True)


def medium(terms):
    maxima = {b: [] for b in range(54, 500)}
    pairs = 0
    for d in range(1, 500):
        D = d*(d+1)//2
        c = (2*d)//5
        ua = 2*terms[d]
        seed = ua.bit_length()-(ua.bit_count() == 1)
        # Precompute 3-L_ih. Keep all weights and costs integral.
        z = [None, None]
        for i in range(2, 500-d):
            z.append(tuple(
                (h, 3-D+((d+1)*i+d*h*(h-1)//2)//h)
                for h in range(1, min(6, d)+1)
            ))

        def moment(i, w):
            ans = d*w
            for h, offset in z[i]:
                a = 3+(h-1)*w
                b = offset+d*(h if h > w else w)
                x = a if a > b else b
                if x < ans:
                    ans = x
            return ans

        for b in range(max(54, d), 500):
            r = b-d
            if r < 2:
                ans = r*D
            else:
                ans = seed + (r-2)*(D+1)
                if r > 3:
                    ans += sum(moment(i, min(c, r-1-i)) for i in range(2, r-1))
                    # Reverse the sum of residuals by marking 1 <= k <= min(i,d).
                    m = r-1-c
                    for k in range(1, min(d, m-1)+1):
                        j = max(k, 2)
                        ans += (m-j)*(m-j+1)//2
            pairs += 1
            maxima[b].append(ans)
            assert 135*(ans+(b-1).bit_length()) < b*b*(10*b-27)
    rows = read_rows("binary_moments.csv", 54, 500)
    for row in rows:
        b = int(row["b"])
        assert len(maxima[b]) == b
        v = max(maxima[b]) + (b-1).bit_length()
        assert int(row["upper_exponent"]) == v
        assert int(row["rank_with_largest_bound"]) == 1+maxima[b].index(max(maxima[b]))
        assert int(row["slack_times_135"]) == b*b*(10*b-27)-135*v
    print("Medium range exact maxima and slacks matched", len(rows), "exponents", pairs, "rank pairs")
    worst = min((int(row["slack_times_135"]), int(row["b"]),
                 int(row["rank_with_largest_bound"])) for row in rows)
    print("Minimum slack times 135, exponent, rank", worst)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run the audit.")
    counts = orbit_majorants()
    small(counts)
    medium(counts)
    print("Independent primary binary audit passed.")
