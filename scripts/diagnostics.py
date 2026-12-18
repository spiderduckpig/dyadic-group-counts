"""Two sensitivity checks in the manuscript, using exact integer comparisons."""
from math import comb

import binary
import compare


def rank_total(d, omitted):
    """Count the rank-d vertices at exponent 15 by direct threshold matching."""
    D = comb(d + 1, 2)
    if d == 15:
        return 1
    if d == 14:
        return 1 << D
    if d <= 8:
        start = 10 - d
        seed = binary.RANK_END[d] - binary.RANK_END[d - 1]
    else:
        start = 2
        seed = 2 * binary.calc_pairs(d)[d]
    row = {binary.cap(d, start): seed}
    for i in range(start, 15 - d):
        new = {}
        for e, multiplicity in row.items():
            size = (1 << (D + e)) - 1
            cap = min(d, binary.cap(d, i + 1) - e)
            for a in range(1, cap + 1):
                bound = size
                for h in range(1, a + 1):
                    if h in omitted:
                        continue
                    f = min(D, (d*i - e + d*comb(h, 2) - comb(h, 3)) // h)
                    num = compare.gaussian(d, h) << (e + f)
                    bound = min(bound, num // compare.gaussian(a, h) - 1)
                assert 0 <= bound <= size
                key = e + a - 1
                new[key] = new.get(key, 0) + multiplicity * (size - bound)
                size = bound
            key = e + cap
            new[key] = new.get(key, 0) + multiplicity * size
        row = new
    return sum(row.values())


def main():
    assert binary.target135(15) == 135 * 205
    for omitted, bits in [((), 204), ((1,), 208), ((2,), 209), ((1, 2), 217)]:
        total = sum(rank_total(d, omitted) for d in range(1, 16))
        assert 1 << bits <= total < 1 << (bits + 1)
        if not omitted:
            pairs = binary.calc_pairs(15)
            assert total == sum(binary.exact_by_rank(d, pairs)[15 - d] for d in range(1, 16))
        print(f"b = 15, omitted {omitted}, integer part of log2 = {bits}, bound = {total}")

    b, j, k = 4, 3, 15
    assert compare.small(j, k) == 47
    assert sum(compare.triangle(b, r) for r in range(3)) == 28
    assert sum(compare.roots(b, h) for h in range(1, 5)) == 897
    assert compare.psi(b) == 30
    term = compare.refined(b, j, k) * compare.small(j, k)
    generic = 1 << (b*b//4 + b)
    loose, rem = divmod(term * generic**j, compare.psi(b)**j)
    assert rem == 0 and term == 969_706_045_440_000
    assert term < compare.lower(11) < loose
    print("m = 11, (b,j,k) = (4,3,15)")
    print("Term with integer matrix counts", term)
    print("Lower bound", compare.lower(11))
    print("Term with uniform exponential bound", loose)
    print("Both sensitivity checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    main()
