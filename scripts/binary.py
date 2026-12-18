"""Certify g(2^b) <= 2^(2 b^3/27 - b^2/5) in the ranges of the main proof.

Run from the project root with 'uv run --locked scripts/binary.py'.
No external data files. All decisions use exact integers or fractions.
"""
from __future__ import annotations

import csv
from functools import cache
from math import comb, log2
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SMALL = 53
STOP = 500

# Last group numbers in each rank interval, Burrell's GRPS1024, chapter 2.
RANK_END = (0, 1, 9122, 789829, 8844836, 754066184, 48760467954,
            49487364310, 49487367275, 49487367288, 49487367289)


def clog(n):
    assert n > 0
    return (n-1).bit_length()


def target135(b):
    return 10*b**3 - 27*b*b


def cap(d, i):
    return comb(i, 2) - comb(max(i-d, 0), 2)


@cache
def gaussian(d, h):
    if not h or h == d:
        return 1
    return gaussian(d-1, h-1) + (gaussian(d-1, h) << h)


def exact_tails(d, i, e):
    """Upper tails of nonzero extension classes with annihilator dim >= a."""
    D = comb(d+1, 2)
    K = d*i-e
    tails = [(1 << (D+e))-1]
    marks = []
    for a in range(1, min(d, cap(d, i+1)-e)+1):
        kernel = d*comb(a, 2)-comb(a, 3)
        f = min(D, (K+kernel)//a)
        marks.append(gaussian(d, a) << (e+f))
        bound = min(tails[-1], min(marks[h-1]//gaussian(a, h)-1 for h in range(1, a+1)))
        assert 0 <= bound <= tails[-1]
        tails.append(bound)
    # Assign the whole last tail to the largest possible state.
    tails.append(0)
    return tails


def exact_by_rank(d, pair_counts):
    """Forward accumulation of the dominating extension tree."""
    if d <= 8:
        depth = 10-d
        seed = RANK_END[d]-RANK_END[d-1]
    else:
        depth = 2
        seed = 2*pair_counts[d]
    row = [0]*cap(d, depth)+[seed]
    values = [1, 1 << comb(d+1, 2)] + [None]*(depth-2) + [seed]
    for i in range(depth, SMALL-d):
        new = [0]*(cap(d, i+1)+1)
        for e, count in enumerate(row):
            if count:
                tails = exact_tails(d, i, e)
                for a, (x, y) in enumerate(zip(tails, tails[1:])):
                    new[e+a] += count*(x-y)
        row = new
        values.append(sum(row))
    return values


def small_certificate():
    pairs = calc_pairs(SMALL)
    rows = {d: exact_by_rank(d, pairs) for d in range(1, SMALL+1)}
    with (ROOT/'data'/'binary_states.csv').open("w", newline="") as f:
        tab = csv.writer(f, lineterminator="\n")
        tab.writerow(["b", "upper_bound", "rank_with_largest_bound", "log2_upper", "slack_bits"])
        for b in range(11, SMALL+1):
            ranks = [rows[d][b-d] for d in range(1, b+1)]
            total = sum(ranks)
            assert total**135 < (1 << target135(b)), b
            worst = 1+ranks.index(max(ranks))
            gap = target135(b)/135-log2(total)  # for display only
            tab.writerow([b, total, worst, f"{log2(total):.9f}", f"{gap:.9f}"])
            if b <= 22 or b % 10 == 0 or b == SMALL:
                print(f"b = {b:2d}   worst d = {worst:2d}   log2 upper = {log2(total):11.6f}   margin = {gap:10.6f}")


def calc_pairs(n):
    """Coefficient through degree n of product (1-2x^e)^-2 (1-4x^(2e))^-1."""
    coef = [1]+[0]*n
    for e in range(1, n+1):
        for step, multiplier in ((e, 2), (e, 2), (2*e, 4)):
            for j in range(step, n+1):
                coef[j] += multiplier*coef[j-step]
    return coef


def medium():
    worst = {}
    pairs = calc_pairs(STOP)
    count = 0
    for d in range(1, STOP):
        D = comb(d+1, 2)

        @cache
        def moment(i, w):
            # J_i with the h-minimum restricted to 1 <= h <= 6.
            bound = d*w
            for h in range(1, min(6, d)+1):
                L = D - ((d+1)*i+d*comb(h, 2))//h
                bound = min(bound, 3+max((h-1)*w, d*max(w, h)-L))
            return bound

        for b in range(max(SMALL+1, d), STOP):
            r = b-d
            bound = r*D if r < 2 else clog(2*pairs[d])+(r-2)*(D+1)
            for i in range(2, r-1):
                u = r-i-1
                w = min(u, 2*d//5)
                bound += moment(i, w)+(u-w)*min(i, d)
            slack = target135(b)-135*(bound+clog(b))
            assert slack > 0, (b, d, slack)
            worst[b] = min(worst.get(b, (slack, d)), (slack, d))
            count += 1
        moment.cache_clear()
    assert count == comb(STOP, 2)-comb(SMALL+1, 2)
    with (ROOT/'data'/'binary_moments.csv').open("w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["b", "rank_with_largest_bound", "upper_exponent", "slack_times_135"])
        for b in sorted(worst):
            gap, rank = worst[b]
            w.writerow([b, rank, (target135(b)-gap)//135, gap])
    print("Rank and exponent pairs checked", count)
    print("Least (slack times 135, b, rank)", min((gap,b,d) for b,(gap,d) in worst.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions when checking these estimates.")
    assert sum(RANK_END[i]-RANK_END[i-1] for i in range(1, 11)) == 49_487_367_289
    small_certificate()
    medium()
    print("PASS")
