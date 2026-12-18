"""Check the finite certificate in scripts/compare.py term by term.

Run in the project using uv run --locked checks/audit_primary.py.
The forward sieve and product formulas are those of audit_compare.py.
The simple-group list here is read from a table extracted from GAP CTblLib.
"""
import csv
import sys
from hashlib import sha256
from math import factorial, log2
from xml.etree import ElementTree
import audit_compare as a


def list_groups():
    src = a.ROOT/"sources/ctbllib-simple.html"
    if not src.exists():
        text = (a.ROOT/"data/simple_orders.csv").read_text(encoding="ascii")
        assert sha256(text.encode("ascii")).hexdigest() == (
            "316f1abf3a0cc6ac6eae2a65b193d04c2eec3e2896b901c5ff5707d8c0905951"
        )
        return tuple((int(row["order"]), int(row["outer_order"]))
                     for row in csv.DictReader(text.splitlines()))
    html = src.read_bytes()
    assert sha256(html).hexdigest() == (
        "938072ee30a19018cb734d0f3bfbc68553d918a6b533d8e1cb8f484e8898b0fd"
    )
    html = html.replace(b"&times;",b"&#215;").replace(b"&nbsp;",b"&#160;")
    rows = ElementTree.fromstring(html).iterfind(".//{*}tr")
    pairs = []
    for tr in rows:
        cells = tr.findall("{*}td")
        if not cells or int(cells[2].text) > a.LIMIT:
            continue
        n, tail = int(cells[2].text), cells[-1]
        if len(tail) == 0:
            auto = int(tail.text)
        elif tail[0].tag.endswith("sup"):
            auto = int(tail.text)**int(tail[0].text)
        elif tail.text == "D":
            auto = int(tail[0].text)
        else:
            assert tail.text == "S"
            auto = factorial(int(tail[0].text))
        pairs.append((n,auto))
    assert len(pairs) == 41
    return tuple(pairs)


def steps(fac, pairs):
    for n in range(2, a.LIMIT):
        if fac[n][0] == fac[n][-1]:
            p, h = fac[n][0], len(fac[n])
            v = a.twos(a.linear(h)) if p == 2 else sum(
                a.twos(p**h-p**i) for i in range(h)
            )
            yield n,p,h,v,None
    for n,o in pairs:
        t = 1
        while n**t < a.LIMIT:
            outer = o**t * factorial(t)
            yield n**t,0,t,a.twos(outer),outer
            t += 1


def main():
    order = a.read_counts()
    pairs = list_groups()
    fac = a.sieve()
    catalog = sorted(steps(fac,pairs))
    M = a.exponent_sieve(catalog)
    total,free = a.forward_counts(order,fac,catalog,M)
    P,psi,terms = a.profile(order,fac,free,M,109)
    sys.path.insert(0,str(a.ROOT/"scripts"))
    import compare as p
    assert pairs == p.SIMPLE
    assert tuple((n,o) for n,q,h,v,o in catalog if not q) == p.POWERS
    assert all(M[k] == p.max_two(k) for k in range(1,a.LIMIT,2))
    print("GAP simple groups",len(pairs),"simple powers",len(p.POWERS))
    for n in range(1,a.LIMIT):
        assert total[n] == p.total(n), n
        j = a.twos(n)
        k = n >> j
        if k > 1:
            assert free[n] == p.small(j,k), n
    print("All unrestricted and trivial-core counts agree below",a.LIMIT)
    assert all(P[b] == p.binary(b) for b in range(110))
    assert all(psi[b] == p.psi(b) for b in range(110))
    print("All binary and matrix-root inputs agree through b = 109")
    count = 0
    digest = sha256()
    margins = []
    with (a.ROOT/"data/comparison.csv").open() as f:
        rows = {int(row["m"]):row for row in csv.DictReader(f)}
    assert set(rows) == set(range(11,110))
    for m in range(11,110):
        components = dict(terms(m))
        expected = {key:n for key,n in components.items() if n}
        produced = list(p.contributions(m))
        assert len(produced) == len(expected)
        assert all(n == expected[label] for n,label in produced)
        count += len(produced)
        upper = sum(components.values()) + sum(P[:m-1])
        lower = a.lower_bound(m)
        assert lower == p.lower(m) and upper < lower
        top = max((value,label) for label,value in expected.items())[1]
        row = rows[m]
        assert tuple(map(int,(row[c] for c in "sbjk"))) == top
        assert abs(log2(upper)-float(row["log2_upper"])) < 1e-8
        assert abs(log2(lower)-float(row["log2_lower"])) < 1e-8
        if m <= 20:
            assert int(row["exact_upper_through_20"]) == upper
            assert int(row["exact_lower_through_20"]) == lower
        for n in (m,upper,lower):
            raw = n.to_bytes((n.bit_length()+7)//8)
            digest.update(len(raw).to_bytes(4))
            digest.update(raw)
        margins.append((log2(lower)-log2(upper),m))
    print("All",count,"nonzero terms agree in 11 <= m <= 109")
    print("SHA256 of the exact bound pairs with indices",digest.hexdigest())
    print("Three smallest gaps in bits with exponents",sorted(margins)[:3])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
