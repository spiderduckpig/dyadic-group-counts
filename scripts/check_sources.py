"""Cross-check the numerical inputs against three published GAP data sets.

Run with uv run --locked scripts/check_sources.py. Binary data files are
cached locally in sources/. Nothing from the archives is executed.
"""
from hashlib import sha256
from urllib.request import urlopen
from collections import Counter
from pathlib import Path
import gzip
import re
import tarfile

from compare import G, SIMPLE, ROOT, factors
from binary import RANK_END


def download(name, url, expected):
    path = ROOT/"sources"/name
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        with urlopen(url, timeout=120) as stream:
            path.write_bytes(stream.read())
    assert sha256(path.read_bytes()).hexdigest() == expected, name
    return path


def rank_counts():
    path = download("grps1024.html",
                    "https://davidburrell.github.io/GRPS1024/doc/chap2.html",
                    "9f98a4900ff9e2cda77a38879218fefc488d48b82e72656ce7e608f5d3bf367d")
    src = path.read_text(encoding="utf-8")
    endpoints = [0]
    for low, high, rank in re.findall(
            r"^Groups?\s+(\d+)(?:-(\d+))?\s+ha(?:s|ve) rank (\d+) and pclass",
            src, re.M):
        assert int(low) == endpoints[-1]+1
        if int(rank) == len(endpoints):
            endpoints.append(int(high or low))
        else:
            assert int(rank) == len(endpoints)-1
            endpoints[-1] = int(high or low)
    assert tuple(endpoints) == RANK_END
    assert endpoints[-1] == G[1024]
    print("Burrell GRPS1024 rank totals", [v-u for u,v in zip(endpoints,endpoints[1:])])
    return endpoints[-1]


def simple():
    path = download("ctbllib-simple.html",
                    "https://www.math.rwth-aachen.de/homes/Thomas.Breuer/ctbllib/ctbltoc/views/simplebyorder.html",
                    "938072ee30a19018cb734d0f3bfbc68553d918a6b533d8e1cb8f484e8898b0fd")
    groups = []
    for row in re.findall(r"<tr>(.*?)</tr>", path.read_text(encoding="utf-8"), re.S):
        items = re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)
        w = int(items[2])
        if w > 1 << 18:
            break
        out = items[-1]
        order = int(out) if out.isdigit() else {"2<sup>2</sup>": 4,
                "D<sub>12</sub>": 12, "S<sub>3</sub>": 6}[out]
        groups.append((w,order))
    assert tuple(groups) == SIMPLE
    print("GAP CTblLib 1.3.8, simple groups through 2^18:",len(groups))
    return tuple(groups)


def tiny(n):
    """GAP SmallGrp, gap/smlgp1.g, sizes with at most three prime factors."""
    f = [p for p,e in factors(n) for _ in range(e)]
    if len(f) < 2:
        return 1
    if len(f) == 2:
        p, q = f
        return 1 + int(p == q or q%p == 1)
    if len(f) != 3:
        return None
    p, q, r = f
    if p == q == r:
        return 5
    if p == q:
        return 2+2*(r%p == 1)+(r%(p*p) == 1)+(n == 12)
    if q == r:
        return (2 + (q%p == 1)*(2+sum(x <= pow(x,-1,p) for x in range(1,p)))
                + (p != 2 and (q+1)%p == 0))
    return (1+(r%(p*q) == 1)+(r%q == 1)+(q%p == 1)+(r%p == 1)
            +(p-1)*(r%p == 1 and q%p == 1))


def list_size(text, start):
    """Count entries of a GAP list, skipping inner permutation cycles and lists."""
    depth = 0
    total = 1
    for x in text[start:]:
        if x == "]" and not depth:
            return total
        if x in "[(":
            depth += 1
        elif x in "])":
            depth -= 1
        elif x == "," and not depth:
            total += 1
    raise ValueError("unterminated catalogue entry")



def gap_arrays(src, number):
    src = src.split(f"NUMBER_SMALL_GROUPS_FUNCS[ {number} ] := function")[1]
    def line(t):
        return [int(x.strip() or 0) for x in t.split(",")]
    data = []
    for body in re.findall(r"\bc\s*:=\s*\[(.*?)\]\s*;", src, re.S):
        rows = re.findall(r"\[([^][]+)\]", body)
        data.append([line(row) for row in rows] if rows else line(body))
    return data


def prime_times_power(n, arrays):
    """GAP SmallGrp layers 3 and 4, including the four pieces of size 768."""
    f = factors(n)
    assert len(f) == 2
    (p, one), (q, a) = sorted(f, key=lambda item: item[1])
    assert one == 1 and 3 <= a and q in (2,3,5,7)
    if q == 2:
        nil, normal, spec, autos, other = arrays[0]
    else:
        rows = arrays[1]
        i = (3,5,7).index(q)
        nil, normal, spec, autos = rows[0],rows[i+1],rows[i+4],rows[i+7]
        other = []
    out = nil[a-1]
    rank = min(a, dict(factors(p-1)).get(q,0))
    out += sum(row[a-1] for row in normal[:rank])
    if p in spec:
        i = spec.index(p)
        out += autos[i][a-1]
        if i < len(other):
            out += other[i][a-1]
    if q == 3 and p == 13 and a >= 4:
        out += arrays[1][-1][a-1]
    return out

def smallgrp():
    path = download("SmallGrp-1.7.0.tar.gz",
        "https://github.com/gap-packages/SmallGrp/releases/download/v1.7.0/SmallGrp-1.7.0.tar.gz",
        "1bac5dd020d6ce38ec0879495424c964491437991961a5bb82b97f28dd734442")
    table = Counter()
    code = {}
    with tarfile.open(path,"r:gz") as tar:
        for member in tar:
            name = member.name.split("/",1)[-1]
            if not member.isfile():
                continue
            if re.fullmatch(r"small[1-9]/smlgp[1-9]\.g\.gz",name):
                code[int(name[5])] = gzip.decompress(tar.extractfile(member).read()).decode("latin1")
            if not re.match(r"small[25]/(col|sml)\d+\.",name):
                continue
            src = gzip.decompress(tar.extractfile(member).read()).decode("latin1")
            for entry in re.finditer(r"SMALL_GROUP_LIB\[\s*(\d+)\s*\](?:\s*\[\s*\d+\s*\])?\s*:=\s*\[",src):
                if int(entry[1]) <= 1024:
                    table[int(entry[1])] += list_size(src, entry.end())
    how = {n:"SmallGrp lists" for n in table}
    print("Orders counted from GAP group lists",len(table))
    for n, size in table.items():
        assert size == G[n], (n,size,G[n])
    # The very large catalogues publish their counts in the layer headers.
    for n, layer in ((512,7),):
        match = re.search(rf"if size (?:=|<>) {n} then.*?return rec\(.*?number := (\d+)", code[layer], re.S)
        assert match and int(match[1]) == G[n], n
        table[n]=int(match[1])
        how[n]="SmallGrp layer headers"
    computed = 0
    for n in range(1,1025):
        count = tiny(n)
        if count is not None:
            assert count == G[n], n
            table[n] = count
            how[n] = "SmallGrp small-order formula"
            computed += 1
    print("Orders checked via the GAP rules with at most three factors",computed)
    missing = sorted(set(range(1,1025))-set(table))
    arrays = gap_arrays(code[3],11), gap_arrays(code[4],17)
    for n in missing:
        if n != 1024:
            table[n] = prime_times_power(n, arrays)
            how[n] = "SmallGrp layers 3 and 4"
            assert table[n] == G[n], (n,table[n],G[n])
    print("Orders checked via GAP layers 3 and 4",len(missing)-1)

    assert set(table) == set(range(1, 1024))
    return table, how


def main():
    count = rank_counts()
    groups = simple()
    table, how = smallgrp()
    table[1024] = count
    how[1024] = "GRPS1024 ranks"
    assert table == G
    counts = "order,count,calculation\n" + "".join(
        f"{n},{table[n]},{how[n]}\n" for n in range(1, 1025))
    simple_counts = "order,outer_order\n" + "".join(f"{n},{o}\n" for n,o in groups)
    for name,body in [("order_counts.csv", counts), ("simple_orders.csv", simple_counts)]:
        assert (ROOT / "data" / name).read_text(encoding="ascii") == body
        print(name, sha256(body.encode("ascii")).hexdigest())
    print("All three catalogues agree with the inputs.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to check the catalogues.")
    main()
