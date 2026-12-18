"""Direct integer presentations for support.md, independent of the greedy proof."""

import json
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
from math import gcd
from pathlib import Path

import flint


@cache
def rows(n):
    return tuple(product((0, 1), repeat=n))


def subset_sums(a):
    # Same lexicographic order as rows(), including the empty subset.
    values = [0]
    for t in reversed(a):
        values += [x+t for x in values]
    return values


def presentation(q, a):
    relations = [row for row, x in zip(rows(len(a)), subset_sums(a))
                 if x and x % q == 0]
    m = flint.fmpz_mat(relations)
    n = len(a)
    assert m.ncols() == n
    snf = m.snf()
    diag = [int(snf[i, i]) if i < len(relations) else 0 for i in range(n)]
    assert diag[:-1] == [1]*(n-1) and diag[-1] in (0, q), (q, a, diag)
    if diag[-1]:
        return "cyclic"

    basis, dim = m.nullspace()
    assert dim == 1
    b = [int(basis[i, 0]) for i in range(n)]
    scale = gcd(*b)
    b = [v//scale for v in b]
    assert all(b) and gcd(b[0], q) == 1
    unit = a[0]*pow(b[0], -1, q) % q
    assert all((v*unit-w) % q == 0 for v, w in zip(b, a))
    pos, neg = sum(max(v, 0) for v in b), sum(max(-v, 0) for v in b)
    assert max(pos, neg) < q
    assert set(subset_sums(b)) == set(range(-neg, pos+1))
    return "infinite"


def short_lift(q, a, units):
    # For fixed rescaling, each lift is r or r-q. For fixed number of
    # negatives, switching the largest r's minimizes both absolute masses.
    for t in units:
        r = sorted(x*t % q for x in a)
        pos, neg = sum(r), 0
        while neg < q:
            if pos < q:
                return True
            x = r.pop()
            pos -= x
            neg += q-x
    return False


def check():
    records = []
    for q in range(2, 11):
        units = tuple(i for i in range(1, q) if gcd(i, q) == 1)
        for n in (q+1, q+2):
            kinds = Counter()
            for a in combinations_with_replacement(units, n):
                kind = presentation(q, a)
                assert short_lift(q, a, units) == (kind == "infinite")
                kinds[kind] += 1
            records.append(dict(q=q, n=n, cyclic=kinds["cyclic"],
                                infinite=kinds["infinite"]))
            print(records[-1], flush=True)
    examples = []
    for q in range(3, 10):
        for power in (2, 3):
            w = [1]*(q-1)+[q**power-1]*(q-2)
            w.append(-sum(w))
            d = gcd(*(v for v in subset_sums(w) if v % q == 0))
            assert d == q**power
            examples.append(dict(q=q, n=len(w), power=power, gcd=d))
    for p in (5, 7, 11, 13):
        w = [2]*(p-2)+[2-p]*2
        assert not any(x for x in subset_sums(w) if x % p == 0)
    return dict(python_flint=flint.__version__, cases=records,
                total=sum(r["cyclic"]+r["infinite"] for r in records),
                star_gcd=examples, sharp_length_primes=[5, 7, 11, 13])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = check()
    Path(__file__).with_name("support.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print("Presentations checked:", result["total"])
