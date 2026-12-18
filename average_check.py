"""Nonprimitive phase averages by covering, integer formulas and ideals."""

import json
from functools import cache
from itertools import product
from math import gcd
from pathlib import Path

from character_check import block_data, check_relations, sums, value
from rotation_check import moment_degree, phases, types


@cache
def formal(e, p, l, a):
    return sums(e, l, a, lambda b: block_data(e, p, b), lambda b: formal(e, p, l, b))


def twisted(e, p, l, a):
    d = gcd(e, l)
    small = phases(e//d, p)
    reps = sorted({min(x*y % p for y in small) for x in phases(e, p)})
    assert len(reps) == d and reps[0] == 1
    for tail in product(reps, repeat=len(a)-1):
        b = tuple(x*y % p for x, y in zip(a, (1,)+tail))
        reduced = tuple(sorted(min(x*y % p for y in small) for x in b))
        yield b, value(e//d, p, l//d, reduced)


@cache
def average(e, p, l, a):
    if gcd(e, l) == 1:
        return value(e, p, l, a)
    total = sum(v for _, v in twists(e, p, l, a))
    assert total == formal(e, p, l, a)
    return total


@cache
def twists(e, p, l, a):
    return tuple(twisted(e, p, l, a))


def main():
    rows, ideals = [], []
    for e, p, n in [(4, 5, 3), (4, 13, 3), (4, 13, 5), (4, 13, 7),
                    (6, 7, 3), (6, 7, 5), (6, 13, 3), (6, 13, 4),
                    (8, 17, 2), (8, 17, 4), (9, 19, 3), (10, 11, 3)]:
        chars = [l for l in range(1, e) if all((e*j-l) % p for j in range(1, n))]
        lists = list(types(e, p, n))
        assert 1 in chars and 2 in chars
        comparisons = different = 0
        for a in lists:
            for l in chars:
                d = gcd(e, l)
                if d == 1:
                    continue
                v = average(e, p, l, a)
                assignments = twists(e, p, l, a)
                assert len(assignments) == d**(n-1)
                assert v == sum(t for _, t in assignments)
                different += v != assignments[0][1]*len(assignments)
                comparisons += 1
                if n == 2 or (n == 3 and e <= 6 and a == lists[0]):
                    actual = 0
                    for b, reduced in assignments:
                        degree = moment_degree(e, p, b, l)
                        assert degree == d**(n-1)*reduced
                        ideals.append(dict(e=e, p=p, ell=l, weights=b, degree=degree))
                        actual += degree
                    assert actual == v*len(assignments)
            check_relations(chars, a, lambda l, b: average(e, p, l, b), True)
        rows.append(dict(e=e, p=p, n=n, lists=len(lists), characters=chars,
                         nonprimitive=comparisons, differing_untwisted=different))
        print(rows[-1], flush=True)
    fail = formal(3, 7, 2, (1,)*4)
    assert fail == -12 and value(3, 7, 1, (1,)*4) == 24
    return dict(direct=len(ideals), lists=sum(t["lists"] for t in rows),
                nonprimitive=sum(t["nonprimitive"] for t in rows),
                differing_untwisted=sum(t["differing_untwisted"] for t in rows),
                inadmissible_formal_value=fail, rows=rows, ideals=ideals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = main()
    Path(__file__).with_name("average.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print({k: v for k, v in result.items() if k not in ("rows", "ideals")})
