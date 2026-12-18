"""Checks of character.md. Only moment_degree computes the geometric ideal."""

import json
from functools import cache
from itertools import combinations, product
from math import factorial, gcd, prod
from pathlib import Path
from random import Random

import sympy as sp

from clusters import partitions
from rotation_check import block, moment_degree, types


def weight(l, u, s):
    return prod(l*j-u for j in range(1, s))


def characters(e, p, n):
    assert n < p and e % p
    return [l for l in range(1, e) if gcd(l, e) == 1
            and all((e*j-l) % p for j in range(1, n))]


@cache
def block_data(e, p, a):
    """T and D, also for nonsplit e=3, p=2 mod 3 via zeta^2=-1-zeta."""
    if (p-1) % e == 0:
        return block(e, p, a)
    assert e == 3 and p % 3 == 2
    b = len(a)
    z = d = 0
    for tail in product(((1, 0), (0, 1), (-1, -1)), repeat=b-1):
        w = tuple((x*i % p, x*j % p) for x, (i, j) in zip(a, ((1, 0),)+tail))
        if any(sum(coord) % p for coord in zip(*w)):
            continue
        z += 1
        # Directly evaluate the ordinary partition formula in two coordinates.
        for pi in partitions(b):
            if all(all(sum(w[i][j] for i in part) % p == 0 for j in (0, 1))
                   for part in pi):
                d += (1-b)**(len(pi)-1)*prod(factorial(len(part)-1) for part in pi)
    return factorial(b-1)*z, d


def sums(e, l, indices, data, recurse):
    """The closed T expansion, collision recursion and direct V-power."""
    n = len(indices)
    g = [1]
    for i in range(1, n+1):
        g.append(g[-1]*(e*i-l))
    h = e*n-l
    closed = recursive = g[n-1]
    for pi in partitions(n+1):
        s = len(pi)-1
        if not s or any(len(b) == 1 for b in pi[1:]):
            continue
        center = tuple(indices[i-1] for i in pi[0] if i)
        d = len(center)
        blocks = [data(tuple(indices[i-1] for i in b)) for b in pi[1:]]
        closed += (-1)**s*h**(s-1)*g[d]*prod(t for t, _ in blocks)
        a = (e*d-l)*recurse(center) if d else 1
        recursive -= (g[n-1]//g[n-s])*a*prod(v for _, v in blocks)
    power = sum(g[len(pi)-1]*prod(1 if len(b) == 1 else
                -data(tuple(indices[i] for i in b))[1] for b in pi)
                for pi in partitions(n))
    assert closed == recursive == power, (e, l, indices, closed, recursive, power)
    return recursive


@cache
def value(e, p, l, a):
    assert l in characters(e, p, len(a))
    result = sums(e, l, a, lambda b: block_data(e, p, b),
                  lambda b: value(e, p, l, b))
    assert result >= 0, (e, p, l, a, result)
    if (e*len(a)-l) % p == 0 and (p-1) % e == 0:
        assert result == 0, (e, p, l, a, result)
    return result


def check_relations(chars, a, evaluate, geometric):
    """Check the positive partition sum and the integer powers separately."""
    for u, l in combinations(chars, 2):
        total = 0
        for pi in partitions(len(a)):
            total += weight(l, u, len(pi))*prod(
                evaluate(l, tuple(a[i] for i in b)) for b in pi)
        assert total == evaluate(u, a), (a, u, l, total)
        if geometric:
            assert total >= weight(l, u, len(a)) > 0

    if 1 in chars:
        # Coefficient of the full set in (1-F_1)^l via subset convolution.
        full = (1 << len(a))-1
        f = [1]+[-evaluate(1, tuple(x for i, x in enumerate(a) if m >> i & 1))
                 for m in range(1, full+1)]
        power = list(f)
        for l in range(2, max(chars)+1):
            new = list(power)
            for m in range(1, full+1):
                b = m
                while b:
                    new[m] += f[b]*power[m ^ b]
                    b = (b-1) & m
            power = new
            if l in chars:
                assert power[full] == -l*evaluate(l, a), (l, a, power[full])


def synthetic():
    """Signed integer T's on *labelled* subsets, unrelated to any field."""
    rng = Random(9447)
    checks = 0
    for e in range(3, 8):
        for n in range(2, 8):
            indices = tuple(range(n))
            weights = {b: rng.randint(-17, 17) for k in range(2, n+1)
                       for b in combinations(indices, k)}

            @cache
            def data(b):
                d = sum((e*(1-len(b)))**(len(pi)-1)*prod(
                    weights.get(tuple(b[i] for i in part), 0) for part in pi)
                    for pi in partitions(len(b)))
                return weights.get(b, 0), d

            @cache
            def evaluate(l, b):
                return sums(e, l, b, data, lambda c: evaluate(l, c))

            chars = list(range(1, e))
            check_relations(chars, indices, evaluate, False)
            checks += len(chars)*(len(chars)-1)//2
    return checks


def main():
    rows, ideals = [], []
    for e, p, n in [(3, 5, 2), (3, 7, 3), (3, 11, 4), (3, 13, 4),
                    (3, 13, 5), (3, 19, 5), (4, 13, 3), (4, 13, 4),
                    (5, 11, 3), (5, 11, 5), (5, 11, 7), (5, 31, 3),
                    (6, 13, 3), (6, 19, 3), (7, 29, 3), (7, 29, 5)]:
        chars = characters(e, p, n)
        lists = list(types(e, p, n)) if (p-1) % e == 0 else [
            (1,)*n, tuple(range(1, n+1)), (1, p-1)*(n//2)]
        direct = (lists if n == 2 or (n == 3 and e <= 4) else
                  [lists[0], lists[-1]] if n == 3 else [])
        if n == 4 and e == 3:
            direct = [(1,)*4, (1, 2, 3, 4) if p == 11 else (1, 2, 4, 7)]
        minima, empty = {}, {}
        for l in chars:
            vals = [value(e, p, l, a) for a in lists]
            minima[l], empty[l] = min(vals), vals.count(0)
            for a in direct:
                actual = moment_degree(e, p, a, l)
                expected = value(e, p, l, a)
                assert actual == expected, (e, p, l, a, actual, expected)
                ideals.append(dict(e=e, p=p, ell=l, weights=a, degree=actual))
        for a in lists:
            check_relations(chars, a, lambda l, b: value(e, p, l, b), True)
        row = dict(e=e, p=p, n=n, characters=chars, lists=len(lists),
                   comparisons=len(lists)*len(chars)*(len(chars)-1)//2,
                   minima=minima, empty=empty)
        print(row, flush=True)
        rows.append(row)
    return dict(sympy=sp.__version__, synthetic_pairs=synthetic(),
                field_pairs=sum(row["comparisons"] for row in rows),
                lists=sum(row["lists"] for row in rows), direct=len(ideals),
                empty_ideals=sum(rec["degree"] == 0 for rec in ideals),
                rows=rows, ideals=ideals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = main()
    Path(__file__).with_name("character.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print({k: v for k, v in result.items() if k not in ("rows", "ideals")})
