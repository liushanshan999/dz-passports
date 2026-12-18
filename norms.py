"""Labeled simple-pole distance norms, including all resonances.

Logarithms are formal: each key q represents log(q). All coefficients
are exact, and the final conversion uses only integer factorization.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, factorial as fac, prod


def add(out, v, scale=1):
    for q, exponent in v.items():
        out[q] += scale*exponent


def factors(v):
    out = Counter()
    for q, exponent in v.items():
        p = 2
        while p*p <= q:
            while q % p == 0:
                out[p] += exponent
                q //= p
            p += 1
        if q > 1:
            out[q] += exponent
    return {p: e for p, e in sorted(out.items()) if e}


def pairs(v):
    return Counter(combinations(v, 2))


@cache
def finite_part(v):
    """(n-1) S^0 per pair of weight types, averaging over equal labels."""
    n = len(v)
    assert n >= 2 and not sum(v) and all(v)
    nums = Counter(v)
    labels = list(nums)
    mult = pairs(v)
    out = {e: Counter() for e in mult}
    offset = Counter()
    for c in product(*(range(nums[x]+1) for x in labels)):
        j = sum(c)
        counts = dict(zip(labels, c))
        q = abs(sum(x*r for x, r in counts.items()))
        if q <= 1:
            continue
        ways = prod(comb(nums[x], r) for x, r in counts.items())
        offset[q] -= ways*fac(j-1)*fac(n-j-1)
        if j < 2:
            continue
        coeff = ways*(n-1)*fac(j-2)*fac(n-j-1)
        for (x, y), den in mult.items():
            cxy = counts[x]*counts[y] if x != y else comb(counts[x], 2)
            out[x, y][q] += (coeff*cxy)//den
            assert (coeff*cxy) % den == 0
    assert all(e % 2 == 0 for e in offset.values())
    for distance in out.values():
        add(distance, {q: e//2 for q, e in offset.items()})
    return out


@cache
def macro(sizes):
    """(n-1)K_ij for a split into higher poles, from an empty star fiber."""
    ell = sum(sizes)-len(sizes)
    star = tuple(sorted([1-a for a in sizes] + [1]*ell))
    data = finite_part(star)
    return {(a, b): {q: F(e, fac(ell)) for q, e in data[1-b, 1-a].items()}
            for a, b in pairs(sizes)}


def edge(a, b):
    return (a, b) if a <= b else (b, a)


@cache
def partitions(v):
    """Unordered zero-sum partitions aggregated by block multisets."""
    if not v:
        return {(): 1}
    nums = Counter(v[1:])
    result = Counter()
    for c in product(*(range(n+1) for n in nums.values())):
        selected = dict(zip(nums, c))
        if v[0] + sum(x*j for x, j in selected.items()):
            continue
        u = (v[0],) + tuple(x for x in nums for _ in range(selected[x]))
        # A canceled pair is the only possible balanced all-equal-modulus block.
        if len(u) > 2 and len(set(map(abs, u))) == 1:
            continue
        rest = tuple(x for x in nums for _ in range(nums[x]-selected[x]))
        ways = prod(comb(nums[x], selected[x]) for x in nums)
        for blocks, mult in partitions(rest).items():
            result[tuple(sorted((u,) + blocks))] += ways*mult
    return result


@cache
def fiber(v):
    """Return L and true S per pair, for sorted nonzero integer residues."""
    n = len(v)
    assert v == tuple(sorted(v)) and n >= 2 and sum(v) == 0 and all(v)
    mult = pairs(v)
    if sum(x for x in v if x > 0) < n-1:
        return 0, {e: Counter() for e in mult}
    total = fac(n-2)
    out = {e: Counter() for e in mult}
    for e in mult:
        add(out[e], finite_part(v)[e], F(mult[e], n-1))
    for blocks, ways in partitions(v).items():
        k = len(blocks)
        if k == 1:
            continue
        inners = [fiber(u) for u in blocks]
        scale = ways*prod((len(u)-1)*l for u, (l, _) in zip(blocks, inners))
        if not scale:
            continue
        m = fac(n-2)//fac(n-k)
        total -= scale*m
        sizes = tuple(map(len, blocks))
        K = macro(tuple(sorted(sizes)))
        for i, u in enumerate(blocks):
            a = sizes[i]
            l, s = inners[i]
            shift = Counter()
            for j, b in enumerate(sizes):
                if j != i:
                    add(shift, K[edge(a, b)], F(b, (n-1)*(a-1)))
            for e, c in pairs(u).items():
                add(out[e], s[e], -F(scale*m*c, l))
                add(out[e], shift, scale*c)
            for j in range(i):
                b = sizes[j]
                coeff = -F(scale, n-1)
                for x, nx in Counter(u).items():
                    for y, ny in Counter(blocks[j]).items():
                        add(out[edge(x, y)], K[edge(a, b)], coeff*nx*ny)
    assert total >= 0
    for e in mult:
        out[e] = {q: F(t, mult[e]) for q, t in out[e].items() if t}
    # w_i times the product of the incident differences is 1 in canonical scale.
    for x, count in Counter(v).items():
        relation = Counter({abs(x): total*count})
        for e in mult:
            if x in e:
                add(relation, out[e], e.count(x)*mult[e])
        assert not factors(relation), (v, x, factors(relation))
    return total, out


def family(m):
    w = tuple(sorted((3, 1, -3, -3) + (2,)*(m+1) + (-2,)*m))
    l, s = fiber(w)
    labels = 2*fac(m)*fac(m+1)
    assert l == labels*((3*m+1)*(m+2)//2)
    ratio = Counter()
    add(ratio, s[-3, -3], F(2, labels))
    add(ratio, s[1, 3], -F(2, labels))
    exponents = factors(ratio)
    assert all(e.denominator == 1 for e in exponents.values())
    sign = (-1)**((m+1)//2)
    norm = sign*prod(F(p)**int(e) for p, e in exponents.items())
    if m == 3:
        assert norm == F(1089, 8)**2
    return norm, {p: int(e) for p, e in exponents.items()}, dict(sorted(ratio.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for m in range(11):
        val, exp, raw = family(m)
        print(m, val, exp, {k: str(t) for k, t in raw.items() if t}, flush=True)
