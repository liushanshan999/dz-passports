"""Integer-only labelled tame inertia, using the balanced partitions formula.

This reference implementation enumerates set partitions, so use small
label sets. Equal weights are still different leaves. A cycle dictionary
maps length to number of cycles, not number of points.
"""

from collections import Counter
from functools import cache
from itertools import product
from math import factorial as fac, gcd, isqrt, lcm, prod


@cache
def partitions(k):
    if not k:
        return ((),)
    result = []
    for pi in partitions(k-1):
        result.append(pi+((k-1,),))
        for i, block in enumerate(pi):
            result.append(pi[:i]+(block+(k-1,),)+pi[i+1:])
    return tuple(result)


@cache
def count(data, p):
    """Formula (7); set p=0 for characteristic zero."""
    k = len(data)
    s = sum(a for a, r in data)
    assert k >= 2 and all(a >= 1 for a, r in data)
    assert not p or p > s-2

    def balanced(block):
        r = sum(data[i][1] for i in block)
        return r % p == 0 if p else r == 0

    assert balanced(range(k))
    total = fac(s-2)//fac(s-k)
    for pi in partitions(k):
        if len(pi) == 1 or not all(map(balanced, pi)):
            continue
        term = (-1)**(len(pi)-1)*(s-1)**(len(pi)-2)
        for block in pi:
            mass = sum(data[i][0] for i in block)
            term *= fac(mass-1)//fac(mass-len(block))
        total += term
    assert total >= 0
    return total


def cycles(weights, p):
    """Use (1)-(3) for a simple-pole fibre and check its total size."""
    assert p >= 2 and all(p % i for i in range(2, isqrt(p)+1))
    assert p > len(weights)-2 and all(weights) and sum(weights) == 0

    def valuation(t):
        if not t:
            return float("inf")
        v = 0
        while t % p == 0:
            v += 1
            t //= p
        return v

    @cache
    def trees(w):
        # Keys are (numerator valuation at this vertex, rotation order).
        result = Counter()
        for pi in partitions(len(w)):
            if len(pi) < 2:
                continue
            parts = [tuple(w[i] for i in block) for block in pi]
            sums = list(map(sum, parts))
            if not any(sums):
                continue
            height = min(map(valuation, sums))
            if not height and len(pi) < len(w):
                continue
            # A subtree may be enumerated before its parent's height is known.
            if valuation(sum(w)) <= height:
                continue
            data = tuple(sorted((len(u), (r//p**height) % p)
                                for u, r in zip(parts, sums)))
            m = count(data, p)
            if not m:
                continue
            children = []
            for part in parts:
                if len(part) == 1:
                    continue
                options = Counter()
                d = len(part)-1
                for (v, e), size in trees(part).items():
                    if v < height:
                        order = lcm(e, d//gcd(height-v, d))
                        options[order] += d*size
                children.append(options.items())
            for entries in product(*children):
                order = lcm(*(e for e, _ in entries))
                result[height, order] += m*prod(t for _, t in entries)
        return result

    total = Counter()
    for (_, e), size in trees(tuple(sorted(weights))).items():
        assert size % e == 0
        total[e] += size//e
    assert sum(e*t for e, t in total.items()) == count(
        tuple((1, w) for w in weights), 0)
    return dict(sorted(total.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    example = cycles((1, 4, 20, 2, -27), 5)
    assert example == {1: 1, 2: 1, 3: 1}
    print("Nested collision:", example)
    for m in range(2):
        w = (3, 1, -3, -3)+(2,)*(m+1)+(-2,)*m
        result = cycles(w, 2*m+5)
        assert result == ({2: 1} if m == 0 else {1: 12, 6: 2})
        print("Labelled passport", m, result)
