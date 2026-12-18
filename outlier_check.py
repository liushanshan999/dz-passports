"""Exact masked Gamma and dependent-block checks; harmonic-gap diagnostics."""

import json
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import comb, factorial, log1p, prod
from pathlib import Path

from transfer_check import prime


def subsets(mask):
    sub = mask
    while sub:
        yield sub
        sub = (sub-1) & mask
    yield 0


def check_mixed(e, p, core, outside):
    """Coordinates in K^2, K=F_p. Check (2) and (6) by rational arithmetic."""
    r = len(core)+len(outside)
    assert prime(p) and p > e*r and (p-1) % e == 0
    h = tuple(x for x in range(1, p) if pow(x, e, p) == 1)
    labels = tuple((x, 0) for x in core)+outside
    assert len(h) == e and all(y for x, y in outside)
    full = (1 << r)-1
    s = (1 << len(core))-1
    f = full ^ s
    alpha, g = 1-Q(1, e), r-Q(1, e)
    theta = alpha-g/p

    @cache
    def counts(mask):
        if not mask:
            return {(0, 0): 1}
        i = mask.bit_length()-1
        x, y = labels[i]
        result = Counter()
        for (u, v), n in counts(mask ^ (1 << i)).items():
            for t in h:
                result[(u+x*t) % p, (v+y*t) % p] += n
        return result

    @cache
    def prob(mask):
        return Q(counts(mask).get((0, 0), 0), e**mask.bit_count())

    @cache
    def line(mask):
        return Q(sum(n for (_, y), n in counts(mask).items() if not y), e**mask.bit_count())

    @cache
    def cycle(mask, free):
        if not mask:
            return Q(1)
        i = mask & -mask
        return sum(factorial(b.bit_count()-1)*(alpha-g*(0 if free and b & f else prob(b)))
                   *cycle(mask ^ b, free) for b in subsets(mask) if b & i)

    def rising(x, n):
        return prod(x+j for j in range(n))

    # Coefficient of exp(sum c_B X_B) on a specified set of core labels.
    @cache
    def cover(mask):
        if not mask:
            return Q(1)
        i = mask & -mask
        return sum(-g*factorial(b.bit_count()-1)*(prob(b)-Q(1, p))*cover(mask ^ b)
                   for b in subsets(mask) if b & i)

    @cache
    def extract(core_mask, outer_mask, power):
        if not outer_mask:
            return sum(cover(b)*rising(theta+power, (core_mask ^ b).bit_count())
                       for b in subsets(core_mask))
        i = outer_mask & -outer_mask
        answer = Q(0)
        for c in subsets(outer_mask):
            if not c & i:
                continue
            d = c.bit_count()
            answer += (factorial(d-1)*(alpha-g*line(c)/p)
                       *extract(core_mask, outer_mask ^ c, power+d))
            if not line(c):
                continue
            for b in subsets(core_mask):
                # Nonzero Fourier trace, evaluated by orthogonality in K.
                weight = -g*factorial(d+b.bit_count()-1)*(prob(c | b)-line(c)/p)
                answer += weight*extract(core_mask ^ b, outer_mask ^ c, power)
        return answer

    true, free = cycle(full, False), cycle(full, True)
    assert true == extract(s, f, 0)
    assert free == rising(alpha, len(outside))*extract(s, 0, len(outside))
    assert 0 < true <= free
    scale = Q(e**r, e*r-1)
    assert (true*scale).denominator == (free*scale).denominator == 1
    return int(true*scale), int(free*scale)


def growing(e, r):
    """Coset convolution for one large line; free labels use the shifted background."""
    p = e*r+1
    assert prime(p) and e % 2 == 0
    h = {pow(x, r, p) for x in range(1, p)}
    assert len(h) == e
    reps, idx = [0], [0]*p
    for x in range(1, p):
        if not idx[x]:
            for t in h:
                idx[x*t % p] = len(reps)
            reps.append(x)
    assert len(reps) == r+1
    transitions = [list(Counter(idx[(x-t) % p] for t in h).items()) for x in reps]
    distribution = [1]+[0]*r
    z = [0]
    for _ in range(r):
        distribution = [sum(n*distribution[j] for j, n in row) for row in transitions]
        assert distribution[0] % e == 0
        z.append(distribution[0]//e)

    def value(k):
        # Multiply each degree-b coefficient by e^b to stay integral.
        g = e*r-1
        weights = [0]+[(e-1+e*k)*e**(b-1)-g*z[b] for b in range(1, r-k+1)]
        factors = [1]
        for n in range(1, r-k+1):
            total, falling = 0, 1
            for b in range(1, n+1):
                total += falling*weights[b]*factors[n-b]
                falling *= n-b
            factors.append(total)
        result, rem = divmod(prod(e*j-1 for j in range(1, k+1))*factors[-1], g)
        assert not rem and result > 0
        return result

    ref = value(0)
    differences = []
    for k in (1, 2, 4):
        other = value(k)
        assert other > ref
        harmonic = sum(Q(1, j) for j in range(1, k+1))
        d = comb(r, 2)-comb(r-k, 2)
        differences.append(dict(k=k, pairs_lost=d, count=str(other),
                                harmonic_limit=str(k+harmonic),
                                scaled_log_ratio_diagnostic=round(e*log1p((other-ref)/ref), 9)))
    return dict(e=e, r=r, p=p, reference=str(ref), comparisons=differences)


def main():
    cases = []
    for e, p in [(3, 31), (4, 37), (5, 41)]:
        for k in (1, 2, 3, 4):
            for outside in combinations_with_replacement([(0, 1), (0, p-1), (1, 1), (2, p-1)], k):
                actual, free = check_mixed(e, p, (1, 1, p-1, 2), outside)
                cases.append(dict(e=e, p=p, outside=outside, actual=actual, free=free))
    large = []
    for exponent, lengths in [(1, (8, 16, 32, 64, 128, 256)), (2, (8, 16, 32, 64, 128))]:
        for r in lengths:
            e = r**exponent
            while not prime(e*r+1):
                e += 2
            large.append(growing(e, r))
    pascal = 0
    for r in range(1, 61):
        for k in range(1, r+1):
            assert sum((1-Q(comb(r-k, b), comb(r, b)))/b for b in range(1, r+1)) == sum(
                Q(1, j) for j in range(1, k+1))
            pascal += 1
    summary = dict(mixed_checks=len(cases), strict=sum(x["actual"] < x["free"] for x in cases),
                   harmonic_identities=pascal, growing_comparisons=3*len(large))
    print(summary)
    for row in large:
        print(row["r"], row["e"], [x["scaled_log_ratio_diagnostic"] for x in row["comparisons"]])
    return dict(summary=summary, mixed=cases, growing=large)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    Path(__file__).with_name("outlier.json").write_text(
        json.dumps(main(), indent=2)+"\n", encoding="utf-8")
