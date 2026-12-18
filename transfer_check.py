"""Exact small-field checks for growth and projection, plus two gap diagnostics."""

import json
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import factorial, isqrt, log1p, prod
from pathlib import Path


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p)+1))


def ball_sizes(p, e, degree):
    """Use the prime line, or the quadratic rings with z^2=-1 or -1-z."""
    assert prime(p)
    if degree == 1:
        h = {(x, 0) for x in range(1, p) if pow(x, e, p) == 1}
    elif e == 3:
        assert p % 3 == 2
        h = {(1, 0), (0, 1), (p-1, p-1)}
    else:
        assert e == 4 and p % 4 == 3
        h = {(1, 0), (0, 1), (p-1, 0), (0, p-1)}
    q = p**degree
    assert len(h) == e
    steps = {((x-u) % p, (y-v) % p) for (x, y), (u, v) in product(h, repeat=2)}
    ball = {(0, 0)}
    sizes = [1]
    while len(ball) < q:
        ball = {((x+u) % p, (y+v) % p) for (x, y), (u, v) in product(ball, steps)}
        assert len(ball) > sizes[-1]
        sizes.append(len(ball))
    for n in range(1, len(sizes)):
        assert 2*sizes[min(8*n, len(sizes)-1)] >= min(2*q, e*sizes[n])
    return dict(p=p, e=e, degree=degree, sizes=sizes)


def projections(e, p):
    """Every nonvanishing functional, modulo scaling, on selected four-tuples."""
    assert prime(p) and p > 4*e and (p-1) % e == 0
    h = tuple(x for x in range(1, p) if pow(x, e, p) == 1)
    assert len(h) == e

    @cache
    def z(labels):
        first, *tail = labels
        return sum(all((first[i]+sum(v[i]*x for v, x in zip(tail, phases))) % p == 0
                       for i in range(2)) for phases in product(h, repeat=len(tail)))

    def count(a):
        pairs = sum(z(b) for b in combinations(a, 2))
        triples = sum(z(b) for b in combinations(a, 3))
        matches = sum(z((a[0], a[j]))*z(a[1:j]+a[j+1:]) for j in range(1, 4))
        value = ((e-1)*(2*e-1)*(3*e-1-pairs) - 2*(e-1)*triples
                 - 6*z(a)+(4*e-1)*matches)
        return value, pairs

    supports = [b for k in range(2, 5) for b in combinations(range(4), k)]

    def profile(a):
        return {frozenset(b): z(tuple(a[i] for i in b)) for b in supports}

    def loss_bound(before, after):
        assert all(after[b] >= before[b] for b in before)
        added = {b: after[b]-before[b] for b in before if after[b] > before[b]}
        return sum(factorial(len(b)-1)*v*prod((e-1)*j-1 for j in range(1, 5-len(b)))
                   for b, v in added.items() if not any(c < b for c in added))

    first = (1, 0)
    labels = [first, (p-1, 0), (2, 0), (0, 1), (0, p-1), (1, 1), (2, p-1)]
    totals = comparisons = strict = tight = no_pair = 0
    for tail in combinations_with_replacement(labels, 3):
        a = (first,)+tail
        old, pairs = count(a)
        before = profile(a)
        gains = []
        cross = sum(not z((x, y)) and not z((x, (-y[0], -y[1])))
                    for x, y in combinations(a, 2))
        for slope in range(p):
            projected = tuple(((x+slope*y) % p, 0) for x, y in a)
            if (0, 0) in projected:
                continue
            new, after = count(projected)
            assert 0 < new <= old and after >= pairs
            loss = loss_bound(before, profile(projected))
            assert old-new >= loss and (new < old) == (loss > 0)
            tight += old-new == loss > 0
            no_pair += new < old and after == pairs
            strict += new < old
            gains.append(after-pairs)
        assert len(gains) >= p-3
        assert sum(gains)*(p-4) <= len(gains)*e*cross
        totals += 1
        comparisons += len(gains)
    return dict(e=e, p=p, lists=totals, projections=comparisons, strict_decreases=strict,
                tight_positive_bounds=tight, strict_without_pair_gain=no_pair)


def prime_lines(modulus, bound):
    """Compute length-three phase counts, including the nonsplit case L=2."""
    p = bound + (1-bound) % modulus
    while not prime(p):
        p += modulus
    if modulus == 8:
        # The three independent labels admit no zero sum.
        e = (p-1)//4
        subgroup = {pow(x, 4, p) for x in range(1, p)}
        t = sum((-1-x) % p in subgroup for x in subgroup)
        other = 0
        limit = "7/4"
    else:
        assert modulus == 7
        e = 2*(p-1)//7
        subgroup = {pow(x, 7, p) for x in range(1, p)}
        # v^2=d. H consists of the subgroup on the two coordinate lines.
        d = next(x for x in sorted(subgroup) if pow(x, (p-1)//2, p) == p-1)
        s = next(i for i in range(2, p) if d*i % p != 1)

        def orbit(u):
            return {(x, x*u % p) for x in subgroup} | {(x*u*d % p, x) for x in subgroup}

        h, b, c = orbit(0), orbit(1), orbit(s)
        assert len(h) == e and not (h & b or h & c or b & c)
        t = sum(((-1-x) % p, -y % p) in h for x, y in h)
        other = sum(((-1-x) % p, -y % p) in c for x, y in b)
        assert t == sum((-1-x) % p in subgroup for x in subgroup)
        assert other <= 4
        limit = "11/7"
    assert e % 2 == 0 and p > 3*e
    base = (e-1)*(2*e-1)
    ref, value = base-3*(e-1)-2*t, base-2*other
    assert 0 < ref < value
    return dict(p=p, e=e, m=len(subgroup), triple_reference=t, triple_other=other,
                minimum=ref, value=value, predicted_limit=limit,
                scaled_log_ratio_diagnostic=round(e*log1p((value-ref)/ref), 9))


def main():
    balls = [ball_sizes(p, e, f) for p, e, f in
             [(211, 3, 1), (401, 4, 1), (1009, 7, 1), (11, 3, 2), (19, 4, 2)]]
    checks = [projections(e, p) for e, p in [(3, 13), (4, 17), (5, 31), (6, 37)]]
    examples = [prime_lines(modulus, bound) for modulus in [8, 7]
                for bound in [100, 1000, 10000, 100000]]
    summary = dict(balls=len(balls), growth_steps=sum(len(x["sizes"])-1 for x in balls),
                   vector_lists=sum(x["lists"] for x in checks),
                   projections=sum(x["projections"] for x in checks),
                   strict_decreases=sum(x["strict_decreases"] for x in checks),
                   tight_positive_bounds=sum(x["tight_positive_bounds"] for x in checks),
                   strict_without_pair_gain=sum(x["strict_without_pair_gain"] for x in checks),
                   short_list_examples=len(examples))
    print(summary)
    return dict(summary=summary, balls=balls, projection_cases=checks, examples=examples)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    Path(__file__).with_name("transfer.json").write_text(
        json.dumps(main(), indent=2)+"\n", encoding="utf-8")
