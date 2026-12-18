"""Exhaust four-label types after scaling; include nonsplit prime-field phases."""

import json
from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb, isqrt
from pathlib import Path


def check(e, p, degree):
    assert p > 4*e-2 and all(p % i for i in range(2, isqrt(p)+1))
    q = p**degree
    assert degree in (1, 2) and (q-1) % e == 0
    # x+p*y encodes x+y*u, with u^2 a quadratic nonresidue.
    d = next(x for x in range(2, p) if pow(x, (p-1)//2, p) == p-1)

    def mul(x, y):
        a, b, c, f = x % p, x//p, y % p, y//p
        return (a*c+d*b*f) % p + p*((a*f+b*c) % p)

    def add(x, y):
        return (x % p+y % p) % p + p*((x//p+y//p) % p)

    def neg(x):
        return (-x) % p + p*((-(x//p)) % p)

    def power(x):
        y = 1
        for _ in range(e):
            y = mul(x, y)
        return y

    h = [x for x in range(1, q) if power(x) == 1]
    assert len(h) == e
    if degree == 2:
        assert any(x >= p for x in h)
    rep = [min(mul(x, t) for t in h) for x in range(q)]
    labels = sorted(set(rep[1:]))
    n = len(labels)
    assert n*e == q-1
    opposite = {x: rep[neg(x)] for x in labels}
    cosets = {x: [mul(x, t) for t in h] for x in labels}
    sums = {}
    for i, x in enumerate(labels):
        for y in labels[i:]:
            row = Counter(add(a, b) for a in cosets[x] for b in cosets[y])
            assert all(row[s] == row[rep[s]] for s in row)
            sums[x, y] = sums[y, x] = row

    def dot(u, v):
        return sum(c*v[x] for x, c in u.items())

    ref = sums[1, opposite[1]]
    energy = dot(ref, ref)
    for (x, y), row in sums.items():
        assert dot(row, row) == dot(sums[x, opposite[x]], sums[y, opposite[y]]) <= energy
    a, b, c = e-1, 2*e-1, 4*e-1
    max_pairs, max_match = (4, 2) if e % 2 else (6, 3)
    minimum = a*b*(3*e-1-max_pairs)-8*a*ref[1]-6*(energy//e)+c*max_match
    assert energy % e == 0 and minimum > 0 and (e != 3 or minimum == 32)
    profiles = Counter()
    next_gap = None
    direct = 0
    ideals = []
    for j, k, l in combinations_with_replacement(labels, 3):
        i = 1
        pairs = sum(opposite[x] == y for x, y in
                    [(i, j), (i, k), (i, l), (j, k), (j, l), (k, l)])
        splits = [(j, k, l), (k, j, l), (l, j, k)]
        matching = sum(opposite[i] == x and opposite[y] == z for x, y, z in splits)
        triples = (sums[i, j][opposite[k]] + sums[i, j][opposite[l]]
                   + sums[k, l][opposite[i]] + sums[k, l][opposite[j]])
        dots = [dot(sums[i, x], sums[opposite[y], opposite[z]]) for x, y, z in splits]
        assert dots[0] == dots[1] == dots[2] <= energy and dots[0] % e == 0
        four = dots[0]//e
        # Check the phase quotient separately, fixing the phase of label i.
        if n <= 18 or j == k or k == l or pairs >= 2:
            assert four == sum(add(add(1, x), add(y, z)) == 0
                               for x, y, z in product(cosets[j], cosets[k], cosets[l]))
            direct += 1
        value = a*b*(3*e-1-pairs) - 2*a*triples - 6*four + c*matching
        loss = [a*b*pairs-2*b*matching, 2*a*triples,
                6*four-3*e*matching, (3*e-1)*matching]
        assert min(loss) >= 0 and value == a*b*(3*e-1)-sum(loss)
        weights = (i, j, k, l)
        if (e, p, degree) == (3, 11, 2) and weights in (
                (1, 1, 10, 10), (1, 1, 1, 10), (1, 1, 1, 1), (1, 2, 3, 4)):
            from rotation_check import moment_degree

            actual = moment_degree(e, p, weights)
            assert actual == value
            ideals.append(dict(weights=weights, degree=actual))
        profiles[f"{pairs},{matching}"] += 1
        if pairs == max_pairs:
            assert value == minimum
        else:
            assert value > minimum, (e, p, degree, j, k, l, value, minimum)
            next_gap = min(next_gap or value, value-minimum)
    assert sum(profiles.values()) == comb(n+2, 3)
    return dict(e=e, p=p, degree=degree, field_size=q, cosets=n,
                normalized_lists=sum(profiles.values()), direct_phase_counts=direct,
                minimum=minimum, next_gap=next_gap, profiles=dict(sorted(profiles.items())),
                ideals=ideals)


def main():
    cases = [check(e, p, 1) for e, p in
             [(3, 13), (3, 61), (4, 17), (4, 73), (5, 31), (6, 37),
              (7, 29), (8, 41), (9, 73), (10, 41), (11, 67), (12, 61)]]
    cases.extend(check(e, p, 2) for e, p in [(3, 11), (4, 19), (5, 19), (6, 23)])
    assert sum(len(x["ideals"]) for x in cases) == 4
    summary = dict(fields_and_orders=len(cases), nonsplit_ideals=4,
                   normalized_lists=sum(x["normalized_lists"] for x in cases),
                   direct_phase_counts=sum(x["direct_phase_counts"] for x in cases),
                   quadratic_extension_lists=sum(x["normalized_lists"] for x in cases
                                                 if x["degree"] == 2))
    print(summary)
    return dict(summary=summary, cases=cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    Path(__file__).with_name("four.json").write_text(
        json.dumps(main(), indent=2)+"\n", encoding="utf-8")
