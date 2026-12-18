"""Exact integer cycle recurrence over multisets of multiplicative cosets."""

import json
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, isqrt, log, prod
from pathlib import Path


def counter(e, p):
    """Group phases into cosets, then delete the cycle of the first label."""
    assert p > 2 and all(p % i for i in range(2, isqrt(p)+1))
    assert e >= 2 and (p-1) % e == 0
    roots = tuple(x for x in range(1, p) if pow(x, e, p) == 1)
    assert len(roots) == e
    rep = [min(x*t % p for t in roots) for x in range(p)]
    reps = sorted(set(rep))
    index = {v: i for i, v in enumerate(reps)}
    lookup = [index[v] for v in rep]
    negative = [lookup[-x] for x in reps]
    n = len(reps)-1
    assert n*e == p-1
    transition = {
        i: [tuple(Counter(lookup[(x-y*t) % p] for t in roots).items())
            for x in reps]
        for i, y in enumerate(reps) if i
    }

    @cache
    def convolution(a):
        if not a:
            return (1,)+(0,)*n
        old = convolution(a[:-1])
        return tuple(sum(old[j]*m for j, m in row) for row in transition[a[-1]])

    @cache
    def cycles(a):
        if not a:
            return ()
        # Anchor one distinguished label; equal colours still have distinct labels.
        runs = tuple(Counter(a[1:]).items())
        records = []
        for sizes in product(*(range(m+1) for _, m in runs)):
            block = (a[0],)+tuple(i for (i, _), k in zip(runs, sizes) for _ in range(k))
            rest = tuple(i for (i, m), k in zip(runs, sizes) for _ in range(m-k))
            choices = prod(comb(m, k) for (_, m), k in zip(runs, sizes))
            z, rem = divmod(convolution(block)[0], e)
            assert not rem
            b = len(block)
            records.append((rest, choices*factorial(b-1), (e-1)*e**(b-1), z))
        return records

    @cache
    def total(a, h):
        if not a:
            return 1
        return sum(mult*(alpha-h*z)*total(rest, h) for rest, mult, alpha, z in cycles(a))

    def evaluate(a):
        r = len(a)
        h = e*r-1
        assert r <= n and tuple(sorted(a)) == a
        value, rem = divmod(total(a, h), h)
        assert value >= 0 and rem == 0
        pairs = sum(negative[x] == y for i, x in enumerate(a) for y in a[:i])
        return value, pairs

    return reps, lookup, evaluate


def compare_ideals():
    data = json.loads(Path(__file__).with_name("rotation.json").read_text(encoding="utf-8"))
    checked = 0
    for case in data["ideals"]:
        e, p, weights = case["e"], case["p"], case["weights"]
        if e*len(weights) > p-1:
            continue
        _, lookup, evaluate = counter(e, p)
        value, _ = evaluate(tuple(sorted(lookup[x] for x in weights)))
        assert value == case["degree"], case
        checked += 1
    return checked


def inspect(e, p, limit):
    reps, _, evaluate = counter(e, p)
    n = len(reps)-1
    for r in range(2, min(n, limit)+1):
        maximum = r*(r-1)//2 if e % 2 == 0 else r*r//4
        values = [(evaluate(a), a) for a in combinations_with_replacement(range(1, n+1), r)]
        assert len(values) == comb(n+r-1, r)
        candidates = {v for (v, z), _ in values if z == maximum}
        assert len(candidates) == 1
        predicted = candidates.pop()
        (other, pairs), witness = min(row for row in values if row[0][1] != maximum)
        ratios = [e*(r-1)*log(v/predicted)/(maximum-z)
                  for (v, z), _ in values if z != maximum and predicted and v]
        row = dict(e=e, p=p, r=r, types=len(values), empty=sum(v == 0 for (v, _), _ in values),
                   predicted=predicted, best_other=other, deficit=maximum-pairs,
                   witness=[reps[x] for x in witness],
                   verdict="strict" if other > predicted else "tie" if other == predicted else "fails")
        if ratios:
            row["scaled_log_gap_range_diagnostic"] = [round(min(ratios), 8), round(max(ratios), 8)]
        yield row


def check():
    checks = compare_ideals()
    records = []
    for e in range(3, 49):
        for n in range(2, 9):
            p = e*n+1
            if not all(p % i for i in range(2, isqrt(p)+1)):
                continue
            records.extend(inspect(e, p, 8))
    summary = dict(ideal_checks_in_range=checks, triples=len(records),
                   types=sum(row["types"] for row in records),
                   empty=sum(row["empty"] for row in records),
                   verdicts=dict(Counter(row["verdict"] for row in records)))
    print(summary, flush=True)
    for row in records:
        if row["verdict"] != "strict":
            print(row)
    return dict(summary=summary, records=records)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = check()
    Path(__file__).with_name("extremal.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8")
