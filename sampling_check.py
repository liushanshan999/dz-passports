"""Exact checks of marked-block factors in sampling-gap.md."""

import json
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import factorial, prod
from pathlib import Path
from random import Random

from outlier_check import subsets


def check(e, r, seed):
    rng = Random(seed)
    full = (1 << r)-1
    g = r-Q(1, e)
    kappa = g/e
    alpha = 1-Q(1, e)
    weights = {}
    for b in subsets(full):
        if b.bit_count() < 2:
            continue
        for state in range(4):
            weights[b, state & b] = Q(rng.randrange(-9, 13), 11)

    def u(b, state):
        return weights.get((b, b & state), 0)

    @cache
    def cycle(mask, state):
        if not mask:
            return Q(1)
        i = mask & -mask
        return sum(factorial(b.bit_count()-1)*(alpha-kappa*u(b, state))*cycle(mask ^ b, state)
                   for b in subsets(mask) if b & i)

    def R(mask, state):
        return cycle(mask, state)/prod(alpha+j for j in range(mask.bit_count()))

    @cache
    def removed(mask):
        n = r-mask.bit_count()
        return R(full ^ mask, 0)*prod(Q(j)/(j-Q(1, e)) for j in range(n+1, r+1))

    one, shared, separate = (defaultdict(list) for _ in range(3))
    for b in subsets(full):
        k = b.bit_count()
        if not b & 1 or k < 2:
            continue
        du = u(b, 1)-u(b, 0)
        one[k].append(du*removed(b))
        if b & 2:
            diff = u(b, 3)-u(b, 2)-du
            shared[k].append(diff*removed(b))
            continue
        for d in subsets(full ^ b):
            if d & 2 and d.bit_count() >= 2:
                separate[k, d.bit_count()].append(du*(u(d, 2)-u(d, 0))*removed(b | d))

    def avg(values):
        return sum(values)/len(values)

    a, b, c, d = [R(full, state) for state in range(4)]
    assert b-a == -kappa/r*sum(map(avg, one.values()))
    common = -kappa*sum((k-1)*avg(v) for k, v in shared.items())
    split = kappa**2*sum(map(avg, separate.values()))
    assert d-c-b+a == (common+split)/(r*(r-1))
    if a*b*c:
        x, y, z = (b-a)/a, (c-a)/a, (d-c-b+a)/a
        assert d*a/(b*c) == 1+(z-x*y)/((1+x)*(1+y))
    return int(split != 0), int(bool(a*b*c))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    rows = []
    for e in (3, 4, 7, 11):
        for r in range(2, 9):
            cases = [check(e, r, 10000*e+100*r+i) for i in range(4)]
            rows.append(dict(e=e, r=r, cases=len(cases),
                             nonzero_split=sum(x for x, _ in cases),
                             ratio_checks=sum(y for _, y in cases)))
    summary = {key: sum(row[key] for row in rows)
               for key in ("cases", "nonzero_split", "ratio_checks")}
    result = dict(input="synthetic signed rational block weights", summary=summary, rows=rows)
    Path(__file__).with_name("sampling.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(summary)
