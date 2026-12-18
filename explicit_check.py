"""Exact stability checks on three prime-field lines, including dependent labels."""

import json
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial, prod
from pathlib import Path

from transfer_check import prime


def counter(e, p):
    """Return an integer cycle count. The three axes are (1,0), (0,1), (1,1)."""
    n, rem = divmod(p-1, e)
    assert not rem and prime(p)
    h = {pow(x, n, p) for x in range(1, p)}
    assert len(h) == e
    reps, idx = [0], [0]*p
    for x in range(1, p):
        if not idx[x]:
            for t in h:
                idx[x*t % p] = len(reps)
            reps.append(x)
    assert len(reps) == n+1
    neg = tuple(idx[-x] for x in reps)
    other = next((i for i in range(1, n+1) if i not in (1, neg[1])), None)

    @cache
    def transitions(i):
        return tuple(tuple(Counter(idx[(x-reps[i]*t) % p] for t in h).items())
                     for x in reps)

    @cache
    def distribution(word):
        if not word:
            return (1,)+(0,)*n
        old = distribution(word[:-1])
        ans = tuple(sum(old[j]*m for j, m in row) for row in transitions(word[-1]))
        assert ans[0]+e*sum(ans[1:]) == e**len(word)
        return ans

    @cache
    def zero(block):
        x, y, z = (distribution(tuple(i for line, i in block if line == j))
                   for j in range(3))
        # Condition on the diagonal sum; each nonzero coset has e elements.
        count = x[0]*y[0]*z[0]+e*sum(x[neg[i]]*y[neg[i]]*z[i] for i in range(1, n+1))
        assert count % e == 0
        return count//e

    @cache
    def cycles(word, conductor):
        if not word:
            return 1
        runs = tuple(Counter(word[1:]).items())
        result = 0
        for sizes in product(*(range(m+1) for _, m in runs)):
            block = (word[0],)+tuple(i for (i, _), k in zip(runs, sizes) for _ in range(k))
            rest = tuple(i for (i, m), k in zip(runs, sizes) for _ in range(m-k))
            choices = prod(comb(m, k) for (_, m), k in zip(runs, sizes))
            b = len(block)
            weight = (e-1)*e**(b-1)-conductor*zero(block)
            result += choices*factorial(b-1)*weight*cycles(rest, conductor)
        return result

    alphabet = {"+": (0, 1), "-": (0, neg[1]), "s": (0, other),
                "x": (1, 1), "y": (1, neg[1]), "z": (2, 1)}

    def evaluate(symbols):
        assert "s" not in symbols or other is not None
        word = tuple(sorted(alphabet[c] for c in symbols))
        r = len(word)
        assert 2 <= r <= n
        value, rem = divmod(cycles(word, e*r-1), e*r-1)
        assert not rem and value > 0
        pairs = sum((line, neg[i]) == v for j, (line, i) in enumerate(word) for v in word[:j])
        lines = sorted(Counter(line for line, _ in word).values(), reverse=True)
        return value, pairs, lines

    return evaluate


def cases(r, odd):
    ref = "+"*((r+1)//2)+"-"*(r//2) if odd else "+"*r
    words = {ref, ref[1:]+"x", "+"*r, "+"*(r-1)+"-", "x"*r}
    if r >= 4:
        words.update((ref[1:]+"s", ref[2:]+"xx", ref[2:]+"xy", ref[2:]+"xz",
                      ref[3:]+"xyz", ref[:r//2]+"x"*(r-r//2), "+"*(r//2)+"s"*(r-r//2)))
    if odd:
        words.update("+"*j+"-"*(r-j) for j in range(r+1))
    return ref, sorted(words)


def check(e, p, r, evaluate):
    assert e**2 >= 625*p and e*r < p
    ref, words = cases(r, e % 2)
    minimum, maximum, _ = evaluate(ref)
    assert maximum == (r*r//4 if e % 2 else comb(r, 2))
    generic = prod(e*j-1 for j in range(1, r))
    c, K, g2 = Q(1, e*(r-1)-1), Q(e*r-1, e**2), Q(p, e**2)
    f = [Q(1)]
    for j in range(r, 0, -1):
        f.append(f[-1]*Q(e*j, e*j-1))
    assert K*f[2]/(r*(r-1)) == c
    rows = []
    for word in words:
        value, pairs, sizes = evaluate(word)
        d = maximum-pairs
        assert d >= 0 and (value == minimum if not d else value > minimum)
        bg = K*e/p*sum((f[b]*(1-Q(sum(comb(s, b) for s in sizes), comb(r, b)))/b
                       for b in range(3, r+1)), Q(0))
        assert 0 <= bg <= Q(505, 100)*c*d
        delta = Q(value-minimum, generic)
        assert abs(Q(value, generic)-1) <= 3*g2
        assert (delta-c*d-bg)**2 <= 400*g2*(c*d)**2
        # For t >= 1, 1-1/t <= log(t) <= t-1. Both endpoints must pass.
        for den in (minimum, value):
            assert (Q(value-minimum, den)-c*d-bg)**2 <= 441*g2*(c*d)**2
        rows.append(dict(word=word, count=str(value), deficit=d, background=str(bg)))
    if e % 2:
        vals = [evaluate("+"*j+"-"*(r-j))[0] for j in range(r+1)]
        assert vals == vals[::-1]
        for a, b, d in zip(vals, vals[1:], vals[2:]):
            assert (Q(d-2*b+a, generic)-2*c)**2 <= 100*g2*c**2
    return dict(e=e, p=p, r=r, reference=ref, generic=str(generic), cases=rows)


def main():
    results = []
    for e, p in ((2502, 10009), (2509, 10037), (3758, 22549), (3755, 22531),
                 (5016, 40129), (5019, 40153), (6258, 62581), (6259, 62591),
                 (7506, 90073), (7531, 90373)):
        evaluate = counter(e, p)
        for r in range(2, (p-1)//e+1):
            results.append(check(e, p, r, evaluate))
    rows = [c for row in results for c in row["cases"]]
    summary = dict(parameters=len(results), lists=len(rows),
                   one_pair_losses=sum(c["deficit"] == 1 for c in rows),
                   mixed=sum(c["background"] != "0" for c in rows),
                   second_differences=sum(x["r"]-1 for x in results if x["e"] % 2))
    print(summary)
    return dict(summary=summary, checks=results)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    Path(__file__).with_name("explicit.json").write_text(
        json.dumps(main(), indent=2)+"\n", encoding="utf-8")
