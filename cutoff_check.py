"""Finite exact checks of the cutoff derivative and the length-three exception."""

import json
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import factorial, isqrt, prod
from pathlib import Path

from clusters import partitions


def translations(e, p, a):
    """Work with X^p=1. Taking the trace sums nontrivial Fourier frequencies."""
    r = len(a)
    g = r-Q(1, e)
    phases = tuple(x for x in range(1, p) if pow(x, e, p) == 1)
    assert len(phases) == e
    z = tuple(Q((-1)**i*(i+3), i+1) for i in range(r))

    @cache
    def sums(labels):
        if not labels:
            return (1,)+(0,)*(p-1)
        prev = sums(labels[:-1])
        return tuple(sum(prev[(j-a[labels[-1]]*x) % p] for x in phases) for j in range(p))

    @cache
    def coefficient(block):
        b = len(block)
        return -g*factorial(b-1)*(Q(sums(block)[0], e**b)-Q(1, p))

    # Substitute W for exp(-s), with formal differentiation W'=-W.
    # The identity has degree <= r in W and <= r in s after clearing 1/s.
    count = 0
    for s in range(1, r+2):
        for k in range(1, r+2):
            w = Q(k, r+2)

            @cache
            def factors(block):
                b = len(block)
                ell = 1-w*sum(Q(s**i, factorial(i)) for i in range(b))
                derivative = w*Q(s**(b-1), factorial(b-1))
                return coefficient(block)*ell, coefficient(block)*derivative

            # Left: differentiate the partial-partition sum directly.
            value = derivative = Q(0)
            for pi in partitions(r+1):
                v = prod(z[j-1] for j in pi[0] if j)
                dv = 0
                for b in pi[1:]:
                    c, dc = factors(tuple(i-1 for i in b))
                    v, dv = c*v, dc*v+c*dv
                value += v
                derivative += dv

            # Right: build D_s(z+s*psi_1) by deletion in the group ring.
            @cache
            def shifted(labels):
                if not labels:
                    return (Q(1),)+(Q(0),)*(p-1)
                i, tail = labels[0], labels[1:]
                old = shifted(tail)
                out = [z[i]*old[j]+Q(s, e)*sum(old[(j-a[i]*x) % p] for x in phases)
                       for j in range(p)]
                for mask in range(1 << len(tail)):
                    b = (i,)+tuple(x for j, x in enumerate(tail) if mask >> j & 1)
                    rest = tuple(x for x in tail if x not in b)
                    c, _ = factors(b)
                    out = [y+c*t for y, t in zip(out, shifted(rest))]
                return tuple(out)

            coeffs = shifted(tuple(range(r)))
            trace = p*coeffs[0]-sum(coeffs)
            assert p*s*derivative == g*w*((p-1)*value-trace), (p, e, a, s, w)
            count += 1
    return count


def cubic(p):
    """Direct phase enumeration; no cycle formula or count recurrence."""
    h = tuple(x for x in range(1, p) if pow(x, 3, p) == 1)
    assert len(h) == 3
    rep = [min(x*t % p for t in h) for x in range(p)]
    reps = sorted(set(rep[1:]))

    def canonical(a):
        return min(tuple(sorted(rep[x*t % p] for x in a)) for t in reps)

    predicted = {canonical(a) for a in [(1, 1, 1), (1, 1, -1), (1, -1, 1-h[1])]}
    assert len(predicted) == 3
    found = set()
    total = 0
    for b, c in combinations_with_replacement(reps, 2):
        pairs = (rep[-b] == 1)+(rep[-c] == 1)+(rep[-b] == c)
        triples = sum((1+b*x+c*y) % p == 0 for x in h for y in h)
        assert pairs+triples <= 2
        if pairs+triples == 2:
            found.add(canonical((1, b, c)))
        total += 1
    assert found == predicted
    return dict(p=p, normalized_lists=total, minimizing_classes=sorted(found))


def main():
    paths = []
    for e, p, a in [(3, 7, (1, 6)), (3, 13, (1, 1, 1)), (3, 13, (1, 2, 4, 7)),
                    (4, 17, (1, 1, 2, 4)), (3, 19, (1, 1, 1, 18, 18))]:
        paths.append(dict(e=e, p=p, a=a, evaluations=translations(e, p, a)))
    cases = [cubic(p) for p in range(13, 401, 6)
             if all(p % d for d in range(2, isqrt(p)+1))]
    summary = dict(translation_identities=len(paths),
                   exact_evaluations=sum(x["evaluations"] for x in paths),
                   cubic_primes=len(cases), cubic_lists=sum(x["normalized_lists"] for x in cases))
    print(summary)
    return dict(summary=summary, translation=paths, cubic=cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    Path(__file__).with_name("cutoff.json").write_text(
        json.dumps(main(), indent=2)+"\n", encoding="utf-8")
