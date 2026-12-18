"""Check the cycle/Gamma identity exactly and certify the character bound via Arb."""

import json
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import factorial, isqrt, prod
from pathlib import Path

from flint import arb, ctx

from clusters import partitions


def check_constants():
    x = Q(49, 60)
    assert sum(x**j/factorial(j) for j in (1, 3, 5)) + (
        x**7 / factorial(7) / (1-Q(1, 72))) < Q(23, 25)
    assert arb.pi() > arb(25)/8
    assert (arb(1)/2+arb(76)/300+arb(68)/400+arb(1)/160
            + arb(16)/5/(arb(9)/2).sqrt() < arb(49)/20)
    assert (arb(184)/500).exp()*(arb(5)/18).sinh() < arb(92)/100
    assert (arb(6)/1023).exp()*(arb(5)/16).sinh() < arb(1)/2
    assert Q(4, 64)+16/(1-Q(1, 32)-Q(2, 5)) < 32
    assert Q(32, 1)/(1-Q(1, 32)) < 34
    assert 3+1+Q(1, 2)/(1-Q(1, 10)) <= 5
    assert 3+2+2/(1-Q(2, 10)) <= 8
    assert arb(2).log()/2-arb(1)/4-arb(5)/1024 > arb(9)/100
    assert arb(2).log()/2-arb(8)/1024 > arb(9)/100
    assert arb(2).log()-arb(1)/4 > arb(44)/100
    assert (-arb(44)/100*64).exp()+2*((-arb(9)/100+arb(34)/1024)*64).exp() < arb(1)/2


@cache
def probability(e, p, weights):
    if not weights:
        return (1,)+(0,)*(p-1)
    last = weights[-1]
    prev = probability(e, p, weights[:-1])
    phases = [x for x in range(1, p) if pow(x, e, p) == 1]
    assert len(phases) == e
    return tuple(sum(prev[(i-x*last) % p] for x in phases) for i in range(p))


def rising(x, n):
    return prod(x+j for j in range(n))


def integral(e, p, a):
    """Use exact phase convolutions and Gamma moments, with no floating integrals."""
    r = len(a)
    alpha = 1-Q(1, e)
    g = r-Q(1, e)
    theta = alpha-g/p
    cycles = gamma = 0
    for pi in partitions(r):
        weight = 1
        for b in pi:
            size = len(b)
            prob = Q(probability(e, p, tuple(a[i] for i in b))[0], e**size)
            fac = factorial(size-1)
            weight *= fac*(alpha-g*prob)
            # For the Gamma representation, the selected blocks form a
            # partial partition. Use a separate enumeration below.
        cycles += weight
    for pi in partitions(r+1):
        # The block of an auxiliary index consists of all uncovered labels.
        k = len(pi[0])-1
        prod_c = Q(1)
        for b in pi[1:]:
            prob = Q(probability(e, p, tuple(a[i-1] for i in b))[0], e**len(b))
            prod_c *= -g*factorial(len(b)-1)*(prob-Q(1, p))
        gamma += rising(theta, k)*prod_c
    assert cycles == gamma
    degree = cycles*e**r/(r*e-1)
    assert degree.denominator == 1 and degree >= 0
    return int(degree)


def verify_record():
    reference = json.loads(Path(__file__).with_name("rotation.json").read_text(encoding="utf-8"))
    known = {(v["e"], v["p"], tuple(v["weights"])): v["degree"] for v in reference["ideals"]}
    for key, expected in known.items():
        assert integral(*key) == expected
    total = 0
    for row in reference["summary"]:
        e, p, r = row["e"], row["p"], row["r"]
        roots = [t for t in range(1, p) if pow(t, e, p) == 1]
        reps = sorted({min(x*t % p for t in roots) for x in range(1, p)})
        vals = [integral(e, p, a) for a in combinations_with_replacement(reps, r)]
        assert (len(vals), min(vals), max(vals), vals.count(0)) == (
            row["cases"], row["minimum"], row["maximum"], row["empty"])
        total += len(vals)
    return {"cycle_equals_gamma": total, "direct_ideals": len(known)}


def prime_divisors(n):
    d = 2
    while d*d <= n:
        if n % d == 0:
            yield d
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        yield n


def bound(p, e):
    assert p > 2 and all(p % t for t in range(2, isqrt(p)+1))
    r, rem = divmod(p-1, e)
    assert not rem and e % 2 == 0 and e >= 1024 and r > e
    factors = list(prime_divisors(p-1))
    root = next(g for g in range(2, p) if all(pow(g, (p-1)//t, p) != 1 for t in factors))
    subgroup = [pow(root, r*i, p) for i in range(e//2)]
    assert pow(root, r*(e//2), p) == p-1
    # Pair h with -h. Accumulate with outward rounded balls, not doubles.
    best = arb(0)
    peak = None
    scale = arb(2)/p
    for j in range(r):
        t = pow(root, j, p)
        v = abs(sum((scale*(x*t % p)).cos_pi() for x in subgroup))*2/e
        assert v < arb(1)/10, (j, v)
        if v > best:
            peak = j
            best = v
        else:
            assert v < best
    return dict(p=p, e=e, max_r=r, h=e*r-1, generator=root, cosets=r,
                prime_divisors=factors, peak_coset=peak, beta=best.str(24),
                required_upper_bound="1/10", precision_bits=ctx.prec)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    ctx.prec = 96
    check_constants()
    data = verify_record()
    print(data, flush=True)
    data["example"] = bound(8404993, 2048)
    print(data["example"])
    Path(__file__).with_name("fourier.json").write_text(
        json.dumps(data, indent=2)+"\n", encoding="utf-8")
