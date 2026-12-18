"""Test the rotation count by saturated moment ideals and two partition sums."""

import json
from functools import cache
from itertools import combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path

import sympy as sp

from clusters import count, partitions


@cache
def phases(e, p):
    assert (p-1) % e == 0
    roots = tuple(t for t in range(1, p) if pow(t, e, p) == 1)
    assert len(roots) == e
    return roots


@cache
def block(e, p, a):
    length = len(a)
    choices = weighted = 0
    for tail in product(phases(e, p), repeat=length-1):
        w = tuple(x*t % p for x, t in zip(a, (1,)+tail))
        if sum(w) % p:
            continue
        choices += 1
        weighted += (length-1)*count(tuple((1, x) for x in sorted(w)), p)
    return factorial(length-1)*choices, weighted


@cache
def rotation(e, p, a):
    """Closed formula vs. the positive collision recursion, retaining labels."""
    r = len(a)
    assert r and p > e*r-2 and all(0 < x < p for x in a)
    g = [1]
    for i in range(1, r+1):
        g.append(g[-1]*(e*i-1))
    h = e*r-1
    closed = recursive = g[r-1]
    # Put one extra label in the central block, so it can be empty.
    for pi in partitions(r+1):
        s = len(pi)-1
        if not s or any(len(b) == 1 for b in pi[1:]):
            continue
        center = tuple(a[i-1] for i in pi[0] if i)
        d = len(center)
        f = w = 1
        for b in pi[1:]:
            terms = tuple(a[i-1] for i in b)
            l_b, w_b = block(e, p, terms)
            f *= l_b
            w *= w_b
        closed += (-1)**s*h**(s-1)*g[d]*f
        c = (e*d-1)*rotation(e, p, center) if d else 1
        recursive -= (g[r-1]//g[r-s])*c*w
    assert closed == recursive and closed >= 0, (p, e, a, closed, recursive)
    return closed


def moment_degree(e, p, a, ell=1):
    """Geometric degree via a Groebner basis; no balanced partitions here."""
    r = len(a)
    assert 1 <= ell < e and all(x % p for x in a)
    xs = sp.symbols(f"x1:{r}")
    z = sp.Symbol("z")
    eqs = [a[0]+sum(t*x**(e*j-ell) for t, x in zip(a[1:], xs))
           for j in range(1, r)]
    # Once x_0 = 1 is isolated, Vandermonde excludes all other collisions.
    eqs.append(z*prod(1-x**e for x in xs)-1)
    basis = sp.groebner(eqs, z, *xs, modulus=p, order="grevlex")
    if basis.contains(sp.Integer(1)):
        return 0
    assert basis.is_zero_dimensional
    leaders = [f.LM(order=basis.order).exponents for f in basis.polys]
    bounds = [min(u[i] for u in leaders if u[i] and sum(u) == u[i])
              for i in range(r)]
    return sum(not any(all(i >= j for i, j in zip(m, u)) for u in leaders)
               for m in product(*(range(b) for b in bounds)))


def types(e, p, r):
    roots = phases(e, p)
    reps = sorted({min(t*x % p for t in roots) for x in range(1, p)})
    yield from combinations_with_replacement(reps, r)


def check():
    summary, ideals = [], []
    for e, p, r in [(2, 5, 3), (2, 7, 4), (2, 11, 4),
                    (3, 7, 2), (3, 13, 3), (3, 13, 4), (3, 19, 5),
                    (4, 13, 3), (4, 17, 4), (5, 11, 2), (6, 19, 3)]:
        values = {a: rotation(e, p, a) for a in types(e, p, r)}
        direct = list(values) if e*r <= 10 else []
        if (e, p, r) == (3, 13, 4):
            direct = [(1, 1, 1, 1), (1, 1, 2, 2), (1, 2, 4, 7)]
        if (e, p, r) == (4, 13, 3):
            direct = [(1, 1, 1), (1, 1, 2), (1, 2, 4)]
        for a in direct:
            n = rotation(e, p, a)
            actual = moment_degree(e, p, a)
            assert actual == n, (e, p, a, actual, n)
            ideals.append(dict(e=e, p=p, weights=a, degree=n))
        row = dict(e=e, p=p, r=r, cases=len(values), minimum=min(values.values()),
                   maximum=max(values.values()), empty=list(values.values()).count(0),
                   direct=len(direct))
        print(row, flush=True)
        summary.append(row)
    return dict(sympy=sp.__version__, summary=summary, ideals=ideals,
                total=sum(row["cases"] for row in summary), direct=len(ideals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = check()
    Path(__file__).with_name("rotation.json").write_text(
        json.dumps(data, indent=2)+"\n", encoding="utf-8")
    print("Partition checks:", data["total"], "Saturated ideals:", data["direct"])
