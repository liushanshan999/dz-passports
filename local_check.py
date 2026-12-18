"""Check predicted tame cycles using polynomial expansions, not cluster counts."""

import json
from math import gcd
from pathlib import Path

from flint import fmpz_mpoly_ctx, fmpz_poly, nmod_poly


def valuation(c, p):
    if c == 0:
        return float("inf")
    r = 0
    while c % p == 0:
        c //= p
        r += 1
    return r


def polygon(a, p):
    hull = []
    for i, c in enumerate(a):
        if c == 0:
            continue
        v = valuation(c, p)
        while len(hull) >= 2:
            j, w = hull[-1]
            k, u = hull[-2]
            if (v-w)*(j-k) > (w-u)*(i-j):
                break
            hull.pop()
        hull.append((i, v))
    return hull


def two_levels():
    # Positions (0, x, z, 1, (4*x+20*z+2)/27) solve the first moment.
    z, x = fmpz_mpoly_ctx.get(("z", "x")).gens()

    def moment(j):
        return 27**(j-1)*(4*x**j+20*z**j+2)-(4*x+20*z+2)**j

    h = moment(2).resultant(moment(3), "x")
    h = h // h.content()
    a = [int(h[i, 0]) for i in range(7)]
    assert h.degrees() == (6, 0)
    assert fmpz_poly(a).discriminant()
    hull = polygon(a, 5)
    assert hull == [(0, 1), (2, 0), (3, 0), (6, 1)]
    return dict(weights=[1, 4, 20, 2, -27], p=5, ascending=a,
                polygon=hull, inertia=[1, 2, 3])


def passport(entry):
    m = entry["m"]
    p = 2*m+5
    a = entry["ascending"]
    length = m+2
    c = length*(m+1)//2
    hull = polygon(a, p)
    expected = [(0, m+1), (c, 0)]
    if c < len(a)-1:
        expected.append((len(a)-1, 0))
    assert hull == expected
    unit_poly = nmod_poly(a[c:], p)
    assert unit_poly.gcd(unit_poly.derivative()).degree() == 0
    # pi^e = p, y = pi^b * Y; inspect the first two coefficients of
    # p^(-m-1) H(y) in pi. Here e=1 only for the linear m=0 case.
    e = length//gcd(length, 2)
    b = 2//gcd(length, 2)
    rows = [[0]*len(a) for _ in range(2)]
    for i, t in enumerate(a):
        if not t:
            continue
        v = valuation(t, p)
        j = b*i + e*(v-m-1)
        assert j >= 0
        if j < 2:
            rows[j][i] = t//p**v % p
    g, correction = (nmod_poly(row, p) for row in rows)
    assert g.degree() == c and g[0]
    double = g.gcd(g.derivative())
    assert double.gcd(double.derivative()).degree() == 0
    if double.degree():
        assert e > 1 and double.gcd(correction).degree() == 0
    # All multiplicities are 1 or 2 (also exclude inseparable factors).
    assert (g//double).gcd((g//double).derivative()).degree() == 0
    simple = c-2*double.degree()
    assert simple % e == double.degree() % e == 0
    cycles = [e]*(simple//e)+[2*e]*(double.degree()//e)
    theory = ([length//2] if m % 2 == 0 else []) + [length]*((m+1)//2)
    assert cycles == theory
    # sqrt(y) has valuation 1/length. Every colliding marked root
    # is defined after a tame extension of that same degree.
    assert all(length % r == 0 for r in cycles)
    return dict(m=m, p=p, polygon=hull, simple=simple, double=double.degree(),
                initial=list(map(int, g.coeffs())),
                correction=list(map(int, correction.coeffs())) if double.degree() else [],
                unmarked_colliding=cycles, marked_colliding=[length]*(m+1),
                unmarked_discriminant_exponent=c-len(cycles),
                marked_discriminant_exponent=2*c-(m+1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    here = Path(__file__).parent
    records = json.loads((here/"verification.json").read_text(encoding="utf-8"))
    data = dict(nested=two_levels(), passports=[
        passport(records["eliminations"][m]) for m in (0, 1, 3, 4)
    ])
    (here/"local.json").write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")
    print(data)
