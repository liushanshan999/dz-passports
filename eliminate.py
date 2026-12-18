"""Independent projection onto Delta = (r-s)^2. Uses only FLINT."""

from fractions import Fraction
from math import comb, prod, factorial, isqrt
from itertools import combinations

from flint import (fmpz_mpoly_ctx, fmpz_poly, nmod_poly, fq_default_ctx,
                   fq_default_poly_ctx, fmpz_mod_poly_ctx)


def det(rows):
    """Fraction-free elimination in the bivariate polynomial ring."""
    a = [list(row) for row in rows]
    prev = 1
    for k in range(len(a)-1):
        pivot = a[k][k]
        assert pivot
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                tmp = a[i][j]*pivot - a[i][k]*a[k][j]
                if k:
                    tmp, rem = divmod(tmp, prev)
                    assert not rem
                a[i][j] = tmp
        prev = pivot
    return a[-1][-1]


def expand(m):
    """Coefficient data for B=1+2xt+(x^2-y)t^2, Delta=4y."""
    ctx = fmpz_mpoly_ctx.get(("x", "y"))
    x, y = ctx.gens()
    b = x*x-y
    # Coefficients of B(4t)^(3/2) / sqrt(1-4t).
    series = []
    for n in range(2*m+4):
        u = 0
        for j in range(n//2+1):
            for i in range(n-2*j+1):
                k = n-i-2*j
                c = Fraction(prod(2*(3-2*r) for r in range(i+j)), factorial(i+j))
                assert c.denominator == 1
                u += c.numerator*comb(i+j, j)*(2*x)**i*(4*b)**j*comb(2*k, k)
        series.append(u)
    eqs, raw = [], []
    for subset in combinations(range(m+2, 2*m+4), m+1):
        f = det([[series[i-j] for j in range(m+1)] for i in subset])
        raw.append(f)
        f = f // f.content()
        for excluded in (y, b, b+2*x+1):
            while not f % excluded:
                f = f // excluded
        eqs.append(f)
    return series, raw[:2], eqs


def project(eqs):
    g = None
    for f in eqs[1:3]:
        r = eqs[0].resultant(f, "x")
        assert r.degrees()[0] == 0
        coeff = [0]*(r.degrees()[1]+1)
        for (_, j), c in r.terms():
            coeff[j] = c
        h = fmpz_poly(coeff)
        h = h // h.content()
        g = h if g is None else g.gcd(h)
    return g


def reduce_mod(h, p):
    return nmod_poly([int(t) for t in h.coeffs()], p)


def lift_check(m, series, eqs, h, p):
    """Find a nonsingular determinantal point in F_{p^n}."""
    hp = reduce_mod(h, p)
    mod = fmpz_mod_poly_ctx(p)(list(map(int, hp.coeffs()))).monic()
    field = fq_default_ctx(modulus=mod, var="z")
    poly = fq_default_poly_ctx(field)
    y = field.gen() if h.degree() > 1 else field(int(-hp[0]/hp[1]))

    def specialize(f):
        coeffs = [field.zero()]*(1+f.degrees()[0])
        for (i, j), t in f.terms():
            coeffs[i] += int(t)*y**j
        return poly(coeffs)

    line = specialize(eqs[0]).gcd(specialize(eqs[1]))
    assert line.degree() == 1
    x = -line[0]/line[1]
    b = x*x-y
    assert all(t != 0 for t in [y, 4*y-1, b, b+2*x+1])
    assert all(specialize(f)(x) == 0 for f in eqs)
    derivatives = [[specialize(f.derivative(t))(x) for t in ("x", "y")] for f in eqs]
    ij = next((i, j) for i, j in combinations(range(len(eqs)), 2)
              if derivatives[i][0]*derivatives[j][1] != derivatives[i][1]*derivatives[j][0])
    u = [specialize(f)(x) for f in series]
    rows = [[u[i-j] for j in range(1, m+1)] for i in range(m+2, 2*m+2)]
    for j in range(m):
        assert rows[j][j] != 0
        for i in range(j+1, m):
            t = rows[i][j]/rows[j][j]
            for k in range(j, m):
                rows[i][k] -= t*rows[j][k]
    return list(ij)


def witnesses(m, h, series, eqs):
    seen = {}
    n = h.degree()
    for p in range(2*m+9, 20001, 2):
        if any(p % t == 0 for t in range(2, isqrt(p)+1)):
            continue
        hp = reduce_mod(h, p)
        if hp.degree() != n or hp[0] == 0 or hp.gcd(hp.derivative()).degree() > 0:
            continue
        ds = sorted(f.degree() for f, _ in hp.factor()[1])
        rec = dict(p=p, cycles=ds)
        if "orbit" not in seen and len(ds) == 1:
            try:
                ij = lift_check(m, series, eqs, h, p)
            except (AssertionError, StopIteration):
                continue
            seen["orbit"] = dict(**rec, jacobian=ij)
        if ds == [1, n-1]:
            seen.setdefault("primitive", rec)
        if 2 in ds and sum(not d % 2 for d in ds) == 1:
            seen.setdefault("swap", rec)
        leg = pow(int((-1)**n*hp[0]/hp[n]), (p-1)//2, p)
        if leg == p-1 and (n-len(ds)) % 2 == 0:
            seen.setdefault("odd_over_even", rec)
        if "orbit" in seen and (not m or
                ("primitive" in seen and "swap" in seen and
                 (m == 3 or "odd_over_even" in seen))):
            return seen
    raise ValueError((m, seen))


def verify(m):
    series, raw, eqs = expand(m)
    h = project(eqs)
    y = fmpz_poly([0, 1])
    removed = []
    for excluded in (y, 4*y-1):
        k = 0
        while not h % excluded:
            h = h // excluded
            k += 1
        removed.append(k)
    h = h // h.content()
    n = h.degree()
    assert n == (3*m+1)*(m+2)//2
    d = Fraction(int(h[0])*(-4)**n, int(h[n]))
    data = witnesses(m, h, series, raw)
    return dict(m=m, degree=n, removed=removed, norm=str(d), primes=data,
                ascending=list(map(int, h.coeffs())))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for m in range(6):
        info = verify(m)
        info.pop("ascending")
        print(info, flush=True)
