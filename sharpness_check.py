"""Exact algebra and univariate gcd checks for sharpness.md."""

import json
from itertools import product
from math import comb, factorial
from pathlib import Path

import flint
import sympy as sp
from flint import fmpz_mat, fmpz_poly, nmod_mat, nmod_poly

from character_check import value, weight


def formulas():
    j, m, k, norm = sp.symbols("j m k N")

    def a(i):
        return -i*(k-i+1)/(2*i-1)

    def b(i):
        return i*(k-i+2)*(k-i+1)/(4*(2*i-1))

    def beta(i):
        return -(k+i)*(k-i+1)/(4*(2*i-1)**2)

    assert sp.cancel(b(j)-b(j+1)-(a(j)-a(j+1))*a(j)-beta(j)) == 0
    n = m+1
    c2, c3 = k*(k-1)/2, k*(k-1)*(k-2)/6
    raw_a = beta(n)*norm+c2+2*k*a(n)-k**2/norm
    raw_b = c3+(a(n)+a(n+1))*c2+k*(b(n)+b(n+1)+a(n)*a(n+1))
    raw_b -= k*(c2+k*(a(m)+a(n+1)))/norm
    f, g = norm+4*(2*m+1), (3*m+1)*norm+4*m*(2*m+1)
    h = (2*m-1)*(m-1)*norm+12*(2*m+1)
    first = -m*f*g/(4*(2*m+1)**2*norm)
    second = m**2*(4*m+1)*h/(6*(2*m-1)*(2*m+3)*norm)
    assert sp.cancel(raw_a.subs(k, 2*m)-first) == 0
    assert sp.cancel(raw_b.subs(k, 2*m)-second) == 0
    res = sp.factor(sp.resultant(f*g, h, norm))
    assert sp.expand(res-16*(m-3)*(m-2)*(m+1)*(2*m+1)**4) == 0
    return m, norm, first, second, str(res)


def run(limit=50, max_prime=401):
    m_var, norm, first, second, resultant = formulas()
    rows = []
    for m in range(2, limit+1):
        e = 2*m
        coeffs = [comb(e, i) for i in range(e+1)]
        matrix = [[coeffs[(i+j) % e] for j in range(e)] for i in range(e)]
        f = [-1]+[0]*(e-1)+[1]
        g = [0]+coeffs[1:]
        char_zero = fmpz_poly(f).gcd(fmpz_poly(g)).degree()
        assert char_zero == (2 if e % 6 == 0 else 0)
        assert (char_zero == m-1) == (m == 3)
        if m == 2:
            assert fmpz_mat(matrix).det() == 375
        else:
            # In the Schur complement B depends on the choice of the last
            # vector: x^(n+1) must be corrected by a_(n+1) x^n.
            def minor(rows, cols):
                return int(fmpz_mat([[matrix[i][j] for j in cols] for i in rows]).det())

            n = m+1
            lead = list(range(n))
            det = minor(lead, lead)
            norm_m = sp.Rational(det, minor(range(m), range(m)))
            A = sp.Rational(minor(lead+[n], lead+[n]), det)
            B = sp.Rational(minor(lead+[n], lead+[n+1]), det)
            B -= sp.Rational((n+1)*(e-n), 2*n+1)*A
            assert A == first.subs({m_var: m, norm: norm_m})
            assert B == second.subs({m_var: m, norm: norm_m})
        hits, ranks, tests, largest = [], 0, 0, 0
        for p in sp.primerange(3*m+1, max_prime+1):
            p = int(p)
            z = nmod_poly(f, p).gcd(nmod_poly(g, p)).degree()
            assert z <= m-1 and (z == m-1) == (m == 3 or p == 2*e+1)
            if tests < 3 or z == m-1 or (p-1) % e == 0:
                assert e-nmod_mat(matrix, p).rank() == z
                ranks += 1
            if z == m-1:
                hits.append(p)
            largest = max(largest, z)
            tests += 1
        rows.append(dict(e=e, char_zero=char_zero, primes=tests, ranks=ranks,
                         maximum=largest, equality_primes=hits))

    x = sp.Symbol("x")
    H = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    six = []
    V = 1-6*x
    for b, d in zip(range(2, 6), (1, 4, 36, 480)):
        z = 0
        for tail in product(H, repeat=b-1):
            u, v = 1+sum(t[0] for t in tail), sum(t[1] for t in tail)
            mass = u*u+u*v+v*v
            assert mass <= b*b < 6*b-2
            z += mass == 0
        assert z == (1, 2, 15, 60)[b-2]
        V += 6*d*x**b/factorial(b)
        aux = value(6, 31, 5, (1,)*b)
        main = value(6, 31, 1, (1,)*b)
        assert aux == (24 if b == 5 else 0)
        assert main == weight(5, 1, b)+aux
        six.append(dict(b=b, z=z, D=d, aux=aux, main=main))
    assert sp.series(V**sp.Rational(5, 6), x, 0, 6).removeO() == 1-5*x-x**5
    return dict(sympy=sp.__version__, flint=flint.__version__,
                resultant=resultant, max_prime=max_prime, orders=len(rows),
                minors=len(rows)-1, gcds=sum(row["primes"] for row in rows),
                ranks=sum(row["ranks"] for row in rows), six=six, rows=rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    Path(__file__).with_name("sharpness.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print({k: v for k, v in result.items() if k != "rows"})
