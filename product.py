"""Exact residue product after the t -> 3 degeneration, without elimination.

The squared-distance norm has sign (-1)^ceil(m/2). This module computes
its absolute prime exponents from the *unreduced* product, and separately
computes the predicted square class. Neither uses a polynomial solver.
"""

from collections import Counter
from fractions import Fraction
from math import isqrt, prod


def triangle(n):
    return (n+1)*(n+2)//2 if n >= 0 else 0


def walk(m, u):
    return u*triangle(m+1-u) - (u+1)*triangle(m-u)


def prime_powers(terms):
    """Expand a formal product with small positive integer bases."""
    powers = Counter()
    for q, e in terms.items():
        assert q >= 1
        p = 2
        while p*p <= q:
            while q % p == 0:
                powers[p] += e
                q //= p
            p += 1
        if q != 1:
            powers[q] += e
    return {p: e for p, e in sorted(powers.items()) if e}


def product_exponents(m):
    """Return v_p(|D_m|) using the two inner solutions and Jacobi residues."""
    assert m >= 0
    terms, factorials = Counter(), Counter()
    for u in range(m+2):
        terms[u+3] += triangle(m-u)
        # Extract the coefficient of eps^(-binom(m,2)) at t=3+eps.
        if u != 2:
            terms[abs(2-u)] -= triangle(m-u)
        terms[2*u+3] += walk(m, u)
        terms[abs(1-2*u)] -= walk(m-1, u)

    def binomial(n, r, e):
        assert 0 <= r <= n
        factorials[n] += e
        factorials[r] -= e
        factorials[n-r] -= e

    order = 0
    lost = 0
    for h in range(2, m+1):
        for k in range(m-h+1):
            p = m-h-k+2
            a, b = 2*p, 2*h+1
            order += a-b
            lost += (a-1)*(b-1)//2
            # Divide by (R_A c_A / 2)^(b-1).
            ea = 1-b
            binomial(k+a-1, a-1, ea)
            binomial(k+a+b-2, a-1, ea)
            terms[a-1] += ea
            terms[p] += ea
            terms[p-1] -= ea
            terms[2] -= (4*(p-1)+1)*ea
            # Multiply by (R_B c_B / 2^b)^(a-1).
            eb = a-1
            binomial(k+b-1, b-1, eb)
            binomial(k+a+b-2, b-1, eb)
            terms[h] += eb
            terms[h+1] += eb
            terms[h-1] -= eb
            terms[2] += (1-2*(h-1)-b)*eb

    assert order == -triangle(m-2)
    generic = (m+1)*(m+2)**2*(m+3)//12
    assert generic - lost == (3*m+1)*(m+2)//2
    running = 0
    for n in range(max(factorials, default=0), 1, -1):
        running += factorials[n]
        terms[n] += running
    return prime_powers(terms)


def norm(m):
    return (-1)**((m+1)//2)*prod(Fraction(q)**e
                                for q, e in product_exponents(m).items())


def representative(m):
    assert m >= 0
    return (-1)**((m+1)//2)*(m+1)*((2*m+3) if m % 2 else 2*(2*m+5))


def pell_indices(count):
    x, y = 0, 1
    for _ in range(count):
        x, y = 3*x+2*y, 4*x+3*y
        assert y*y == 2*x*x+1 and x % 2 == 0
        yield x*x-1


def check(m):
    powers = product_exponents(m)
    sign = (-1)**((m+1)//2)
    kernel = sign*prod(q for q, e in powers.items() if e % 2)
    quotient, rem = divmod(representative(m), kernel)
    assert not rem and isqrt(quotient)**2 == quotient
    x = isqrt(m+1)
    y = isqrt(2*m+3)
    assert (kernel == 1) == (x*x == m+1 and y*y == 2*m+3)
    return dict(m=m, degree=2*m+6, count=(3*m+1)*(m+2)//2,
                kernel=kernel, powers=powers)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for index in [*range(11), 143]:
        print(check(index))
    print("Pell indices:", list(pell_indices(6)))
