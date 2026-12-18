"""Enumerate rooted plane trees by signed weights, without using the arm classification."""

from functools import cache
from itertools import product

WEIGHTS = (3, 2, -3, -2)


def charge(v):
    return sum(a*b for a, b in zip(WEIGHTS, v))


@cache
def count(v):
    """Counts: all trees, mirrors fixing all vertices, mirrors moving white 3s.

    The edge to the parent has signed weight charge(v). The parent edge
    breaks the cyclic order at the root. At most two children can remain.
    """
    q = charge(v)
    if not q or abs(q) > 3:
        return 0, 0, 0
    total = fixed = swap = 0
    for index, w in enumerate(WEIGHTS):
        if not v[index] or q*w <= 0 or abs(q) > abs(w):
            continue
        rest = tuple(n - (i == index) for i, n in enumerate(v))
        if not any(rest):
            total += 1
            fixed += 1
            continue
        if w == q:
            continue
        a, b, c = count(rest)
        total += a
        fixed += b
        swap += c
        if abs(w-q) != 2:
            continue
        for left in product(*(range(n+1) for n in rest)):
            if 2*charge(left) != q-w:
                continue
            right = tuple(x-y for x, y in zip(rest, left))
            size = count(left)[0]
            total += size*count(right)[0]
            if left == right:
                # One subtree is arbitrary and the other must be its mirror.
                if left[2]:
                    swap += size
                else:
                    fixed += size
    return total, fixed, swap


def check(m):
    n, fixed, swaps = count((1, m+1, 2, m))
    assert (n, fixed, swaps) == ((3*m+1)*(m+2)//2, 2*m+1, (m+1)//2)
    pairs, rem = divmod(n-fixed-swaps, 2)
    assert not rem
    return dict(m=m, degree=2*m+6, count=n, real=fixed+swaps,
                real_swapping=swaps, conjugate_pairs=pairs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for m in range(21):
        print(check(m))
