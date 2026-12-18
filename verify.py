"""Recompute the independent checks and export a reproducible certificate."""

import json
import platform
from fractions import Fraction
from pathlib import Path

import flint

import eliminate
import norms
import product
import trees


def run():
    tree_data = [trees.check(m) for m in range(21)]
    small = []
    for m in range(6):
        entry = eliminate.verify(m)
        assert entry["degree"] == tree_data[m]["count"]
        assert Fraction(entry["norm"]) == product.norm(m)
        assert entry["primes"]["orbit"]["jacobian"] == [0, 1]
        small.append(entry)
        print("Projection and Frobenius:", m, entry["norm"], flush=True)

    comparisons = []
    for m in range(17):
        value, exponents, _ = norms.family(m)
        assert exponents == product.product_exponents(m)
        assert value == product.norm(m)
        comparisons.append(str(value))
        print("Residue recursion and product agree:", m, flush=True)

    kernels = [product.check(m)["kernel"] for m in range(144)]
    assert [m for m, q in enumerate(kernels) if q == 1] == [3, 143]
    return {
        "python": platform.python_version(),
        "python_flint": flint.__version__,
        "meaning": "Indices start at m=0. H coefficients are in ascending powers of y=Delta/4.",
        "trees": tree_data,
        "eliminations": small,
        "recursion_equals_product": comparisons,
        "signed_squarefree_kernels_from_product": kernels,
        "second_pell_case": product.check(143),
        "pell_indices_from_recurrence_only": list(product.pell_indices(6)),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = run()
    path = Path(__file__).with_name("verification.json")
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print("Written:", path.name)
