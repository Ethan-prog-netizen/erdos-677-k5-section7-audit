"""Generate the certified lattice for the length-five ratio-four exclusion.

Requires python-flint. The height and index inputs are verified separately
by verify_677_ratio_four_height.gp with its prerequisites. Load the output
matrix before verify_677_ratio_four_lattice.gp to check the exact reduction.
"""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from math import prod
from pathlib import Path

from flint import acb, acb_poly, arb, ctx

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
from search_677_centered import product_residue_candidates

SCALE_BITS = 15104
INPUT_BITS = SCALE_BITS + 24
SEARCH_BITS = 23479

POLYNOMIAL = [144, 64, 0, -200, 0, 64, 9]
ROOT_CENTERS = [(-6604, 0), (-2114, 0), (-458, -691), (-458, 691), (1261, -279), (1261, 279)]
COMPONENTS = ("p", "left", "right", "g1", "g2", "g3", "g4", "cusp")


def roots_for_integration(bits):
    tolerance = arb(2) ** (-bits - 50)
    raw = acb_poly(POLYNOMIAL).roots(tol=tolerance, maxprec=ctx.prec * 2)
    ordered = []
    for real, imag in ROOT_CENTERS:
        center = acb(arb(real) / 1000, arb(imag) / 1000)
        matches = [root for root in raw if abs(root - center) < arb(1) / 1000]
        assert len(matches) == 1
        ordered.append(matches[0])
    return ordered


def shift_quadratic(factor, center, half):
    f0, f1, f2 = factor
    return (f0 + center * (f1 + center * f2),
            half * (f1 + 2 * center * f2), half * half * f2)


def inverse_sqrt_coefficients(denominator, terms, number, radius_power):
    """Use the recurrence from 2 Q H' + Q' H = 0, with Q(0) = H(0) = 1."""
    coefficients = [number(1)]
    degree = len(denominator) - 1
    full_precision = ctx.prec
    for n in range(1, terms):
        if n % 128 == 0:
            ctx.prec = max(128, full_precision - radius_power*n)
        twice_n = 2 * n
        numerator = sum(((twice_n-j) * denominator[j] * coefficients[n-j]
                         for j in range(1, min(n, degree)+1)), number(0))
        coefficients.append(-numerator / twice_n)
    ctx.prec = full_precision
    return coefficients


def integrate_segment(factors, numerators, left, right, bits, sign, complex_branch):
    """Enclose two integrals with a shared denominator on an interval."""
    center, half = (left + right) / 2, (right - left) / 2
    shifted = [shift_quadratic(factor, center, half) for factor in factors]
    normalized = [(v[1] / v[0], v[2] / v[0]) for v in shifted]

    radius_power = 0
    for power in (1, 2, 3):
        radius = 2**power
        if all(radius * abs(a) + radius**2 * abs(b) < arb(3)/4 for a, b in normalized):
            radius_power = power
    denominator = prod((acb_poly([1, a, b]) for a, b in normalized), start=acb_poly([1]))
    if complex_branch:
        coefficients = denominator.coeffs()
        coefficient_sum = sum(abs(v.real) + abs(v.imag) for v in coefficients[1:])
    else:
        coefficients = [v.real for v in denominator.coeffs()]
        coefficient_sum = sum(map(abs, coefficients[1:]))
    if radius_power == 0 or not coefficient_sum < arb(3)/4:
        a = integrate_segment(factors, numerators, left, center, bits, sign, complex_branch)
        b = integrate_segment(factors, numerators, center, right, bits, sign, complex_branch)
        return tuple(x + y for x, y in zip(a, b))

    terms = (bits + 70 + radius_power - 1) // radius_power
    if complex_branch:
        base = prod(v[0].sqrt() for v in shifted)
        coefficients = inverse_sqrt_coefficients(coefficients, terms, acb, radius_power)
    else:
        base = (sign * prod(v[0] for v in shifted)).real.sqrt()
        coefficients = inverse_sqrt_coefficients(coefficients, terms, arb, radius_power)
    scale = half / base

    moments = [
        2 * sum(coefficients[i] / (i+j+1) for i in range(j % 2, terms, 2))
        for j in range(3)
    ]
    results = []
    for numerator in numerators:
        p = shift_quadratic(numerator, center, half)
        value = sum(coefficient * moment for coefficient, moment in zip(p, moments)) * scale
        # Five normalized factors contribute less than 2^5 on the Cauchy disk.
        # The geometric tail and integration over [-1, 1] contribute another 4.
        error = (abs(scale) * sum(map(abs, p)) * arb(2)**(7-radius_power*terms)).upper()
        uncertainty = arb(0, error)
        results.append(value + (acb(uncertainty, uncertainty) if complex_branch else uncertainty))
    return tuple(results)


def period_real_parts(roots, index, bits):
    a, b = roots[index:index+2]
    middle = (a + b) / 2
    other_roots = [root for j, root in enumerate(roots) if j not in (index, index+1)]
    middle_factors = [middle - root for root in other_roots]
    scalar = 4 / (3 * (-prod(middle_factors)).sqrt())
    halves = []
    for end in (a, b):
        step = middle - end
        factors = [(acb(2), acb(0), acb(-1))]
        factors.extend(((end-root)/middle_value, acb(0), step/middle_value)
                       for root, middle_value in zip(other_roots, middle_factors))
        numerators = [(acb(1), acb(0), acb(0)), (end, acb(0), step)]
        halves.append(integrate_segment(factors, numerators, arb(0), arb(1), bits, 1, True))
    return tuple((scalar * (u+v)).real for u, v in zip(*halves))


def real_half_line(roots, index, direction, slope, bits):
    root = roots[index].real
    other_roots = [other for j, other in enumerate(roots) if j != index]
    start = arb(0)
    if slope is not None:
        distance = direction * (slope - root)
        assert distance > 0
        start = (distance / (1 + distance)).sqrt()
    factors = [(root-other, acb(0), direction-(root-other)) for other in other_roots]
    numerators = [(arb(1), arb(0), arb(-1)), (root, arb(0), direction-root)]
    return tuple(2 * v / 3 for v in
                 integrate_segment(factors, numerators, start, arb(1), bits, direction, False))


def component(name, bits=INPUT_BITS):
    ctx.prec = bits + 160
    roots = roots_for_integration(bits)
    if name in ("p", "q"):
        result = period_real_parts(roots, {"p": 1, "q": 3}[name], bits)
    else:
        alpha = arb(4).root(5)
        assert alpha**3 < 4
        choices = {
            "left": (0, -1, None), "right": (1, 1, None),
            "g1": (1, 1, arb(1)), "g2": (0, -1, -arb(38)/5),
            "g3": (0, -1, -arb(34)/5), "g4": (1, 1, arb(-1)),
            "cusp": (1, 1, alpha),
        }
        result = real_half_line(roots, *choices[name], bits)
    assert all(value.rad() < arb(2)**(-bits-5) for value in result)
    rounded = tuple(rounded_integer(value, bits) for value in result)
    print(f"Enclosed both coordinates of {name}.", flush=True)
    return rounded


def rounded_integer(value, bits):
    scaled = value * 2**bits
    midpoint = scaled.mid().floor().unique_fmpz()
    assert midpoint is not None and abs(scaled - arb(midpoint)) < 2
    return int(midpoint)


def check_real_period_identity():
    bits = 128
    q, left, right = (component(name, bits) for name in ("q", "left", "right"))
    intervals = (tuple(arb(v, 2) / 2**bits for v in row) for row in (q, left, right))
    for q_i, left_i, right_i in zip(*intervals):
        assert 2*abs(right_i-left_i-q_i) < arb(2)**(-40)
    print("Certified q = R(r_2) - L(r_1).", flush=True)

def normalized_logs(components, bits=INPUT_BITS):
    ctx.prec = bits + 160
    intervals = {name: tuple(arb(m, 2) / 2**bits for m in row)
                 for name, row in components.items()}
    left = intervals["left"]
    right = intervals["right"]
    q = tuple(r-l for r, l in zip(right, left))
    p = intervals["p"]
    determinant = p[0] * q[1] - p[1] * q[0]
    assert (abs(q[1]) + abs(q[0])) / abs(determinant) < 16
    assert (abs(p[1]) + abs(p[0])) / abs(determinant) < 16
    logarithms = [
        tuple(-x for x in intervals["g1"]),
        tuple(x-2*y for x, y in zip(intervals["g2"], left)),
        tuple(x-2*y for x, y in zip(intervals["g3"], left)),
        tuple(-x for x in intervals["g4"]),
        tuple(-2*y for y in right),
        tuple(x-2*y for x, y in zip(intervals["cusp"], right)),
    ]
    return [((q[1]*x-q[0]*y)/determinant, (p[0]*y-p[1]*x)/determinant)
            for x, y in logarithms]


def lattice_rows(logarithms, bits=SCALE_BITS):
    scale = 2**bits
    rows = []
    for j, pair in enumerate(logarithms):
        floors = []
        for value in pair:
            rounded = (scale * value).floor().unique_fmpz()
            assert rounded is not None
            floors.append(int(rounded))
        rows.append([int(i == j) for i in range(6)] + floors)
    rows.extend(([0]*6 + [scale, 0], [0]*6 + [0, scale]))
    return rows


def write_gp_matrix(output, rows):
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    matrix = ";".join(",".join(map(str, row)) for row in rows)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(f"lattice_rows=[{matrix}];\n", encoding="ascii")

def check_centered_search():
    def product(x):
        return x * (x*x-1) * (x*x-4)

    assert product(1) == product(2) == product(-2) == 0
    candidates = product_residue_candidates(5, 1, 4, 2**(SEARCH_BITS+1))
    for x, y in candidates:
        if 6 <= x < y and x % 2 == y % 2 == 0:
            assert product(y//2) != 4 * product(x//2), (x//2, y//2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="parallel integral enclosures")
    parser.add_argument("--matrix-out", type=Path, required=True, help="GP file to write")
    args = parser.parse_args()
    workers = args.workers
    if workers < 1:
        parser.error("--workers must be positive")
    check_real_period_identity()
    if workers == 1:
        components = dict(zip(COMPONENTS, map(component, COMPONENTS)))
    else:
        with ProcessPoolExecutor(max_workers=min(workers, len(COMPONENTS))) as pool:
            components = dict(zip(COMPONENTS, pool.map(component, COMPONENTS)))
    rows = lattice_rows(normalized_logs(components))
    check_centered_search()
    write_gp_matrix(args.matrix_out, rows)
    print(f"No positive ratio-four product solution through X = 2^{SEARCH_BITS}.")
    print(f"Wrote the certified lattice to {args.matrix_out}.")

if __name__ == "__main__":
    main()
