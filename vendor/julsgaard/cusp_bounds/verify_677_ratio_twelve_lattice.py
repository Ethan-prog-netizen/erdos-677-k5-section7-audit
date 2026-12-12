"""Generate the certified lattice for the length-five ratio-twelve equation.

Requires python-flint. The height and index inputs are verified separately
by verify_677_ratio_twelve_height.gp. Load the output matrix before
verify_677_ratio_twelve_lattice.gp to verify the exact reduction.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import prod
from pathlib import Path

from flint import acb, acb_poly, arb, ctx

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
from search_677 import block_lcm
from search_677_centered import product_residue_candidates
from verify_677_ratio_four_lattice import (
    integrate_segment,
    period_real_parts,
    real_half_line,
    rounded_integer,
    write_gp_matrix,
)

SCALE_BITS = 22464
INPUT_BITS = SCALE_BITS + 24
SEARCH_BITS = 48000
POLYNOMIAL = [1296, 192, 0, -600, 0, 192, 9]
ROOT_CENTERS = [(-21185, 0), (-2021, 0), (-541, -1031), (-541, 1031),
                (1477, -545), (1477, 545)]
DIVISIONS = {"p0": 4, "p1": 4, "r3": 5, "r4": 4, "l2": 4, "l0": 1,
             "l1": 2, "r0": 2, "r1": 1, "r2": 2}
JOBS = tuple((name, part, parts) for name, parts in DIVISIONS.items() for part in range(parts))


def roots_for_integration(bits, polynomial=POLYNOMIAL, root_centers=ROOT_CENTERS):
    ctx.prec = bits + 160
    tolerance = arb(2)**(-bits-50)
    unordered = acb_poly(polynomial).roots(tol=tolerance, maxprec=2*ctx.prec)
    ordered = []
    for real, imaginary in root_centers:
        center = acb(arb(real)/1000, arb(imaginary)/1000)
        matches = [root for root in unordered if abs(root-center) < arb(1)/1000]
        assert len(matches) == 1
        ordered.append(matches[0])
    return ordered


def real_half_line_data(roots, left_side):
    index, direction = (0, -1) if left_side else (1, 1)
    root = roots[index].real
    others = [r for j, r in enumerate(roots) if j != index]
    factors = [(root-r, acb(0), direction-(root-r)) for r in others]
    numerators = [(arb(1), arb(0), arb(-1)), (root, arb(0), direction-root)]
    slopes = [-arb(106)/5, arb(-22)] if left_side else [
        -arb(20)/11, -arb(34)/21, arb(-1), arb(12).root(5)
    ]
    distances = [direction*(slope-root) for slope in slopes]
    stops = [arb(0)] + [(d/(1+d)).sqrt() for d in distances] + [arb(1)]
    assert all(a < b for a, b in zip(stops, stops[1:]))
    return factors, numerators, direction, stops


def period_half_data(roots, half, index=1, leading_root=3):
    a, b = roots[index:index+2]
    midpoint = (a+b)/2
    others = [r for j, r in enumerate(roots) if j not in (index, index+1)]
    midpoint_factors = [midpoint-r for r in others]
    endpoint = (a, b)[half]
    step = midpoint-endpoint
    factors = [(acb(2), acb(0), acb(-1))]
    factors.extend(((endpoint-r)/m, acb(0), step/m)
                   for r, m in zip(others, midpoint_factors))
    numerators = [(acb(1), acb(0), acb(0)), (endpoint, acb(0), step)]
    return factors, numerators, 4/(leading_root*(-prod(midpoint_factors)).sqrt())


def enclose_piece(job, bits=INPUT_BITS):
    name, part, parts = job
    roots = roots_for_integration(bits)
    index = int(name[1:])
    if name.startswith("p"):
        factors, numerators, scale = period_half_data(roots, index)
        lo, hi = arb(0), arb(1)
        direction, complex_branch = 1, True
    else:
        factors, numerators, direction, stops = real_half_line_data(roots, name.startswith("l"))
        lo, hi = stops[index:index+2]
        scale, complex_branch = arb(2)/3, False
    step = (hi-lo)/parts
    values = integrate_segment(factors, numerators, lo+step*part, lo+step*(part+1),
                               bits, direction, complex_branch)
    coordinates = tuple((scale*v).real for v in values)
    assert all(v.rad() < arb(2)**(-bits-5) for v in coordinates)
    return tuple(rounded_integer(v, bits) for v in coordinates)


def add_coordinates(rows):
    return tuple(map(sum, zip(*rows)))


def check_real_period_identity():
    bits = 192
    roots = roots_for_integration(bits)
    q = period_real_parts(roots, 3, bits)
    left = real_half_line(roots, 0, -1, None, bits)
    right = real_half_line(roots, 1, 1, None, bits)
    assert all(2*abs(r-l-v) < arb(2)**(-52) for r, l, v in zip(right, left, q))
    print("Certified the fourth real period from the half-line integrals.", flush=True)


def normalized_logs(piece_data, bits=INPUT_BITS):
    ctx.prec = bits + 160
    intervals = {job: tuple(arb(v, 2)/2**bits for v in row)
                 for job, row in piece_data.items()}
    pieces = {name: add_coordinates(intervals[name, part, parts] for part in range(parts))
              for name, parts in DIVISIONS.items()}
    p = add_coordinates(pieces[name] for name in ("p0", "p1"))
    left_pieces = [pieces[f"l{i}"] for i in range(3)]
    right_pieces = [pieces[f"r{i}"] for i in range(5)]
    left = add_coordinates(left_pieces)
    right = add_coordinates(right_pieces)
    q = tuple(r-l for r, l in zip(right, left))
    determinant = p[0]*q[1]-p[1]*q[0]
    assert (abs(q[0])+abs(q[1]))/abs(determinant) < 16
    assert (abs(p[0])+abs(p[1]))/abs(determinant) < 16

    g1 = tuple(v-2*l for v, l in zip(left_pieces[-1], left))
    g2 = tuple(v-2*l for v, l in zip(add_coordinates(left_pieces[1:]), left))
    g3, g4, g5 = [tuple(-v for v in add_coordinates(right_pieces[i:])) for i in (1, 2, 3)]
    g6 = tuple(-2*r for r in right)
    cusp = tuple(v-2*r for v, r in zip(right_pieces[-1], right))
    return [((q[1]*x-q[0]*y)/determinant, (p[0]*y-p[1]*x)/determinant)
            for x, y in (g1, g2, g3, g4, g5, g6, cusp)]


def lattice_rows(logarithms, bits=SCALE_BITS):
    scale = 2**bits
    logs = len(logarithms)
    rows = []
    for j, pair in enumerate(logarithms):
        floors = [(scale*v).floor().unique_fmpz() for v in pair]
        assert all(v is not None for v in floors)
        rows.append([int(i == j) for i in range(logs)] + list(map(int, floors)))
    rows.extend(([0]*logs + [scale, 0], [0]*logs + [0, scale]))
    return rows


def check_centered_search():
    def F(x):
        return x*(x*x-1)*(x*x-4)

    pairs = [(x//2, y//2) for x, y in product_residue_candidates(5, 1, 12, 2**(SEARCH_BITS+1))
             if 6 <= x < y and x % 2 == y % 2 == 0 and F(y//2) == 12*F(x//2)]
    assert pairs == [(5, 8)], pairs
    assert [block_lcm(n-3, 5) for n in pairs[0]] == [420, 2520]
    print(f"Only the overlap (5, 8) through X = 2^{SEARCH_BITS}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="parallel integral enclosures")
    parser.add_argument("--matrix-out", type=Path, required=True, help="GP file to write")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    check_real_period_identity()
    if args.workers == 1:
        pieces = dict(zip(JOBS, map(enclose_piece, JOBS)))
    else:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(JOBS))) as pool:
            pieces = dict(zip(JOBS, pool.map(enclose_piece, JOBS)))
    rows = lattice_rows(normalized_logs(pieces))
    check_centered_search()
    write_gp_matrix(args.matrix_out, rows)
    print(f"Wrote the certified lattice to {args.matrix_out}.")


if __name__ == "__main__":
    main()
