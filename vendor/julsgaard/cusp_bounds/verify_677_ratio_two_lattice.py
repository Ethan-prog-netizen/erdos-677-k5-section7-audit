"""Generate the certified lattice for the length-five ratio-two equation.

Requires python-flint. The height and index inputs are verified by
verify_677_ratio_three_halves_height.gp. Load the output matrix before
verify_677_ratio_two_lattice.gp to verify the exact reduction.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import acb, arb, ctx

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
from search_677 import block_lcm
from search_677_centered import product_residue_candidates
from verify_677_ratio_four_lattice import integrate_segment, rounded_integer, write_gp_matrix
from verify_677_ratio_twelve_lattice import (
    add_coordinates,
    lattice_rows,
    period_half_data,
    roots_for_integration,
)

SCALE_BITS = 10000
INPUT_BITS = SCALE_BITS + 24
SEARCH_BITS = 48000
POLYNOMIAL = [36, 32, 0, -100, 0, 32, 9]
ROOT_CENTERS = [(-2494, -1039), (-2494, 1039), (-413, -502), (-413, 502),
                (1130, -128), (1130, 128)]
DIVISIONS = {"q0": 4, "q1": 4, "r0": 5, "r1": 4, "p0": 3, "p1": 3,
             "l0": 3, "l1": 3, "l2": 1, "l3": 3}
JOBS = tuple((name, part, count) for name, count in DIVISIONS.items() for part in range(count))


def real_half_line_data(roots, left_side):
    direction = -1 if left_side else 1
    factors = [(-r, direction+r, acb(0)) for r in roots]
    numerators = [(arb(1), arb(-1), arb(0)), (arb(0), arb(direction), arb(0))]
    slopes = [arb(1), arb(16)/5, arb(4)] if left_side else [
        arb(2).root(5)
    ]
    stops = [arb(0)] + [t/(1+t) for t in slopes] + [arb(1)]
    assert all(a < b for a, b in zip(stops, stops[1:]))
    return factors, numerators, stops


def enclose_piece(job, bits=INPUT_BITS):
    name, part, count = job
    roots = roots_for_integration(bits, POLYNOMIAL, ROOT_CENTERS)
    index = int(name[1:])
    if name[0] in ("p", "q"):
        period_index = 1 if name[0] == "p" else 3
        factors, numerators, scale = period_half_data(roots, index, period_index, 3)
        lo, hi, complex_branch = arb(0), arb(1), True
    else:
        factors, numerators, stops = real_half_line_data(roots, name[0] == "l")
        lo, hi = stops[index:index+2]
        scale, complex_branch = arb(1)/3, False
    step = (hi-lo)/count
    coordinates = tuple((scale*v).real for v in
                        integrate_segment(factors, numerators, lo+step*part,
                                          lo+step*(part+1), bits, 1, complex_branch))
    assert all(v.rad() < arb(2)**(-bits-5) for v in coordinates)
    return tuple(rounded_integer(v, bits) for v in coordinates)


def normalized_logs(piece_data, bits=INPUT_BITS):
    ctx.prec = bits + 160
    intervals = {job: tuple(arb(v, 2)/2**bits for v in row)
                 for job, row in piece_data.items()}
    pieces = {name: add_coordinates(intervals[name, part, count] for part in range(count))
              for name, count in DIVISIONS.items()}
    p = add_coordinates(pieces[name] for name in ("p0", "p1"))
    q = add_coordinates(pieces[name] for name in ("q0", "q1"))
    determinant = p[0]*q[1]-p[1]*q[0]
    assert (abs(q[0])+abs(q[1]))/abs(determinant) < 16
    assert (abs(p[0])+abs(p[1]))/abs(determinant) < 16

    left_pieces = [pieces[f"l{i}"] for i in range(4)]
    left = add_coordinates(left_pieces)
    right = add_coordinates(pieces[name] for name in ("r0", "r1"))
    logarithms = [tuple(-x-y for x, y in zip(right, add_coordinates(left_pieces[:j])))
                  for j in (3, 2, 1)]
    logarithms.append(tuple(-x-y for x, y in zip(left, right)))
    logarithms.append(tuple(-x-y for x, y in zip(left, pieces["r0"])))
    return [((q[1]*x-q[0]*y)/determinant, (p[0]*y-p[1]*x)/determinant)
            for x, y in logarithms]


def check_centered_search():
    def F(x):
        return x*(x*x-1)*(x*x-4)

    pairs = [(x//2, y//2) for x, y in product_residue_candidates(5, 1, 2, 2**(SEARCH_BITS+1))
             if 6 <= x < y and x % 2 == y % 2 == 0 and F(y//2) == 2*F(x//2)]
    assert pairs == [(7, 8)], pairs
    assert [block_lcm(n-3, 5) for n in pairs[0]] == [2520, 2520]
    print(f"Only the overlap (7, 8) through X = 2^{SEARCH_BITS}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="parallel integral enclosures")
    parser.add_argument("--matrix-out", type=Path, required=True, help="GP file to write")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.workers == 1:
        pieces = dict(zip(JOBS, map(enclose_piece, JOBS)))
    else:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(JOBS))) as pool:
            pieces = dict(zip(JOBS, pool.map(enclose_piece, JOBS)))
    rows = lattice_rows(normalized_logs(pieces), SCALE_BITS)
    check_centered_search()
    write_gp_matrix(args.matrix_out, rows)
    print(f"Wrote the certified lattice to {args.matrix_out}.")


if __name__ == "__main__":
    main()
