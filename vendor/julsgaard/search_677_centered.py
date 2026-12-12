"""Check Erdős #677 up to a bound on the earlier block's start."""

import argparse
from math import gcd, isqrt, lcm, prod

from search_677 import block_lcm, defect


def defect_ratios(defects):
    """List reduced ratios b/a > 1 of two values in the defect period."""
    values = sorted(set(defects))
    ratios = set()
    for index, earlier in enumerate(values):
        for later in values[index + 1:]:
            common = gcd(earlier, later)
            ratios.add((earlier // common, later // common))
    return sorted(ratios)


def scaled_root(length, a, b, scale):
    """Compute floor(scale * (b/a)**(1/length)) by integer comparisons."""
    target = b * scale**length // a
    if not target:
        return 0

    # Integer Newton iteration starts above the root and cannot go below
    # its floor. It decreases until the current value is that floor.
    root = 1 << ((target.bit_length() + length - 1) // length)
    while True:
        updated = ((length - 1) * root + target // root**(length - 1)) // length
        if updated >= root:
            return root
        root = updated


def convergents(numerator, denominator, *, with_error=False):
    """Yield convergents, optionally with p*denominator - q*numerator."""
    previous_p, p = 0, 1
    previous_q, q = 1, 0
    sign = -1
    while denominator:
        term, remainder = divmod(numerator, denominator)
        previous_p, p = p, term * p + previous_p
        previous_q, q = q, term * q + previous_q
        yield (p, q, sign * remainder) if with_error else (p, q)
        sign = -sign
        numerator, denominator = denominator, remainder


def centered_progressions(length, a, b, max_center):
    """Yield progressions covering the positive centers of product solutions."""
    # A power of two at least 4*max_center**2 permits exact shifts.
    scale_bits = 2 * max_center.bit_length() + 2
    scale = 1 << scale_bits
    root = scaled_root(length, a, b, scale)
    square_sum = sum(offset**2 for offset in range(length - 1, 0, -2))
    tighter_bound_start = isqrt(max(0, 2 * square_sum - 1)) + 1
    error_constant = (root // scale + 1) * square_sum
    fractions = convergents(root, scale, with_error=True)
    p, q, upper_error = next(fractions)
    previous_p, previous_q, inverse_sign = 1, 0, -1
    following = next(fractions, None)

    for bits in range(max_center.bit_length()):
        lower = 1 << bits
        dyadic_upper = 2 * lower - 1
        upper = min(dyadic_upper, max_center)
        while following is not None and following[1] <= lower:
            previous_p, previous_q = p, q
            inverse_sign = -inverse_sign
            p, q, upper_error = following
            following = next(fractions, None)

        first = max(lower, length + 1)
        if first > upper:
            continue

        # For a solution, p*X - q*Y lies strictly between the linear lower
        # bound and the convex upper bound, whose extrema occur at endpoints.
        lower_error = upper_error - q
        bound = error_constant
        if first >= tighter_bound_start:
            bound = (2 * error_constant + length - 1) // length
        if lower_error >= 0:
            min_numerator = lower_error << bits if first == lower else lower_error * first
        elif upper == dyadic_upper:
            min_numerator = (lower_error << (bits + 1)) - lower_error
        else:
            min_numerator = lower_error * upper
        cross_min = (min_numerator >> scale_bits) + 1

        # Multiply by the square of each endpoint. For the full dyadic
        # endpoints, expand lower**2 and (2*lower - 1)**2 using shifts.
        if first == lower:
            first_quadratic = upper_error << (2 * bits)
        else:
            first_quadratic = upper_error * first**2
        if upper == dyadic_upper:
            upper_quadratic = (
                (upper_error << (2 * bits + 2)) - (upper_error << (bits + 2)) + upper_error
            )
        else:
            upper_quadratic = upper_error * upper**2
        # Divide by scale first. Both endpoints are positive integers.
        q_bound = q * bound
        cross_max = max(
            (((first_quadratic - 1) >> scale_bits) + q_bound) // first,
            (((upper_quadratic - 1) >> scale_bits) + q_bound) // upper,
        )
        # The previous convergent gives a particular solution for each cross product.
        for cross in range(cross_min, cross_max + 1):
            signed_cross = inverse_sign * cross
            x = previous_q * signed_cross
            advance = (first - x + q - 1) // q
            x0 = x + advance * q
            if x0 > upper:
                continue
            y0 = previous_p * signed_cross + advance * p
            yield x0, y0, q, p, (upper - x0) // q + 1


def centered_candidates(length, a, b, max_center):
    """Enumerate a superset of positive centers X,Y of product solutions."""
    for x, y, step_x, step_y, count in centered_progressions(length, a, b, max_center):
        for _ in range(count):
            yield x, y
            x += step_x
            y += step_y


def product_residue_candidates(length, a, b, max_center):
    """Check a small-prime product congruence before expanding each progression."""
    prime = 1009
    offsets = range(1 - length, length, 2)
    products = [prod(center + offset for offset in offsets) % prime for center in range(prime)]
    earlier_products = [b * value % prime for value in products]
    later_products = [a * value % prime for value in products]
    for x, y, step_x, step_y, count in centered_progressions(length, a, b, max_center):
        x_mod, y_mod = x % prime, y % prime
        step_x_mod, step_y_mod = step_x % prime, step_y % prime
        residues = []
        for i in range(min(count, prime)):
            earlier_residue = (x_mod + i * step_x_mod) % prime
            later_residue = (y_mod + i * step_y_mod) % prime
            if earlier_products[earlier_residue] == later_products[later_residue]:
                residues.append(i)
        if residues:
            for base in range(0, count, prime):
                for residue in residues:
                    i = base + residue
                    if i < count:
                        yield x + i * step_x, y + i * step_y


def collisions_at_ratio(length, max_start, min_gap, defects, a, b):
    """Yield collisions at a specified reduced product ratio b/a."""
    period = len(defects)
    center_offset = length + 1
    max_center = 2 * max_start + center_offset
    for x, y in product_residue_candidates(length, a, b, max_center):
        if (x - center_offset) % 2 or (y - center_offset) % 2:
            continue
        n = (x - center_offset) // 2
        m = (y - center_offset) // 2
        if m - n < min_gap:
            continue
        if b * defects[n % period] != a * defects[m % period]:
            continue
        common = block_lcm(n, length)
        if common == block_lcm(m, length):
            yield n, m, common


def collisions(length, max_start, min_gap=None):
    if min_gap is None:
        min_gap = length
    period = lcm(*range(1, length))
    defects = [defect(start, length) for start in range(period)]
    for a, b in defect_ratios(defects):
        yield from collisions_at_ratio(length, max_start, min_gap, defects, a, b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--max-start", type=int, default=10**100,
        help="earlier start n, inclusive (default: 10^100)",
    )
    parser.add_argument(
        "--max-length", type=int, default=12,
        help="check lengths 5 through this value (default: 12)",
    )
    args = parser.parse_args()
    if args.max_start < 0 or args.max_length < 5:
        parser.error("max-start must be nonnegative and max-length must be at least five")

    print(f"Checking earlier starts n <= {args.max_start}.", flush=True)
    for length in range(5, args.max_length + 1):
        collision = next(collisions(length, args.max_start), None)
        if collision is not None:
            print(f"Length {length} collision (n, m, LCM): {collision}")
            return 1
        print(f"Length {length} has no collision in this range.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
