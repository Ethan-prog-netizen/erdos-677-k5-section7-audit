"""Search for equal LCMs of two disjoint blocks of length five or six."""

import argparse
from math import gcd, lcm, prod


SCALE = 10**30


def block_lcm(start, length):
    return lcm(*range(start + 1, start + length + 1))


def defect(start, length):
    return prod(range(start + 1, start + length + 1)) // block_lcm(start, length)


def ratio_tables(length):
    """List the compatible start residues for each gap residue and ratio b/a."""
    period = lcm(*range(1, length))
    defects = [defect(start, length) for start in range(period)]
    tables = []
    for gap_residue in range(period):
        ratios = {}
        for start, earlier in enumerate(defects):
            later = defects[(start + gap_residue) % period]
            if earlier < later:
                common = gcd(earlier, later)
                ratio = earlier // common, later // common
                ratios.setdefault(ratio, set()).add(start)
        tables.append(ratios)
    return tables


def scaled_slope(length, a, b):
    """Return floor(SCALE / ((b/a)**(1/length) - 1)) using integers."""
    lower, upper = 0, 1
    while a * (upper + SCALE)**length >= b * upper**length:
        upper *= 2
    while upper - lower > 1:
        middle = (lower + upper) // 2
        if a * (middle + SCALE)**length >= b * middle**length:
            lower = middle
        else:
            upper = middle
    return lower


def possible_starts(length, gap, slope):
    # A collision requires gap*theta - length < start < gap*theta - 1.
    lower = gap * slope // SCALE - length + 1
    upper = (gap * (slope + 1) - 1) // SCALE - 1
    return range(max(0, lower), upper + 1)


def bounded_gap_collisions(length, max_gap, tables, slopes, min_gap=None):
    period = len(tables)
    if min_gap is None:
        min_gap = length

    for gap in range(min_gap, max_gap + 1):
        for ratio, residues in tables[gap % period].items():
            for start in possible_starts(length, gap, slopes[ratio]):
                if start % period in residues:
                    common = block_lcm(start, length)
                    if common == block_lcm(start + gap, length):
                        yield start, start + gap, common


def cofactor_bound(length, cofactor, slope):
    """Bound q when gap = cofactor*q and the earlier block has a multiple of q."""
    remainder = cofactor * slope % SCALE
    distance = min(remainder, SCALE - remainder - cofactor)
    if distance <= 0:
        raise ValueError(f"Could not bound the distance to an integer at r={cofactor}")
    # q * distance / SCALE < length - 1.
    return ((length - 1) * SCALE - 1) // distance


def check_cofactors(length, max_gap, max_cofactor, tables, slopes):
    """Check the remaining gaps for which q divides an entry and gap/q <= max_cofactor."""
    period = len(tables)
    largest_gap = 0
    for ratio, slope in slopes.items():
        for cofactor in range(1, max_cofactor + 1):
            max_divisor = cofactor_bound(length, cofactor, slope)
            largest_gap = max(largest_gap, cofactor * max_divisor)
            min_divisor = max(max_gap, length - 1) // cofactor + 1
            for divisor in range(min_divisor, max_divisor + 1):
                gap = cofactor * divisor
                residues = tables[gap % period].get(ratio)
                if not residues:
                    continue
                for start in possible_starts(length, gap, slope):
                    if start % period in residues and start // divisor < (start + length) // divisor:
                        common = block_lcm(start, length)
                        if common == block_lcm(start + gap, length):
                            return (start, start + gap, common), largest_gap
    return None, largest_gap


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-gap", type=int, default=1_000_000)
    parser.add_argument("--max-cofactor", type=int, default=10_000)
    args = parser.parse_args()
    if args.max_gap < 0 or args.max_cofactor < 0:
        parser.error("bounds must be nonnegative")

    for length in (5, 6):
        tables = ratio_tables(length)
        slopes = {
            ratio: scaled_slope(length, *ratio)
            for ratio in sorted({ratio for table in tables for ratio in table})
        }
        collision = next(bounded_gap_collisions(length, args.max_gap, tables, slopes), None)
        if collision is not None:
            print(f"Length {length} collision (n, m, LCM): {collision}")
            return 1
        print(f"Length {length}: no collision at gaps through {args.max_gap:,}.", flush=True)

        collision, largest_gap = check_cofactors(
            length, args.max_gap, args.max_cofactor, tables, slopes
        )
        if collision is not None:
            print(f"Length {length} collision (n, m, LCM): {collision}")
            return 1
        print(
            f"Length {length}: no collision with gap/q <= {args.max_cofactor:,} "
            f"and some earlier entry divisible by q (gap ceiling {largest_gap:,}).",
            flush=True,
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
