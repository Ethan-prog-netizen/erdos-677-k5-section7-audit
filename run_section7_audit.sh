#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "$0")" && pwd)
cd "$root"

mode="${1:---quick}"
case "$mode" in
    --quick|--from-scratch) ;;
    *) echo "Usage: $0 [--quick | --from-scratch]" >&2; exit 2 ;;
esac

tmp=$(mktemp -d "${TMPDIR:-/tmp}/ep677-sec7.XXXXXX")
trap 'rm -rf "$tmp"' EXIT

py=(python3)
ref="$root/vendor/julsgaard"
ratios=(two three_halves four six twelve)

section() { printf '\n== %s ==\n' "$1"; }

gp_run() {
    local err
    err=$(mktemp "$tmp/gp-err.XXXXXX")
    if ! gp -q -f "$@" </dev/null 2>"$err"; then
        cat "$err" >&2; return 1
    fi
    if grep -Ev '^[[:space:]]*(\*\*\*[[:space:]]+Warning: new stack size = .*)?$' "$err" >&2; then
        echo "Unexpected GP diagnostic" >&2; return 1
    fi
}

gp_lattice() {
    local file=$1 name=$2
    (cd "$ref" && gp_run -s 300000000 "$file" "cusp_bounds/verify_677_ratio_${name}_lattice.gp") |
        tee "$tmp/$name-lattice.out"
    diff -u <(sed '/^wall /d' "$root/logs/j5/$name-alt-gp.log") "$tmp/$name-lattice.out"
}

section "Archive integrity"
sha256sum -c --strict --quiet SHA256SUMS
echo "All file hashes match"

if [[ "$mode" == "--quick" ]]; then
    section "Check all 15,425 nonic principal-ideal witnesses (polynomial/resultant/Frobenius gcd, no GRH)"
    "${py[@]}" verify/nonic.py logs/nonic.witness

    section "Full 10k-22.5k bit matrix comparisons + fresh 256-bit direct integrations"
    "${py[@]}" verify/compare_periods.py --full logs/j5
    "${py[@]}" verify/compare_periods.py

    section "Exact PARI/GP lattice calculations on the 5 independent matrices"
    for name in "${ratios[@]}"; do
        gp_lattice "$root/logs/j5/$name-real.gp" "$name"
    done
else
    section "Regenerate all 15,425 nonic witnesses in PARI/GP and verify in Python (no GRH)"
    gp_run -s 128000000 verify/nonic.gp > "$tmp/nonic.witness"
    grep -q '^PASS 15425 ' "$tmp/nonic.witness"
    "${py[@]}" verify/nonic.py "$tmp/nonic.witness"

    section "Integrate all 5 period/logarithm systems from scratch at 10,000-22,464 bits"
    "${py[@]}" verify/periods.py --out "$tmp"
    "${py[@]}" verify/compare_periods.py --folder "$tmp" --full logs/j5
    for name in "${ratios[@]}"; do
        cmp "$tmp/$name-real.gp" "$root/logs/j5/$name-real.gp"
        gp_lattice "$tmp/$name-real.gp" "$name"
    done
fi

echo "PASS: $mode (Section 7 nonic class-number-1 + 5-ratio period/lattice audit)."
