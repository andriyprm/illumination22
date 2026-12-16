#!/bin/sh
# Run from any directory. Only the temporary directory receives generated files.
set -eu
export LC_ALL=C
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
trap 'exit 1' INT HUP TERM
gzip -dc covers22.txt.gz > "$work/covers22.txt"
cp covers22.sha256 "$work/"
(cd "$work" && sha256sum -c covers22.sha256)
python3 verify_selection.py > "$work/actual.txt"
case "${JOBS:-1}" in
    1) set -- ;;
    0|*[!0-9]*) echo "JOBS must be a positive integer" >&2; exit 2 ;;
    *) export OMP_NUM_THREADS="$JOBS"; set -- -fopenmp ;;
esac
"${CXX:-g++}" -O3 -std=c++17 "$@" check_cover22.cpp -lgmpxx -lgmp -o "$work/check22"
"$work/check22" "$work/covers22.txt" >> "$work/actual.txt"
cat "$work/actual.txt"
diff -u expected.txt "$work/actual.txt"
echo "Both exact checks passed."

