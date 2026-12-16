#!/bin/sh
# Reassemble the published inputs without changing any file in the checkout.
set -eu
export LC_ALL=C

case "$#:${1:-}" in
    0:) mode=verify
        work=$(mktemp -d)
        trap 'rm -rf -- "$work"' EXIT
        trap 'exit 1' INT HUP TERM ;;
    2:--extract) mode=extract
        mkdir -- "$2"
        work=$(cd -- "$2" && pwd -P) ;;
    *) echo "Usage: sh verify.sh [--extract NEW_DIRECTORY]" >&2; exit 2 ;;
esac
case "$work" in /*) ;; *) work=$(cd -- "$work" && pwd -P) ;; esac
cd "$(dirname "$0")"
sha256sum --quiet -c data/SHA256SUMS
cp SHA256SUMS verify_selection.py check_cover22.cpp covers22.sha256 expected.txt \
    check_cover22_alt.py directions22.py frame.json data/verify.sh "$work/"
cat data/part-??.bin > "$work/covers22.txt.gz"
cd "$work"
if [ "$mode" = extract ]; then
    sha256sum -c SHA256SUMS
    echo "Verified inputs in $work"
else
    sha256sum --quiet -c SHA256SUMS
    sh verify.sh
fi
