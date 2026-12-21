#!/bin/sh
set -eu

DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "$DIR"

if [ -z "${PYTHON:-}" ]; then
    PYTHON=python3
fi

export PYTHONHASHSEED=0
export LC_ALL=C
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

tmp1=$(mktemp)
tmp2=$(mktemp)
trap 'rm -f "$tmp1" "$tmp2"' EXIT INT TERM

"$PYTHON" -u verify.py > "$tmp1"
"$PYTHON" -u verify.py > "$tmp2"

if ! cmp -s "$tmp1" "$tmp2"; then
    echo "ERROR: verify.py output is not byte-exact deterministic across consecutive runs" >&2
    diff -u "$tmp1" "$tmp2" >&2 || true
    exit 1
fi

chmod 644 "$tmp1"
mv "$tmp1" check_output.txt
rm -f "$tmp2"
cat check_output.txt
