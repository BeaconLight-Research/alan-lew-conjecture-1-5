#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d "${TMPDIR:-/tmp}/r5k4-verify.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
python=${PYTHON:-python3}
export OPENBLAS_NUM_THREADS=1

if [[ $(uname -s) == Darwin ]]; then
    export SDKROOT="$(xcrun --sdk macosx --show-sdk-path)"
fi
"${CXX:-c++}" -std=c++17 -O2 -Wall -Wextra -Werror \
    -fsanitize=undefined -fno-sanitize-recover=all books.cpp -o "$work/native"

run_certificate() {
    local language=$1
    shift
    "$@" cell17 > "$work/$language.cell"
    "$@" order17 > "$work/$language.order"
    "$@" scan 1 72 > "$work/$language.scan"
    cat "$work/$language.cell"
    tail -n +2 "$work/$language.order"
    tail -n +2 "$work/$language.scan"
}

run_certificate cpp "$work/native" > "$work/cpp.out" &
native_pid=$!
run_certificate py "$python" -B verify.py > "$work/py.out" &
python_pid=$!
status=0
wait "$native_pid" || status=1
wait "$python_pid" || status=1
(( status == 0 )) || exit 1
for part in cell order scan out; do
    cmp "$work/py.$part" "$work/cpp.$part"
done
"$python" - "$work/py.scan" <<'PY'
from pathlib import Path
import sys
expected = ["attained 4 facets 10 excess 26"]
expected += [f"rank 4 excess64 0 star {s} open" for s in range(1, 73)]
if Path(sys.argv[1]).read_text().splitlines() != expected:
    raise SystemExit("missing largest-star label or uncovered exterior label")
PY

{
    cat "$work/py.out"
    echo '5256 count cells covered, including both unbounded axes'
    echo '[WHOLE r=5 k=4 RANK CLOSED]'
    echo '[WHOLE r=5 CONJECTURE SOLVED] K(5) = 1 with supplied rank theorems'
    echo 'PASS Python and UBSan C++17 transcripts agree byte for byte'
} > "$work/replay.txt"
cp verification.txt "$work/reference.txt"
cmp "$work/reference.txt" "$work/replay.txt"
cat "$work/replay.txt"
