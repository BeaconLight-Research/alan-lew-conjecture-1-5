#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
if [[ $(uname -s) == Darwin ]]; then
    export SDKROOT="$(xcrun --sdk macosx --show-sdk-path)"
fi
export OPENBLAS_NUM_THREADS=1
python=${PYTHON:-python3}
native() {
    "${CXX:-c++}" -std=c++17 -O2 -Wall -Wextra -Werror -fsanitize=undefined \
        -fno-sanitize-recover=all -DRANK="$1" books.cpp -o "$work/k$1"
}
part() {
    local k=$1 lo=$2 hi=$3 id="$1-$2-$3"
    "$work/k$k" 0 "$lo" "$hi" >"$work/$id.cpp" &
    local cpp_pid=$!
    "$python" -B verify.py "$k" 0 "$lo" "$hi" >"$work/$id.py"
    wait "$cpp_pid"
    cmp "$work/$id.cpp" "$work/$id.py"
    "$python" - "$work/$id.py" "$k" "$lo" "$hi" <<'PY'
from pathlib import Path
import sys
path,k,lo,hi=sys.argv[1:]
k,lo,hi=map(int,(k,lo,hi))
g=k*5+k*(k-1)//2
lines=[f"attained {k} facets {k*(k+1)//2} excess {g}"]
lines += [f"rank {k} excess64 0 star {s} open" for s in range(lo,hi+1)]
if Path(path).read_bytes()!=("\n".join(lines)+"\n").encode():
    raise SystemExit("uncovered sharp-target cell")
PY
}
cell() {
    local k=$1 s=$2 t=$3 n=$4
    "$work/k$k" 0 "$s" "$t" cell "$n" >"$work/cell$k.cpp"
    "$python" -B verify.py "$k" 0 "$s" "$t" cell "$n" >"$work/cell$k.py"
    cmp "$work/cell$k.cpp" "$work/cell$k.py"
    grep -qx "rank $k order $n paid" "$work/cell$k.py"
}
native 5 & compile5=$!
native 6 & compile6=$!
wait "$compile5"
wait "$compile6"
# Each process regenerates its own envelopes. All six shards check implications
# whose mathematical induction order is rank five followed by rank six.
pids=()
for k in 5 6; do
    part "$k" 1 36 & pids+=("$!")
    part "$k" 37 71 & pids+=("$!")
    part "$k" 72 72 & pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
cell 5 20 11 24
cell 6 19 20 31
for k in 5 6; do
    cat "$work/$k-1-36.py"
    tail -n +2 "$work/$k-37-71.py"
    tail -n +2 "$work/$k-72-72.py"
    tail -n +2 "$work/cell$k.py"
    echo "[WHOLE r=5 k=$k RANK CLOSED]"
done
echo 'PASS Python and UBSan C++17 transcripts agree byte for byte'
