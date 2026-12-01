#!/bin/sh
# Gate sequence: AST (no floats) -> UBSan C++17 build -> Python vs C++ byte compare -> mutation control.
# Never overwrites verification.txt; use `./verify_all.sh --write` to refresh it deliberately.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
T=${TMPDIR:-/tmp}
W=$(mktemp -d "$T/k5q34.XXXXXX")
trap 'rm -rf "$W"' EXIT

python3 -I -B - "$HERE/verify.py" <<'PY'
import ast, sys
src = open(sys.argv[1]).read()
tree = ast.parse(src)
bad = []
for n in ast.walk(tree):
    if isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)): bad.append("float literal")
    if isinstance(n, ast.Div) or (isinstance(n, ast.AugAssign) and isinstance(n.op, ast.Div)): bad.append("true division")
    if isinstance(n, ast.Name) and n.id in ("float", "complex", "Decimal", "Fraction"): bad.append("name " + n.id)
    if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow):
        r = n.right
        if isinstance(r, ast.UnaryOp) or (isinstance(r, ast.Constant) and not (isinstance(r.value, int) and r.value >= 0)):
            bad.append("non-natural power")
    if isinstance(n, (ast.Import, ast.ImportFrom)):
        names = [a.name for a in n.names] + ([n.module] if isinstance(n, ast.ImportFrom) and n.module else [])
        if any(x != "sys" for x in names): bad.append("import " + ",".join(names))
if bad:
    print("AST gate FAIL:", sorted(set(bad))); sys.exit(1)
print("AST gate PASS")
PY

c++ -std=c++17 -O2 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all \
    "$HERE/verify.cpp" -o "$W/verify_cpp"
echo "UBSan build PASS"

"$W/verify_cpp" > "$W/cpp.txt" &
CPP_PID=$!
python3 -I -B "$HERE/verify.py" > "$W/py.txt"
wait "$CPP_PID"
cmp "$W/py.txt" "$W/cpp.txt"
echo "Python/C++ byte-identical PASS ($(wc -c < "$W/py.txt" | tr -d ' ') bytes)"

if [ "${1:-}" = "--write" ]; then cp "$W/py.txt" "$HERE/verification.txt"; fi
cmp "$W/py.txt" "$HERE/verification.txt"
echo "verification.txt matches PASS"

if python3 -I -B "$HERE/verify.py" --mutate > "$W/mut_py.txt"; then echo "mutation control FAIL (python exited 0)"; exit 1; fi
if "$W/verify_cpp" --mutate > "$W/mut_cpp.txt"; then echo "mutation control FAIL (c++ exited 0)"; exit 1; fi
cmp "$W/mut_py.txt" "$W/mut_cpp.txt"
echo "mutation control PASS (both exit non-zero, outputs identical)"
echo "ALL GATES PASS"
